# Milestone 4: layouts and orders. What each method promises, checked on the
# textbook networks; the charts themselves are tested in test/neighbours.

pagedist(X) = [hypot(X[i, 1] - X[j, 1], X[i, 2] - X[j, 2]) for i in 1:size(X, 1) for j in i+1:size(X, 1)]

function correlation(a, b)
    ma, mb = sum(a) / length(a), sum(b) / length(b)
    sum((a .- ma) .* (b .- mb)) / sqrt(sum(abs2, a .- ma) * sum(abs2, b .- mb))
end

if selected("layouts")
@testset "layouts" begin
    k = T.karate()
    f = T.florentine()
    s = T.southernwomen()

    @testset "every method: finite, distinct positions, the same twice" begin
        for method in (:stress, :sparsestress, :force, :circle, :arc, :groups, :backbone)
            X, _ = T.layout_positions(k, method)
            @test size(X) == (34, 2) && all(isfinite, X)
            @test length(unique(eachrow(round.(X; digits = 6)))) == 34
            @test X == T.layout_positions(k, method)[1]
        end
        @test layout(k) isa NamedTuple && layout(k).x == T.layout_positions(k, :stress)[1][:, 1]
    end

    @testset "stress and sparse stress: distances on the page follow steps in the network" begin
        X, notes = T.layout_positions(k, :auto)
        @test notes[1].rule == "layout-auto" && notes[1].value == ":stress"
        D = distances(k)
        steps = [D[i, j] for i in 1:34 for j in i+1:34]
        circle = correlation(pagedist(T.layout_positions(k, :circle)[1]), steps)
        for (method, kw) in ((:stress, (;)), (:sparsestress, (pivots = 8,)), (:force, (;)))
            r = correlation(pagedist(T.layout_positions(k, method; kw...)[1]), steps)
            @test r > 0.8 && r > circle + 0.2
        end
        @test correlation(pagedist(X), steps) > correlation(pagedist(T.layout_positions(k, :sparsestress; pivots = 8)[1]), steps)
    end

    @testset "sparse stress: nodes with the same neighbours do not share a point" begin
        # a ring of 40 hubs, each with 9 leaves: a hub's leaves are as far from every pivot as each other
        a, b = Int[], Int[]
        for h in 1:40
            push!(a, h); push!(b, mod1(h + 1, 40))
            for l in 1:9
                push!(a, h); push!(b, 40 + 9 * (h - 1) + l)
            end
        end
        g = network((a = a, b = b); from = :a, to = :b, directed = false)
        X, _ = T.layout_positions(g, :sparsestress)
        @test length(unique(eachrow(X))) == 400
        @test X == T.layout_positions(g, :sparsestress)[1]
        # only the nodes on one point move: onto a circle about it
        P = [0.0 0.0; 1.0 1.0; 0.0 0.0; 2.0 2.0; -0.0 0.0]
        Q = T.fan_coincident!(copy(P), 0.25)
        @test Q[[2, 4], :] == P[[2, 4], :] && length(unique(eachrow(Q))) == 5
        @test all(v -> hypot(Q[v, 1], Q[v, 2]) ≈ 0.25, (1, 3, 5))
    end

    @testset "stress, sparse stress and force: pieces side by side, isolates beneath" begin
        p = T.nodeid(f, "Pucci")                                                # the Pucci have no ties
        tied = setdiff(1:16, p)
        for rounds in (300, 3000)                                               # however many rounds
            F, _ = T.layout_positions(f, :force; iterations = rounds)
            @test minimum(F[tied, 1]) <= F[p, 1] <= maximum(F[tied, 1]) && F[p, 2] == minimum(F[tied, 2]) - 1
        end
        # a ring of 30, a ring of 20 and two nodes with no ties, under each method that works piece by piece
        two = network((a = [1:30; 31:50], b = [2:30; 1; 32:50; 31]); from = :a, to = :b, directed = false, nodes = (id = collect(1:52),), key = :id)
        for method in T.PIECEWISE
            R, _ = T.layout_positions(two, method)
            @test maximum(R[1:30, 1]) + 1 ≈ minimum(R[31:50, 1])                # the larger first, a step apart
            @test R[51:52, :] == [0.0 minimum(R[1:50, 2])-1; 1.0 minimum(R[1:50, 2])-1]
        end
        ptr, nbr = T.simple_view(two)
        start, members = T.piece_members(ptr, nbr)                             # pieces in the order of their first node
        @test start == [1, 31, 51, 52, 53] && members == 1:52
    end

    @testset "stress: the layout with no stress, on threads as on one, without an array for each pair" begin
        line = network((a = 1:4, b = 2:5); from = :a, to = :b, directed = false)
        X, _ = T.layout_positions(line, :stress)
        @test X ≈ [4 0; 3 0; 2 0; 1 0; 0 0] atol = 1e-6                        # a path lies on a line, a step between neighbours
        n = 120                                                                 # a ring with chords
        g = network((a = [1:n; 1:n], b = [mod1.((1:n) .+ 1, n); mod1.((1:n) .+ 7, n)]); from = :a, to = :b, directed = false)
        ptr, nbr = T.simple_view(g)
        lp, ln = T.induced_lists(ptr, nbr, collect(1:n), zeros(Int, n))
        D = T.step_distances(lp, ln)
        @test D == distances(g)
        stress(P) = sum((hypot(P[i, 1] - P[j, 1], P[i, 2] - P[j, 2]) / D[i, j] - 1)^2 for i in 1:n for j in i+1:n)
        P = T.stress_positions(D, 500, 1e-6)
        @test stress(P) < stress(T.orient(T.classical_scaling(D)))             # the rounds lower the stress of the start
        @test stress(T.stress_positions(D, 5, 0.0)) > stress(T.stress_positions(D, 50, 0.0)) >= stress(T.stress_positions(D, 500, 0.0)) - 1e-9
        T.stress_positions(D, 20, 0.0)
        @test @allocated(T.stress_positions(D, 20, 0.0)) < 5_000_000           # 0.6 MB; 89 MB with three arrays for each pair
        # rounds that run out before the positions settle leave a note, and rounds that suffice leave none
        for method in (:stress, :sparsestress, :backbone, :groups)
            @test !any(nt -> nt.rule == "layout-rounds", T.layout_positions(k, method)[2])
        end
        @test any(nt -> nt.rule == "layout-rounds", T.layout_positions(k, :stress; iterations = 3)[2])
        @test any(nt -> nt.rule == "layout-rounds", T.layout_positions(k, :sparsestress; iterations = 1, pivots = 10)[2])
        old = T.PARALLEL_AT[]
        T.PARALLEL_AT[] = 64
        threaded = T.stress_positions(D, 200, 1e-9)
        T.USE_THREADS[] = false
        serial = T.stress_positions(D, 200, 1e-9)
        T.USE_THREADS[] = true
        T.PARALLEL_AT[] = old
        @test threaded == serial
    end

    @testset "force: forces by chunks of nodes, the same on threads as on one" begin
        n = 120
        g = network((a = [1:n; 1:n], b = [mod1.((1:n) .+ 1, n); mod1.((1:n) .+ 7, n)]); from = :a, to = :b, directed = false)
        ptr, nbr = T.simple_view(g)
        lp, ln = T.induced_lists(ptr, nbr, collect(1:n), zeros(Int, n))
        whole = T.force_positions(lp, ln, 100, T.Random.Xoshiro(1))
        old = T.PARALLEL_AT[]
        T.PARALLEL_AT[] = 64
        threaded = T.force_positions(lp, ln, 100, T.Random.Xoshiro(1))
        T.USE_THREADS[] = false
        serial = T.force_positions(lp, ln, 100, T.Random.Xoshiro(1))
        T.USE_THREADS[] = true
        T.PARALLEL_AT[] = old
        @test threaded == serial == whole                                       # however the nodes are shared out
        @test @allocated(T.force_positions(lp, ln, 50, T.Random.Xoshiro(1))) < 500_000   # 0.1 MB; 1.8 MB with a stack for each node in each round
    end

    @testset "no two nodes on one point, whatever the method" begin
        # a hub with three leaves, a tie apart from it and a node with no ties: nodes with the same neighbours, in pieces
        g = network((a = [1, 1, 1, 5], b = [2, 3, 4, 6]); from = :a, to = :b, directed = false, nodes = (id = collect(1:7),), key = :id)
        for (method, kw) in ((:stress, (;)), (:sparsestress, (pivots = 2,)), (:force, (;)), (:circle, (;)), (:arc, (;)), (:concentric, (center = 1,)),
                             (:concentric, (by = degree(),)), (:tree, (;)), (:radial, (;)), (:layered, (;)), (:groups, (;)), (:backbone, (;)))
            X, _ = T.layout_positions(g, method; kw...)
            @test all(isfinite, X) && length(unique(eachrow(X))) == 7
        end
        # a radial forest hangs from a centre no node holds: the roots are on the first circle, not all at the centre
        R, _ = T.layout_positions(f, :radial)
        @test length(unique(eachrow(R))) == 16 && all(v -> hypot(R[v, 1], R[v, 2]) >= 1 - 1e-9, 1:16)
        # coordinates that are given stay as given
        @test T.layout_positions(g, :given; x = zeros(7), y = zeros(7))[1] == zeros(7, 2)
    end

    @testset "two-mode crossings, counted as inversions" begin
        ptr, nbr = T.simple_view(s)
        brute(pos) = count(pos[a] < pos[c] && pos[b] > pos[d] for a in 1:18 for b in nbr[ptr[a]:ptr[a+1]-1] for c in 1:18 for d in nbr[ptr[c]:ptr[c+1]-1])
        for shift in (0, 3, 7)
            pos = Float64.(vcat(circshift(1:18, shift), circshift(1:14, 2shift)))
            @test T.crossings_two(ptr, nbr, pos, 18) == brute(pos)
        end
        @test T.count_inversions!([3.0, 1.0, 2.0, 2.0, 0.0], zeros(5), 1, 5) == 7
        # every one of 300 nodes tied to every one of 700: a pair of each side's nodes crosses once
        full = network((a = repeat(1:300; inner = 700), b = repeat(301:1000; outer = 300)); modes = (:a, :b))
        fp, fn = T.simple_view(full)
        pos = Float64.(vcat(1:300, 1:700))
        seconds = @elapsed crossings = T.crossings_two(fp, fn, pos, 300)
        @test crossings == binomial(300, 2) * binomial(700, 2)
        @test seconds < 5                                                       # 0.05 s; half a minute comparing every pair of 210,000 ties
    end

    @testset "circle and arc: the order follows the seed" begin
        t = (a = [mod(i * 7919, 300) + 1 for i in 1:300], b = [mod(i * 104_729 + 13, 300) + 1 for i in 1:300])
        g = network(t; from = :a, to = :b, directed = false, multi = :first)
        @test any(s -> parent(seriate(g; seed = s)) != parent(seriate(g; seed = 1)), 2:4)    # here the groups hang on the seed
        for s in 1:4
            @test T.layout_positions(g, :arc; seed = s)[1][:, 1] == parent(seriate(g; seed = s)) .- 1
        end
        @test T.layout_positions(g, :circle; seed = 2)[1] == T.layout_positions(g, :circle; seed = 2)[1]
    end

    @testset "trees, rings and columns" begin
        tr = network((a = [1, 1, 2, 2, 3, 3], b = [2, 3, 4, 5, 6, 7]); from = :a, to = :b, directed = false)
        @test T.layout_positions(tr, :auto)[2][1].value == ":tree"
        X, _ = T.layout_positions(tr, :tree)
        id(v) = T.nodeid(tr, v)
        @test all(X[id(p), 2] > X[id(c), 2] for (p, c) in ((1, 2), (1, 3), (2, 4), (2, 5), (3, 6), (3, 7)))
        @test [X[id(v), 1] for v in 4:7] == [0.0, 1.0, 2.0, 3.0]                # leaves in order, a step apart
        @test X[id(2), 1] == 0.5 && X[id(1), 1] == 1.5                         # parents over the middle of their children
        R, _ = T.layout_positions(k, :radial; root = 1)
        lv = T.bfs_levels(k, T.nodeid(k, 1), :all)
        @test all(v -> isapprox(hypot(R[v, 1], R[v, 2]), lv[v]; atol = 1e-9), 1:34)
        C, _ = T.layout_positions(f, :concentric; center = "Medici")
        lf = T.bfs_levels(f, T.nodeid(f, "Medici"), :all)
        far = maximum(lf) + 1
        @test all(v -> isapprox(hypot(C[v, 1], C[v, 2]), lf[v] < 0 ? far : lf[v]; atol = 1e-9), 1:16)
        B, _ = T.layout_positions(k, :concentric; by = degree(), rings = 3)
        r = [hypot(B[v, 1], B[v, 2]) for v in 1:34]
        @test r[T.nodeid(k, 34)] ≈ 1 && r[T.nodeid(k, 12)] ≈ 3                  # the most ties in the middle ring
        W, notes = T.layout_positions(s, :auto)
        @test notes[1].value == ":twomode"
        @test all(W[1:18, 1] .== 0) && all(W[19:32, 1] .== W[19, 1] .> 0)
        ptr, nbr = T.simple_view(s)
        @test T.crossings_two(ptr, nbr, W[:, 2], 18) <= T.crossings_two(ptr, nbr, Float64.(vcat(1:18, 1:14)), 18)
    end

    @testset "layered: every tie of an acyclic network points down" begin
        dag = network((a = [1, 1, 2, 3, 4, 2, 1], b = [2, 3, 4, 4, 5, 5, 5]); from = :a, to = :b)
        X, _ = T.layout_positions(dag, :layered)
        @test all(X[T.nodeid(dag, a), 2] > X[T.nodeid(dag, b), 2] for (a, b) in zip([1, 1, 2, 3, 4, 2, 1], [2, 3, 4, 4, 5, 5, 5]))
        cyc = network((a = [1, 2, 3], b = [2, 3, 1]); from = :a, to = :b)
        @test all(isfinite, T.layout_positions(cyc, :layered)[1])
    end

    @testset "given, and errors" begin
        X, _ = T.layout_positions(f, :given; x = 1:16, y = 16:-1:1)
        @test X == hcat(1.0:16.0, 16.0:-1:1.0)
        @test_throws TiesError layout(k; method = :spring)
        @test_throws TiesError T.layout_positions(k, :concentric)
        @test_throws TiesError T.layout_positions(k, :given; x = 1:3, y = 1:3)
        @test_throws TiesError T.layout_positions(network((a = 1:2001, b = 2:2002); from = :a, to = :b), :stress)
    end

    @testset "seriate: orders for matrices" begin
        for by in (:communities, :spectral, :rcm, :degree)
            @test sort(parent(seriate(k; by))) == 1:34
        end
        # a path in scrambled node order comes out in path order, one way or the other
        path = network((a = [3, 1, 4, 2], b = [1, 4, 2, 5]); from = :a, to = :b, directed = false)
        for by in (:spectral, :rcm)
            r = parent(seriate(path; by))
            along = [r[T.nodeid(path, v)] for v in (3, 1, 4, 2, 5)]
            @test along == 1:5 || along == 5:-1:1
        end
        @test parent(seriate(k; by = :degree))[T.nodeid(k, 34)] == 1
        @test_throws TiesError seriate(k; by = :tsp)
    end
end
end
