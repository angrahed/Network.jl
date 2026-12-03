if selected("build")
@testset "build" begin
    @testset "ids in order of first appearance" begin
        t = (a = ["c", "a", "b"], b = ["a", "d", "c"])
        g = network(t; from = :a, to = :b)
        @test g.keys == ["c", "a", "d", "b"]
        @test nnodes(g) == 4 && nties(g) == 3
        # integers coded directly, in the same order
        gi = network((a = [30, 10, 20], b = [10, 40, 30]); from = :a, to = :b)
        @test gi.keys == [30, 10, 40, 20] && gi.report.strategy === :direct
        # integers spread too widely are hashed, with the same answer
        gw = network((a = [30, 10, 2^40], b = [10, 40, 30]); from = :a, to = :b)
        @test gw.keys == [30, 10, 40, 2^40] && gw.report.strategy === :hash
        # so are integers beyond Int64, such as hashes held as UInt64, however close together
        far = typemax(UInt64) .- UInt64[2, 1, 0]
        gf = network((a = far[[1, 2]], b = far[[2, 3]]); from = :a, to = :b)
        @test gf.keys == far && gf.report.strategy === :hash
        # pooled columns go through their pools, with different pools on each side
        gp = network((a = PooledArray(["c", "a", "b"]), b = PooledArray(["a", "d", "c"])); from = :a, to = :b)
        @test gp.keys == ["c", "a", "d", "b"] && gp.report.strategy === :pool
        @test ties(gp) == ties(g)
    end

    @testset "neighbours sorted, ties in transposed" begin
        t = (a = [3, 1, 3, 2, 3], b = [1, 2, 2, 3, 4])
        g = network(t; from = :a, to = :b)          # ids: 3→1, 1→2, 2→3, 4→4
        @test g.outnbr[T.outrange(g, 1)] == [2, 3, 4]  # node 3 (id 1) has ties to 1, 2 and 4 (ids 2, 3, 4), sorted
        @test neighbours(g, 3) == [1, 2, 4]
        @test neighbours(g, 2; mode = :in) == [3, 1]       # in node order: 3 came first
        @test neighbours(g, 2; mode = :all) == [3, 1]
        @test hastie(g, 3, 4) && !hastie(g, 4, 3)
        for v in 1:nnodes(g), k in T.inrange(g, v)
            @test T.findtie(g, g.innbr[k], v) != 0
        end
    end

    @testset "repeated pairs" begin
        t = (a = ["x", "x", "y", "x"], b = ["y", "y", "x", "y"], w = [1.0, 2.0, 5.0, 4.0])
        err = try network(t; from = :a, to = :b, weight = :w); nothing catch e; e end
        @test err isa TiesError && occursin("2 rows repeat", err.msg) && occursin("\"x\" → \"y\"", err.msg)
        @test weight(network(t; from = :a, to = :b, weight = :w, multi = :sum), "x", "y") == 7.0
        @test weight(network(t; from = :a, to = :b, weight = :w, multi = :first), "x", "y") == 1.0
        @test weight(network(t; from = :a, to = :b, weight = :w, multi = :last), "x", "y") == 4.0
        gc = network(t; from = :a, to = :b, weight = :w, multi = :count)
        @test weight(gc, "x", "y") == 3 && weight(gc, "y", "x") == 1 && gc.report.merged == 2
        # undirected: x–y and y–x are one pair
        u = network(t; from = :a, to = :b, weight = :w, directed = false, multi = :sum)
        @test nties(u) == 1 && weight(u, "y", "x") == 12.0 && u.report.merged == 3
        err = try network(t; from = :a, to = :b, directed = false); nothing catch e; e end
        @test occursin("one pair", err.msg)
        # no weight column: counts become the weights
        gn = network(t; from = :a, to = :b, multi = :sum)
        @test isweighted(gn) && weight(gn, "x", "y") == 3
        @test !isweighted(network(t; from = :a, to = :b, multi = :first))
        # a long run of repeats goes through the packed sort, and keeps row order
        big = (a = fill(1, 40), b = vcat(collect(20:-1:1), collect(20:-1:1)), w = collect(1.0:40.0))
        gb = network(big; from = :a, to = :b, weight = :w, multi = :first)
        @test [weight(gb, 1, j) for j in 1:20] == collect(20.0:-1.0:1.0)
        gl = network(big; from = :a, to = :b, weight = :w, multi = :last)
        @test [weight(gl, 1, j) for j in 1:20] == collect(40.0:-1.0:21.0)
    end

    @testset "missing values, self-ties and strict" begin
        t = (a = ["x", missing, "y", "z", "z"], b = ["y", "x", "y", "x", missing], w = [1.0, 2.0, 3.0, missing, 1.0])
        g = network(t; from = :a, to = :b, weight = :w)
        r = g.report
        @test r.missing_endpoint == 2 && r.missing_weight == 1 && g.loops == 1 && nties(g) == 2
        @test occursin("2 rows dropped, a or b missing", sprint(show, MIME"text/plain"(), g))
        @test nties(network(t; from = :a, to = :b, weight = :w, loops = false)) == 1
        @test_throws TiesError network(t; from = :a, to = :b, weight = :w, strict = true)
        @test degree(network((a = [1, 1], b = [1, 2]); from = :a, to = :b, directed = false)) == [3, 1]
        @test degree(network((a = [1, 1], b = [1, 2]); from = :a, to = :b); mode = :all) == [3, 1]
        @test degree(network((a = [1, 1], b = [1, 2]); from = :a, to = :b); mode = :all, loops = false) == [1, 1]
        @test_throws TiesError network(t; from = :a, to = :c)
        err = try network(t; from = :a, to = :bb); nothing catch e; e end
        @test occursin("did you mean `b`", err.msg)
    end

    @testset "node tables" begin
        t = (a = ["x", "y", "q"], b = ["y", "z", "x"])
        people = (name = ["z", "y", "x", "w"], age = [30, 40, 50, 60])
        err = try network(t; from = :a, to = :b, nodes = people, key = :name); nothing catch e; e end
        @test occursin("1 endpoints", err.msg) && occursin("\"q\"", err.msg)
        g = network(t; from = :a, to = :b, nodes = people, key = :name, unmatched = :drop)
        @test g.keys == ["z", "y", "x", "w"] && nties(g) == 2 && g.report.unknown == 1
        nt = nodes(g, degree())
        @test nt.name == ["z", "y", "x", "w"] && nt.age == [30, 40, 50, 60] && nt.degree == [1, 2, 1, 0]
        ga = network(t; from = :a, to = :b, nodes = people, key = :name, unmatched = :add)
        @test ga.keys == ["z", "y", "x", "w", "q"] && isequal(nodes(ga).age, [30, 40, 50, 60, missing])
        @test_throws TiesError network(t; from = :a, to = :b, nodes = (name = ["x", "x"],), key = :name, unmatched = :add)
    end

    @testset "tables out in the source's type" begin
        df = DataFrame(a = ["x", "y", "x"], b = ["y", "z", "z"], w = [1.0, 2.0, 3.0], year = [2020, 2021, 2022])
        g = network(df; from = :a, to = :b, weight = :w, key = :iso3)
        nt = nodes(g, degree(), strength(mode = :out))
        @test nt isa DataFrame && names(nt) == ["iso3", "degree", "strength_out"]
        tt = ties(g)
        @test tt isa DataFrame && tt.year == [2020, 2022, 2021] && tt.w == [1.0, 3.0, 2.0]
        # nothing shares memory with the source
        tt.year[1] = 0
        @test df.year[1] == 2020
        @test nodes(network((a = [1], b = [2]); from = :a, to = :b)) isa NamedTuple
        # columns combined by :sum leave the other columns out
        g2 = network(DataFrame(a = ["x", "x"], b = ["y", "y"], w = [1, 2], k = [1, 2]); from = :a, to = :b, weight = :w, multi = :sum)
        @test names(ties(g2)) == ["a", "b", "w"]
        @test_throws TiesError nodes(g, degree(), degree())
        @test names(nodes(g, degree(), :indeg => degree(mode = :in))) == ["iso3", "degree", "indeg"]
        @test_throws TiesError nodes(g, degree)
    end

    @testset "threads give the same network" begin
        n = 3000
        a = [mod(i * 7919, n) + 1 for i in 1:40_000]
        b = [mod(i * 104_729 + 13, n) + 1 for i in 1:40_000]
        w = [Float64(mod(i, 97)) / 7 for i in 1:40_000]
        t = (a = string.(a), b = b, w = w)
        T.USE_THREADS[] = false
        g1 = network((a = a, b = b, w = w); from = :a, to = :b, weight = :w, multi = :sum)
        p1 = pagerank(g1)
        T.USE_THREADS[] = true
        g2 = network((a = a, b = b, w = w); from = :a, to = :b, weight = :w, multi = :sum)
        p2 = pagerank(g2)
        @test g1.keys == g2.keys && g1.outnbr == g2.outnbr && g1.outw == g2.outw && g1.innbr == g2.innbr && g1.inpos == g2.inpos
        @test parent(p1) == parent(p2)                  # the same bits
        # PARALLEL_AT lowered so that every threaded path runs on a small table
        old = T.PARALLEL_AT[]
        T.PARALLEL_AT[] = 64
        g3 = network((a = a, b = b, w = w); from = :a, to = :b, weight = :w, multi = :sum)
        p3 = pagerank(g3)
        T.PARALLEL_AT[] = old
        @test g1.keys == g3.keys && g1.outnbr == g3.outnbr && g1.outw == g3.outw && g1.innbr == g3.innbr
        @test isapprox(parent(p1), parent(p3); rtol = 1e-12)
    end

    @testset "more chunks than nodes: a few nodes with many rows" begin
        # as world trade: 226 countries, 11.6 million rows. With more chunks than nodes the
        # chunks past the last node were once a range beyond it, read and written under @inbounds.
        @test all(r -> isempty(r) || last(r) <= 5, T.balanced([1, 101, 201, 301, 401, 501], 12))
        @test reduce(vcat, collect.(T.balanced([1, 101, 201, 301, 401, 501], 12))) == 1:5
        a = [mod(i, 5) + 1 for i in 1:100_000]
        b = [mod(i * 7, 6) + 1 for i in 1:100_000]
        old = T.PARALLEL_AT[]
        T.PARALLEL_AT[] = 64
        g = network((a = a, b = b, w = ones(100_000)); from = :a, to = :b, weight = :w, multi = :sum)
        u = network((a = a, b = b); from = :a, to = :b, directed = false, multi = :count)
        T.PARALLEL_AT[] = old
        g1 = network((a = a, b = b, w = ones(100_000)); from = :a, to = :b, weight = :w, multi = :sum)
        @test g.outnbr == g1.outnbr && g.outw == g1.outw && sum(g.outw) == 100_000
        u1 = network((a = a, b = b); from = :a, to = :b, directed = false, multi = :count)
        @test nnodes(u) == 6 && u.outnbr == u1.outnbr && u.outw == u1.outw && sum(u.outw[k] for k in T.tie_entries(u)) == 100_000
    end
end
end

# A variable assigned more than once and captured by a closure is boxed: every
# use becomes dynamic, and a closure run on threads shares it with the others.
# One such variable made the threaded betweenness wrong before this test.
selected("boxes") && @testset "no boxed variables" begin
    boxed = String[]
    for name in names(Ties; all = true)
        isdefined(Ties, name) || continue
        f = getfield(Ties, name)
        f isa Function || continue
        for m in methods(f)
            parentmodule(m) === Ties || continue
            src = try
                Base.uncompressed_ast(m)
            catch
                continue
            end
            occursin("Core.Box", string(src)) && push!(boxed, "$(m.name) at $(basename(string(m.file))):$(m.line)")
        end
    end
    isempty(boxed) || @info "boxed variables" boxed
    @test isempty(boxed)
end

selected("build") && @testset "hashing on threads gives the same ids" begin
    n = 50_000
    a = ["k" * string(mod(i * 7919, 3001)) for i in 1:n]
    b = [i % 97 == 0 ? missing : "k" * string(mod(i * 104_729 + 13, 3001)) for i in 1:n]
    seed = ["k" * string(i) for i in 3000:-1:2000]
    old = T.PARALLEL_AT[]
    T.PARALLEL_AT[] = 64
    c1 = T.code_endpoints(a, b, seed, :add)
    T.USE_THREADS[] = false
    c2 = T.code_endpoints(a, b, seed, :add)
    T.USE_THREADS[] = true
    T.PARALLEL_AT[] = old
    @test c1.keys == c2.keys && c1.src == c2.src && c1.dst == c2.dst
    @test c1.keys[1:1001] == seed && count(iszero, c1.dst) == n ÷ 97
end

# The same bits on 2, 3 and 7 threads: each count runs in a process of its own.
selected("threads") && @testset "the same bits on 2, 3 and 7 threads" begin
    script = joinpath(@__DIR__, "threads", "digest.jl")
    project = dirname(Base.active_project())
    digests = [readchomp(`$(Base.julia_cmd()) --project=$project -t $k $script`) for k in (2, 3, 7)]
    @test allequal(digests)
end
