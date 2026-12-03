# Measures with no igraph answer, checked by hand or against NetworkX; reshaping; the rule on weights.

const EXPECTED_NX = Tables.rowtable(readcsv(joinpath(DATA, "expected_nx.csv")))
expected_nx(net, measure, options = "") =
    Dict(string(r.key) => r.value for r in EXPECTED_NX if r.network == net && r.measure == measure && r.options == options)

key_of(g, k) = eltype(g.keys) <: Integer ? parse(Int, k) : k

if selected("measures")
@testset "measures" begin
    @testset "concentration" begin
        t = (a = ["A", "A", "A", "B"], b = ["x", "y", "z", "x"], w = [1.0, 1.0, 2.0, 5.0])
        g = network(t; from = :a, to = :b, weight = :w)
        @test concentration(g)[1] ≈ 0.375
        @test concentration(g; index = :effective)[1] ≈ 1 / 0.375
        @test concentration(g; index = :entropy)[1] ≈ -(2 * 0.25 * log(0.25) + 0.5 * log(0.5))
        @test concentration(g; index = :theil)[1] ≈ log(3) + 2 * 0.25 * log(0.25) + 0.5 * log(0.5)
        @test concentration(g; index = :gini)[1] ≈ 1 / 6
        @test concentration(g; index = :top)[1] ≈ 0.5
        @test concentration(g; index = :top, k = 2)[1] ≈ 0.75
        id(k) = T.nodeid(g, k)                                                  # nodes: A, x, y, z, B
        @test concentration(g)[id("B")] == 1.0 && isnan(concentration(g)[id("x")])   # B has one tie; x has none out
        @test concentration(g; mode = :in)[id("x")] ≈ (1 / 6)^2 + (5 / 6)^2           # x receives 1 and 5
        @test any(n -> n.rule == "concentration-empty", notes(concentration(g)))
        @test hhi([1, 1, 2]) ≈ 0.375 && gini([1, 1, 2]) ≈ 1 / 6 && gini([1, 2]; weights = [2, 1]) ≈ 1 / 6
        @test theil([1, 1, 2]) ≈ log(3) + 2 * 0.25 * log(0.25) + 0.5 * log(0.5)
        @test T.entropy([1, 1]) ≈ log(2) && topshare([3, 1, 1, 5], 2) ≈ 0.8
        lc = lorenz([1, 1, 2])
        @test lc.population ≈ [0, 1 / 3, 2 / 3, 1] && lc.total ≈ [0, 0.25, 0.5, 1]
        @test gini(fill(4.0, 10)) ≈ 0 atol = 1e-15
        @test_throws TiesError concentration(g; index = :hh)
        grp = [Dict("A" => 1, "B" => 1, "x" => 1, "y" => 2, "z" => 2)[k] for k in g.keys]
        d = diversity(g; group = grp)
        @test isnan(d[id("x")])
        @test d[id("A")] ≈ 1 - (0.25^2 + 0.75^2)                                # x in group 1; y and z (weights 1, 2) in group 2
        @test diversity(g; group = grp, index = :entropy)[id("A")] ≈ -(0.25 * log(0.25) + 0.75 * log(0.75))
    end

    @testset "centralisation" begin
        star = T.star_network(6, false, :all)
        @test centralisation(star, degree()) ≈ 1
        @test centralisation(star, betweenness()) ≈ 1
        ring = network((a = 1:6, b = [2, 3, 4, 5, 6, 1]); from = :a, to = :b, directed = false)
        @test centralisation(ring, degree()) == 0
        @test centralisation(ring, closeness()) ≈ 0 atol = 1e-15
    end

    @testset "structural holes" begin
        # a centre c with contacts a, b, d; a and b tied
        g = network((x = ["c", "c", "c", "a"], y = ["a", "b", "d", "b"]); from = :x, to = :y, directed = false)
        c = constraint(g)
        @test c[1] ≈ (1 / 3 + 1 / 6)^2 * 2 + (1 / 3)^2
        @test effectivesize(g)[1] ≈ 3 - 2 * 1 / 3 && efficiency(g)[1] ≈ (3 - 2 / 3) / 3
        parts = [(1 / 3 + 1 / 6)^2, (1 / 3 + 1 / 6)^2, (1 / 3)^2]
        r = parts ./ (sum(parts) / 3)
        @test hierarchy(g)[1] ≈ sum(r .* log.(r)) / (3 * log(3))
        @test hierarchy(network((x = ["c", "c"], y = ["a", "b"]); from = :x, to = :y, directed = false))[1] ≈ 0 atol = 1e-15
        for net in ("karate", "undirected", "directed")
            g = testnet(net)
            fx = expected_nx(net, "effectivesize")
            es = effectivesize(g)
            @test all(isapprox(es[T.nodeid(g, key_of(g, k))], v; rtol = 1e-9) for (k, v) in fx)
        end
    end

    @testset "clustering by NetworkX" begin
        g = testnet("undirected")
        fx = expected_nx("undirected", "clustering", "onnela")
        c = clustering(g; method = :onnela)
        # NetworkX gives 0 where we give NaN (fewer than two neighbours)
        @test all(isnan(c[i]) ? fx[string(k)] == 0 : isapprox(c[i], fx[string(k)]; rtol = 1e-9) for (i, k) in enumerate(g.keys))
        k = T.karate()
        rc = richclub(k)
        fr = expected_nx("karate", "richclub")
        @test all(isapprox(rc.coefficient[i], fr[string(rc.k[i])]; rtol = 1e-12) for i in eachindex(rc.k) if haskey(fr, string(rc.k[i])))
        rn = richclub(k; normalise = true, draws = 4)
        @test hasproperty(rn, :normalised) && isequal(rn.coefficient, rc.coefficient)
    end

    @testset "homophily and segregation" begin
        g = network((x = ["a1", "b1", "a1"], y = ["a2", "b2", "b1"]); from = :x, to = :y, directed = false,
                    nodes = (id = ["a1", "a2", "b1", "b2"], grp = ["a", "a", "b", "b"]), key = :id)
        @test homophily(g, :grp) ≈ (1 - 2) / 3
        @test segregation(g, :grp) ≈ 0.5
        col = homophily(g, :grp; index = :coleman)
        @test col.group == ["a", "b"] && col.within ≈ [2 / 3, 2 / 3] && col.expected ≈ [1 / 3, 1 / 3]   # a1's two ties and a2's one
        s = segregation(g, :grp; index = :spectral)
        λ = sqrt(0.5)
        @test s[1] ≈ λ / ((1 + 1 / λ) / 2) && s[2] ≈ (1 / λ) * λ / ((1 + 1 / λ) / 2)
        clique = network((x = ["a", "a", "b"], y = ["b", "c", "c"]); from = :x, to = :y, directed = false)
        @test all(segregation(clique, [1, 1, 1]; index = :spectral) .≈ 1)
    end

    @testset "assortativity where the value does not vary" begin
        k = T.karate()
        @test all(x -> isnan(assortativity(k, fill(x, 34))), (0.1, 0.3, 1.0, 2.7))      # 0/0, not a ratio of rounding errors
        d = testnet("directed")
        @test isnan(assortativity(d, fill(0.1, nnodes(d))))
        # a large mean with a small spread keeps its digits
        x = [1e9 + v % 2 for v in 1:34]
        @test assortativity(k, x) ≈ assortativity(k, x .- 1e9) rtol = 1e-9
    end

    @testset "eigenvector centrality where a component has no cycle" begin
        dag = network((a = [1, 1, 2], b = [2, 3, 3]); from = :a, to = :b)
        e = eigenvector(dag)
        @test all(iszero, e) && any(n -> n.rule == "eigen-acyclic", notes(e)) && !any(n -> n.rule == "eigen-maxiter", notes(e))
        # a cycle and, apart from it, a tie: the iteration settles on the cycle and leaves the tie's nodes at 0
        mixed = network((a = [1, 2, 3, 4], b = [2, 3, 1, 5]); from = :a, to = :b)
        e = eigenvector(mixed)
        @test parent(e) ≈ [1, 1, 1, 0, 0] && !any(n -> n.rule == "eigen-maxiter", notes(e))
        @test parent(eigenvector(mixed; mode = :out)) ≈ [1, 1, 1, 0, 0]
        none = network((a = Int[], b = Int[]); from = :a, to = :b)
        @test isempty(eigenvector(none)) && isempty(hubs(none)) && isempty(authorities(none))
    end

    @testset "notes say whether an iteration settled" begin
        k = T.karate()
        because(s, rule) = only(n.because for n in notes(s) if n.rule == rule)
        @test occursin("<", because(pagerank(k), "pagerank-converged")) && !any(n -> n.rule == "pagerank-maxiter", notes(pagerank(k)))
        for (s, rule) in ((pagerank(k; maxiter = 3), "pagerank"), (eigenvector(k; maxiter = 3), "eigen"),
                          (katz(k; alpha = 0.05, maxiter = 2), "katz"), (bonacich(k; beta = 0.14, maxiter = 5), "bonacich"),
                          (hubs(k; maxiter = 2), "eigen"), (authorities(k; maxiter = 2), "eigen"))
            @test occursin("≥", because(s, rule * "-converged"))
            @test any(n -> n.rule == rule * "-maxiter" && n.value == "no", notes(s))
        end
        # one report for all of them: the same notes from the same facts
        for (s, rule) in ((pagerank(k), "pagerank"), (eigenvector(k), "eigen"), (hubs(k), "eigen"), (katz(k; alpha = 0.05), "katz"),
                          (bonacich(k; beta = 0.1), "bonacich"), (segregation(k, [isodd(v) for v in 1:34]; index = :spectral), "segregation"))
            @test occursin("<", because(s, rule * "-converged")) && !any(n -> n.rule == rule * "-maxiter", notes(s))
        end
        r = T.convergence_notes("x", "change", 7, 0.5, 0.1, 7)
        @test [n.rule for n in r] == ["x-converged", "x-maxiter"] && r[1].value == "7" && occursin("0.5 ≥ tol = 0.1", r[1].because)
        @test [n.rule for n in T.convergence_notes("x", "change", 3, 0.01, 0.1, 7)] == ["x-converged"]
    end

    @testset "ties in triangles" begin
        k = T.karate()
        tt = ties(k, embeddedness(), overlap())
        i = findfirst(j -> tt.a[j] == 1 && tt.b[j] == 2, eachindex(tt.a))
        @test tt.embeddedness[i] == 7 && tt.overlap[i] ≈ 7 / 16
        @test_throws TiesError nodes(k, embeddedness())
    end

    @testset "paths" begin
        k = T.karate()
        p = path(k, 17, 26)
        @test first(p) == 17 && last(p) == 26 && length(p) - 1 == distance(k, 17, 26)
        @test all(hastie(k, p[i], p[i+1]) for i in 1:length(p)-1)
        @test Set(reach(k, 1; steps = 1)) == Set(neighbours(k, 1))
        @test length(reach(k, 1)) == 33
        # any number of steps: 2.0 and 2.9 reach as far as 2, Inf everywhere
        line = network((a = 1:5, b = 2:6); from = :a, to = :b, directed = false)
        @test reach(line, 1; steps = 2.0) == reach(line, 1; steps = 2.9) == reach(line, 1; steps = 2) == [2, 3]
        @test reach(line, 1; steps = Inf) == 2:6
        @test_throws TiesError reach(line, 1; steps = "2")
        f = T.florentine()
        @test distance(f, "Medici", "Pucci") == Inf && isempty(path(f, "Medici", "Pucci"))
        e = ego(f, "Medici")
        @test nnodes(e) == 7 && "Medici" in e.keys
        @test_throws TiesError distances(k; budget = 100)
        @test size(distances(k, [1, 34])) == (2, 34)
        d = testnet("directed")
        @test distance(d, "n01", "n02"; cost = inv) ≈ distances(d, ["n01"]; cost = inv)[1, T.nodeid(d, "n02")]
    end

    @testset "the rule on weights" begin
        # igraph reads a weight as a length in betweenness, closeness and distances; here a weight is
        # a tie's strength, and these measures count steps unless `cost` gives a length. The fixtures
        # hold igraph's answers both ways: with weights = NA (steps) and with the weights as lengths.
        g = testnet("directed")
        agrees(g, betweenness(g), expected("directed", "betweenness"))                          # igraph, weights = NA
        agrees(g, betweenness(g; cost = :weight), expected("directed", "betweenness", "cost=weight"))  # igraph's default here
        @test any(n -> n.rule == "paths-cost", notes(betweenness(g; cost = inv)))
        @test_throws TiesError betweenness(g; cost = :value)
        @test_throws TiesError betweenness(g; cost = w -> w - 5.0)       # negative lengths
        @test_throws TiesError closeness(T.karate(); cost = inv)          # no weights to invert
    end

    @testset "sampled betweenness" begin
        g = T.karate()
        exact = betweenness(g)
        est = betweenness(g; sample = 50_000, seed = 3)
        bound = parse(Float64, match(r"within ([0-9.e-]+)", only(n.because for n in notes(est) if n.rule == "betweenness-sampled"))[1])
        @test maximum(abs.(est .- exact)) <= bound
        T.USE_THREADS[] = false
        est1 = betweenness(g; sample = 50_000, seed = 3)
        T.USE_THREADS[] = true
        @test parent(est1) == parent(est)
        @test parent(betweenness(g; sample = 50_000, seed = 4)) != parent(est)
        @test parent(betweenness(g; sample = 500, seed = -1)) == parent(betweenness(g; sample = 500, seed = -1))     # any integer is a seed
    end

    @testset "threads give the same measures" begin
        n = 2000
        a = [mod(i * 7919, n) + 1 for i in 1:12_000]
        b = [mod(i * 104_729 + 13, n) + 1 for i in 1:12_000]
        w = [Float64(mod(i, 13)) + 1 for i in 1:12_000]
        g = network((a = a, b = b, w = w); from = :a, to = :b, weight = :w, multi = :sum)
        ms = (betweenness(), closeness(), harmonic(), eccentricity(), :bc => betweenness(cost = inv), pagerank(),
              eigenvector(mode = :out), coreness(), clustering(), constraint(), components(), katz(alpha = 0.01))
        old = T.PARALLEL_AT[]
        T.PARALLEL_AT[] = 64
        threaded = nodes(g, ms...)
        T.USE_THREADS[] = false
        serial = nodes(g, ms...)
        T.USE_THREADS[] = true
        T.PARALLEL_AT[] = old
        for nm in keys(serial)
            @test isequal(getproperty(serial, nm), getproperty(threaded, nm))
        end
        @test isequal(parent(closeness(g)), threaded.closeness)          # 64 searches at once, as one at a time
    end

    @testset "coreness: peeling by levels on threads, as one at a time" begin
        n = 20_000
        a = [i % 3 == 0 ? mod(i * 31, 50) + 1 : mod(i * 7919, n) + 1 for i in 1:200_000]      # hubs among 1–50
        b = [mod(i * 104_729 + 13, n) + 1 for i in 1:200_000]
        old = T.PARALLEL_AT[]
        for directed in (true, false)
            g = network((a = a, b = b); from = :a, to = :b, directed, multi = :first)
            for mode in (directed ? (:out, :in, :all) : (:all,))
                T.PARALLEL_AT[] = typemax(Int)
                one_at_a_time = parent(coreness(g; mode))
                T.PARALLEL_AT[] = 8
                by_levels = parent(coreness(g; mode))
                @test by_levels == one_at_a_time
            end
        end
        T.PARALLEL_AT[] = old
    end

    @testset "reshaping" begin
        f = T.florentine()
        @test nnodes(giant(f)) == 15 && nties(giant(f)) == 20 && !("Pucci" in giant(f).keys)
        s = subnetwork(f, ["Medici", "Tornabuoni", "Ridolfi", "Pucci"])
        @test s.keys == ["Medici", "Pucci", "Ridolfi", "Tornabuoni"] && nties(s) == 3
        @test nnodes(subnetwork(f, r -> startswith(r.family, "M"))) == 1
        d = network((a = ["x", "y", "x"], b = ["y", "x", "z"], w = [1.0, 3.0, 2.0]); from = :a, to = :b, weight = :w)
        u = symmetrise(d)
        @test !u.directed && weight(u, "y", "x") == 4.0 && nties(u) == 2
        @test weight(symmetrise(d; combine = :max), "x", "y") == 3.0
        @test nties(symmetrise(d; rule = :both)) == 1
        r = reverse(d)
        @test weight(r, "z", "x") == 2.0 && !hastie(r, "x", "z")
        @test weight(reweight(d, w -> 2w), "x", "z") == 4.0
        dd = dichotomise(d; above = 1.5)
        @test !isweighted(dd) && nties(dd) == 2 && !hastie(dd, "x", "y")
        c = contract(d, [1, 1, 2])
        @test nnodes(c) == 2 && weight(c, 1, 1) == 4.0 && weight(c, 1, 2) == 2.0
        @test nnodes(contract(d, [1, 1, 2]; loops = false)) == 2 && nties(contract(d, [1, 1, 2]; loops = false)) == 1
        k = T.karate()
        @test sparse(k) == transpose(sparse(k)) && sum(sparse(k)) == 156
        @test nties(network(sparse(k))) == 78
        @test nties(network(Matrix(sparse(d)); keys = d.keys)) == 3
    end

    @testset "profile" begin
        p = profile(T.karate())
        @test p.nodes == [34] && p.ties == [78] && p.density ≈ [expected1("karate", "density")]
        @test p.transitivity ≈ [expected1("karate", "transitivity")] && p.meandistance ≈ [expected1("karate", "meandistance")]
        @test p.diameter == [5] && p.assortativity ≈ [expected1("karate", "assortativity", "degree")]
        @test p.centralisation ≈ [expected1("karate", "centralisation", "degree")] && p.distances == ["exact"]
        @test profile(testnet("directed")).components == [2]
    end

    @testset "plans" begin
        g = testnet("directed")
        p = T.plan(g, betweenness(), closeness(), closeness(mode = :in), pagerank(), harmonic(cost = inv))
        @test length(p.passes) == 4
        @test occursin("betweenness, closeness", sprint(show, p))
    end
end
end
