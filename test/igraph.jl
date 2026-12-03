# Every measure against igraph's answer (sna's for brokerage), to a relative 1e-9.

"Two labellings of the nodes give the same groups."
function same_partition(g, p, fixture::Dict)
    theirs = [Int(fixture[string(k)]) for k in g.keys]
    pairs = Set(zip(parent(p), theirs))
    @test length(pairs) == length(unique(parent(p))) == length(unique(theirs))
end

if selected("igraph")
@testset "igraph: M0" begin
    for net in NETS
        g = testnet(net)
        @testset "$net" begin
            modes = g.directed ? ("out", "in", "all") : ("all",)
            for md in modes
                agrees(g, degree(g; mode = Symbol(md)), expected(net, "degree", md))
                isweighted(g) && agrees(g, strength(g; mode = Symbol(md)), expected(net, "strength", md))
            end
            agrees(g, pagerank(g; weights = false), expected(net, "pagerank", "unweighted"))
            isweighted(g) && agrees(g, pagerank(g), expected(net, "pagerank", "weighted"))
            agrees(g, pagerank(g; damping = 0.7, weights = false), expected(net, "pagerank", "damping=0.7"))
            pers = zeros(nnodes(g))
            # igraph's first five vertices, in its own order, which is the fixture's
            igraph_order = [string(r.key) for r in EXPECTED if r.network == net && r.measure == "degree"][1:5]
            for (j, k) in enumerate(igraph_order)
                pers[findfirst(==(k), string.(g.keys))] = j
            end
            agrees(g, pagerank(g; personal = pers, weights = false), expected(net, "pagerank", "personal"))
            # components: the same groups (numbering follows each side's node order)
            same_partition(g, components(g), expected(net, "components", "weak"))
            g.directed && same_partition(g, components(g; mode = :strong), expected(net, "components", "strong"))
            @test T.density(g) ≈ expected1(net, "density") rtol = 1e-12
            @test reciprocity(g) ≈ expected1(net, "reciprocity") rtol = 1e-12
        end
    end
end
end

"Tie values in tie order compared with igraph's, keyed by \"from|to\" (either way round when undirected)."
function agrees_ties(g, values, fixture::Dict; rtol = 1e-9, atol = 1e-12)
    tt = ties(g)
    a, b = g.endpoints
    ok = true
    for (i, (x, y)) in enumerate(zip(getproperty(tt, a), getproperty(tt, b)))
        k = "$x|$y"
        haskey(fixture, k) || (k = "$y|$x")
        e = fixture[k]
        good = (isnan(e) && isnan(values[i])) || isapprox(values[i], e; rtol, atol)
        good || (ok = false; @info "differs" tie = k ours = values[i] igraph = e)
    end
    @test ok
end

# The same network without its weights, for igraph's unweighted runs.
reweight_or(g, weighted) = weighted || !isweighted(g) ? g : dichotomise(g; above = -Inf)

if selected("igraph")
@testset "igraph: M1" begin
    for net in NETS
        g = testnet(net)
        modes = g.directed ? ("out", "in", "all") : ("all",)
        @testset "$net: paths" begin
            for md in modes
                agrees(g, closeness(g; mode = Symbol(md)), expected(net, "closeness", md))
                agrees(g, harmonic(g; mode = Symbol(md)), expected(net, "harmonic", md))
                agrees(g, eccentricity(g; mode = Symbol(md)), expected(net, "eccentricity", md))
                isweighted(g) && agrees(g, closeness(g; mode = Symbol(md), cost = inv), expected(net, "closeness", "$md,cost=inv"))
            end
            agrees(g, betweenness(g), expected(net, "betweenness"))
            agrees_ties(g, tiebetweenness(g), expected(net, "tiebetweenness"))
            if isweighted(g)
                agrees(g, betweenness(g; cost = inv), expected(net, "betweenness", "cost=inv"))
                agrees(g, betweenness(g; cost = g.weightname), expected(net, "betweenness", "cost=weight"))
                agrees_ties(g, tiebetweenness(g; cost = inv), expected(net, "tiebetweenness", "cost=inv"))
            end
            # one sweep for all four, the same answers
            nt = nodes(g, betweenness(), closeness(), harmonic(), eccentricity())
            @test nt.betweenness ≈ parent(betweenness(g)) && isequal(nt.closeness, parent(closeness(g)))
            @test length(T.plan(g, betweenness(), closeness(), harmonic(), eccentricity()).passes) == 1
            @test meandistance(g) ≈ expected1(net, "meandistance") rtol = 1e-12
            @test diameter(g) == expected1(net, "diameter")
            isweighted(g) && @test diameter(g; cost = inv) ≈ expected1(net, "diameter", "cost=inv") rtol = 1e-12
            D = distances(g)
            fx = expected(net, "distance")
            @test all(D[i, j] == fx["$(g.keys[i])|$(g.keys[j])"] for i in 1:nnodes(g), j in 1:nnodes(g))
            if isweighted(g)
                Dw = distances(g; cost = inv)
                fw = expected(net, "distance", "cost=inv")
                @test all(isapprox(Dw[i, j], fw["$(g.keys[i])|$(g.keys[j])"]; rtol = 1e-12) for i in 1:nnodes(g), j in 1:nnodes(g))
            end
            cp = expected(net, "cutpoints")
            @test Set(string.(cutpoints(g))) == Set(k for (k, v) in cp if v == 1)
            br = expected(net, "bridges")
            ours = Set("$(p.first)|$(p.second)" for p in bridges(g))
            @test ours == Set(k for (k, v) in br if v == 1) || ours == Set(join(reverse(split(k, "|")), "|") for (k, v) in br if v == 1) ||
                  length(ours) == count(v -> v == 1, values(br)) && all(k -> haskey(br, k) ? br[k] == 1 : br[join(reverse(split(k, "|")), "|")] == 1, ours)
        end
        @testset "$net: spectral" begin
            if haskey(Dict(string(r.key) => 1 for r in EXPECTED if r.network == net && r.measure == "eigenvector"), string(first(g.keys)))
                agrees(g, eigenvector(g; weights = false), expected(net, "eigenvector", "unweighted"); atol = 1e-10)
                isweighted(g) && agrees(g, eigenvector(g), expected(net, "eigenvector", "weighted"); atol = 1e-10)
            end
            agrees(g, katz(g; alpha = 0.1, weights = false), expected(net, "katz", "alpha=0.1"))
            agrees(g, bonacich(g; beta = 0.1), expected(net, "bonacich", "beta=0.1"))
            agrees(g, bonacich(g; beta = -0.1), expected(net, "bonacich", "beta=-0.1"))
            agrees(g, hubs(g; weights = false), expected(net, "hubs", "unweighted"); atol = 1e-10)
            agrees(g, authorities(g; weights = false), expected(net, "authorities", "unweighted"); atol = 1e-10)
            isweighted(g) && agrees(g, hubs(g), expected(net, "hubs", "weighted"); atol = 1e-10)
            for md in modes
                agrees(g, coreness(g; mode = Symbol(md)), expected(net, "coreness", md))
            end
        end
        @testset "$net: triangles" begin
            agrees(g, clustering(g), expected(net, "clustering"))
            isweighted(g) && !g.directed && agrees(g, clustering(g; method = :barrat), expected(net, "clustering", "barrat"))
            @test transitivity(g) ≈ expected1(net, "transitivity") rtol = 1e-12
            agrees(g, triangles(g), expected(net, "triangles"))
            if g.directed
                tc = triads(g)
                fx = expected(net, "triads")
                @test all(tc.count[i] == fx[tc.type[i]] for i in 1:16)
                dc = dyads(g)
                fd = expected(net, "dyads")
                @test (dc.mutual, dc.asymmetric, dc.null) == (fd["mutual"], fd["asymmetric"], fd["null"])
            end
        end
        @testset "$net: holes and mixing" begin
            agrees(g, constraint(reweight_or(g, false)), expected(net, "constraint", "unweighted"))
            isweighted(g) && agrees(g, constraint(g), expected(net, "constraint", "weighted"))
            @test assortativity(g) ≈ expected1(net, "assortativity", "degree") rtol = 1e-9
            if net == "undirected"
                @test assortativity(g, :size) ≈ expected1(net, "assortativity", "size") rtol = 1e-9
                @test assortativity(g, :group) ≈ expected1(net, "assortativity", "group") rtol = 1e-9
            end
            @test centralisation(g, degree(loops = false)) ≈ expected1(net, "centralisation", "degree") rtol = 1e-9
            if !g.directed
                @test centralisation(g, betweenness()) ≈ expected1(net, "centralisation", "betweenness") rtol = 1e-9
                c = expected1(net, "centralisation", "closeness")
                isnan(c) ? (@test isnan(centralisation(g, closeness()))) : (@test centralisation(g, closeness()) ≈ c rtol = 1e-9)
            end
        end
    end
    @testset "sna: brokerage" begin
        g = testnet("directed")
        groups = [parse(Int, k[2:end]) % 3 + 1 for k in g.keys]
        for (role, col) in zip((:coordinator, :itinerant, :representative, :gatekeeper, :liaison), ("w_I", "w_O", "b_IO", "b_OI", "b_O"))
            agrees(g, brokerage(g; group = groups, role), expected("directed", "brokerage", col))
        end
    end
end
end
