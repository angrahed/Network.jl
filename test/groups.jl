# Milestone 3: communities, cliques and cores, backbones, two-mode networks,
# economic complexity, similarity and positions. igraph, sna, concorR,
# blockmodeling, backbone, vegan and economiccomplexity decide the numbers
# (test/R/groups.R); NetworkX, cpnet and the Growth Lab's ecomplexity where R
# has no answer (test/python/groups.py).

const EXPECTED_G = Tables.rowtable(readcsv(joinpath(DATA, "expected_groups.csv")))
const EXPECTED_GNX = Tables.rowtable(readcsv(joinpath(DATA, "expected_groups_nx.csv")))

fixture(rows, net, measure, options) =
    Dict(string(r.key) => Float64(r.value) for r in rows if r.network == net && r.measure == measure && r.options == options)
gr(net, measure, options = "") = fixture(EXPECTED_G, net, measure, options)
gnx(net, measure, options = "") = fixture(EXPECTED_GNX, net, measure, options)
gr1(net, measure, options = "") = only(values(gr(net, measure, options)))

"A pair's value whichever way round the fixture lists it, or `nothing`."
pairval(d, a, b) = get(d, "$a|$b", get(d, "$b|$a", nothing))

"The fixture's labels in the network's node order."
labels_of(g, d) = [Int(d[string(k)]) for k in g.keys]

"Pair values of a table's first two columns and its column `col` agree with the fixture's, and there are as many."
function pairs_agree(t, col, fix; rtol = 1e-9, atol = 1e-12, directed = false)
    cols = Tables.columns(t)
    a, b, v = Tables.getcolumn(cols, 1), Tables.getcolumn(cols, 2), Tables.getcolumn(cols, col)
    @test length(v) == length(fix)
    ok = true
    for i in eachindex(v)
        e = directed ? get(fix, "$(a[i])|$(b[i])", nothing) : pairval(fix, a[i], b[i])
        good = e !== nothing && isapprox(v[i], e; rtol, atol)
        good || (ok = false; QUIET[] || @info "differs" a = a[i] b = b[i] ours = v[i] theirs = e)
    end
    @test ok
end

"""
A test network with its nodes in igraph's order, for results that hang on
exact ties, which the order of the nodes breaks: igraph numbers the karate
club 1 to 34, and the vertices of a data frame's `from` column before those
of its `to` column.
"""
function in_r_order(net)
    if net == "karate"
        t = (a = first.(T.KARATE), b = last.(T.KARATE))
        return network(t; from = :a, to = :b, directed = false, nodes = (member = 1:34,), key = :member)
    elseif net == "directed"
        order = unique(vcat(DIRECTED_T.from, DIRECTED_T.to))
        return network(DIRECTED_T; from = :from, to = :to, weight = :weight, nodes = (node = order,), key = :node)
    end
    testnet(net)                  # the Florentine families and the undirected network are in igraph's order already
end

const TRADE = readcsv(joinpath(DATA, "trade.csv"))
trade_network() = network(TRADE; modes = (:country, :product), weight = :value)

if selected("groups")
@testset "groups" begin
    @testset "modularity and comparing partitions, against igraph" begin
        for net in NETS
            g = testnet(net)
            p3 = labels_of(g, gr(net, "partition", "mod3"))
            p4 = labels_of(g, gr(net, "partition", "mod4"))
            @test modularity(g, p3; weights = false) ≈ gr1(net, "modularity", "mod3") rtol = 1e-9
            @test modularity(g, p3; weights = false, resolution = 0.5) ≈ gr1(net, "modularity", "mod3,resolution=0.5") rtol = 1e-9
            isweighted(g) && @test modularity(g, p3) ≈ gr1(net, "modularity", "mod3,weighted") rtol = 1e-9
            @test modularity(g, components(g); weights = false) ≈ gr1(net, "modularity", "components") rtol = 1e-9 atol = 1e-12
            for (m, index) in ("vi" => :vi, "nmi" => :nmi, "split.join" => :splitjoin, "rand" => :rand, "adjusted.rand" => :adjustedrand)
                @test compare(p3, p4; index) ≈ gr1(net, "compare", "mod3,mod4,$m") rtol = 1e-9 atol = 1e-12
                @test compare(p3, components(g); index) ≈ gr1(net, "compare", "mod3,components,$m") rtol = 1e-9 atol = 1e-12
            end
        end
        @test compare([1, 1, 2], ["a", "a", "b"]) == 1.0
        @test_throws TiesError compare([1, 2], [1, 2, 3])
    end

    @testset "Leiden and Louvain reach igraph's best" begin
        for net in ("karate", "florentine", "undirected")
            g = testnet(net)
            best = maximum(modularity(g, communities(g; seed, weights = false); weights = false) for seed in 1:10)
            net != "undirected" && @test best ≈ gr1(net, "optimal_modularity") atol = 1e-9
            @test best >= gr1(net, "best_modularity", "leiden,louvain") - 1e-9
            louvain = maximum(modularity(g, communities(g; method = :louvain, seed, weights = false); weights = false) for seed in 1:10)
            @test louvain >= gr1(net, "best_modularity", "leiden,louvain") - 0.01
            if isweighted(g)
                bestw = maximum(modularity(g, communities(g; seed)) for seed in 1:10)
                @test bestw >= gr1(net, "best_modularity", "leiden,weighted") - 1e-9
            end
            # Leiden's groups are connected
            p = communities(g; weights = false)
            @test all(c -> length(sizes(components(subnetwork(g, parent(p) .== c)))) == 1, 1:length(sizes(p)))
            @test parent(communities(g; seed = 7)) == parent(communities(g; seed = 7))
        end
        k = T.karate()
        @test length(sizes(communities(k; objective = :cpm, resolution = 1.5))) == 34
        @test parent(communities(k; objective = :cpm, resolution = 0.0)) == parent(components(k))
        @test_throws TiesError communities(k; objective = :cpm)
        @test_throws TiesError communities(k; method = :leidn)
    end

    @testset "Leiden stops when a pass gains too little, and its note says how it ended" begin
        t = (a = [mod(i * 7919, 300) + 1 for i in 1:300], b = [mod(i * 104_729 + 13, 300) + 1 for i in 1:300])
        g = network(t; from = :a, to = :b, directed = false, multi = :first)
        passes(p) = only((parse(Int, n.value), n.because) for n in notes(p) if n.rule == "communities-passes")
        q(p) = modularity(g, p)
        full, why = passes(communities(g; tol = 0))                # until a pass moves no node
        @test full > 3 && why == "until a pass moved no node"
        np, why = passes(communities(g))                           # by default, until a pass gains no more than 0.001
        @test 2 <= np < full && occursin("no more than tol = 0.001", why)
        # the default is the first passes of the longer run, and never worse than the two passes igraph makes
        @test parent(communities(g)) == parent(communities(g; tol = 0, iterations = np))
        @test q(communities(g; iterations = 2)) <= q(communities(g)) <= q(communities(g; tol = 0))
        @test q(communities(g; tol = 0)) - q(communities(g)) < 0.001
        @test passes(communities(g; iterations = 1)) == (1, "iterations = 1")
        @test_throws TiesError communities(g; tol = -1)
        for method in (:leiden, :louvain), objective in (:modularity, :cpm)   # the same rule for Louvain and for the constant Potts model
            kw = objective === :cpm ? (; method, objective, resolution = 0.01) : (; method, objective)
            @test first(passes(communities(g; kw...))) <= first(passes(communities(g; tol = 0, kw...)))
        end
        T.PASS_CAP[] = 2
        try
            np, why = passes(communities(g; tol = 0))
            @test np == 2 && occursin("cap of 2 passes", why) && occursin("still moved nodes", why)
            np, why = passes(communities(g; tol = 1e-9))
            @test np == 2 && occursin("cap of 2 passes", why) && occursin("more than tol = 1e-09", why)
        finally
            T.PASS_CAP[] = 100
        end
        # the constant Potts model's objective against its definition: ties within groups less γ for each pair of nodes
        k = T.karate()
        c = T.cgraph(k, false)
        labels = [isodd(v) ? 1 : 2 for v in 1:34]
        inside = sum(2 for v in 1:34 for u in neighbours(k, k.keys[v]) if T.nodeid(k, u) > v && labels[T.nodeid(k, u)] == labels[v])
        @test T.objective_of(c, labels, 0.05, true) ≈ (inside - 0.05 * (17^2 + 17^2)) / (2 * 78)
        @test T.objective_of(c, labels, 1.0, false) ≈ modularity(k, labels)
    end

    @testset "directed modularity: no single move improves Leiden's groups" begin
        g = testnet("directed")
        p = parent(communities(g))
        q = modularity(g, p)
        better = 0
        for v in 1:nnodes(g), u in T.neighbour_ids(g, v, :all)
            p[u] == p[v] && continue
            moved = copy(p)
            moved[v] = p[u]
            modularity(g, moved) > q + 1e-12 && (better += 1)
        end
        @test better == 0
        @test q > modularity(g, components(g))
    end

    @testset "label propagation ends with each node's label among its neighbours' most common" begin
        for net in ("karate", "undirected")
            g = testnet(net)
            p = parent(communities(g; method = :labels, weights = false))
            ok = true
            for v in 1:nnodes(g)
                nb = T.neighbour_ids(g, v, :all)
                isempty(nb) && continue
                counts = Dict{Int,Int}()
                for u in nb
                    counts[p[u]] = get(counts, p[u], 0) + 1
                end
                get(counts, p[v], 0) == maximum(values(counts)) || (ok = false)
            end
            @test ok
        end
    end

    @testset "Infomap and Girvan–Newman against igraph" begin
        # igraph computes flow with teleportation on every network, which `teleport = 0.15` asks for
        for net in NETS
            g = testnet(net)
            fg = T.fgraph(g, false; τ = 0.15)
            theirs = labels_of(g, gr(net, "infomap", "membership"))
            @test T.codelength(fg, T.relabel(theirs)[1]) ≈ gr1(net, "infomap", "codelength") rtol = 1e-9
            p = communities(g; method = :infomap, weights = false, teleport = 0.15)
            @test T.codelength(fg, parent(p)) <= gr1(net, "infomap", "codelength") + 1e-9
            if isweighted(g)
                fgw = T.fgraph(g, true; τ = 0.15)
                theirs = labels_of(g, gr(net, "infomap", "membership,weighted"))
                @test T.codelength(fgw, T.relabel(theirs)[1]) ≈ gr1(net, "infomap", "codelength,weighted") rtol = 1e-9
                @test T.codelength(fgw, parent(communities(g; method = :infomap, teleport = 0.15))) <= gr1(net, "infomap", "codelength,weighted") + 1e-9
            end
            g.directed && continue
            # without teleportation, Rosvall and Bergstrom's flow on an undirected network
            fg0 = T.fgraph(g, false)
            @test T.codelength(fg0, parent(communities(g; method = :infomap, weights = false))) <= T.codelength(fg0, T.relabel(theirs)[1]) + 1e-9
            gn = communities(g; method = :girvannewman, weights = false)
            @test modularity(g, gn; weights = false) ≈ gr1(net, "girvannewman", "modularity") rtol = 1e-9
            same_partition(g, gn, gr(net, "girvannewman", "membership"))
        end
        # the karate club's three modules take 4.311793 bits (Rosvall and Bergstrom's Infomap)
        k = T.karate()
        @test T.codelength(T.fgraph(k, false), parent(communities(k; method = :infomap))) ≈ 4.311792645801829 rtol = 1e-12
        @test length(sizes(communities(k; method = :infomap))) == 3
    end

    @testset "cliques against igraph" begin
        for net in NETS
            g = testnet(net)
            theirs = Set(Set(split(k, "|")) for k in keys(gr(net, "cliques", "min=3")))
            ours = Set(Set(string.(c)) for c in cliques(g))
            @test ours == theirs
            @test length(cliques(g; min = 1)) == gr1(net, "cliques_count", "min=1")
            cs = cliques(g)
            @test issorted(length.(cs); rev = true)
        end
        @test cliques(T.karate(); min = 5) == [[1, 2, 3, 4, 8], [1, 2, 3, 4, 14]]
    end

    @testset "core and periphery" begin
        k = T.karate()
        fit(s) = parse(Float64, notes(s)[1].value)
        @test fit(coreperiphery(k)) >= gnx("karate", "coreperiphery", "cpnet_best")["all"] - 1e-6
        # the Florentine families: the best of all 65,534 divisions
        f = T.florentine()
        A = T.dense_adjacency(f)
        n = nnodes(f)
        cells = [(i, j) for i in 1:n for j in i+1:n]
        a = [A[i, j] for (i, j) in cells]
        function corr(core)
            d = [core[i] || core[j] ? 1.0 : 0.0 for (i, j) in cells]
            all(==(d[1]), d) && return -Inf
            ma, md = sum(a) / length(a), sum(d) / length(d)
            sum((a .- ma) .* (d .- md)) / sqrt(sum(abs2, a .- ma) * sum(abs2, d .- md))
        end
        best = maximum(corr([(s >> (i - 1)) & 1 == 1 for i in 1:n]) for s in 1:(2^n-2))
        cp = coreperiphery(f)
        @test corr(parent(cp)) ≈ best rtol = 1e-12
        @test fit(cp) ≈ round(best; digits = 6) atol = 1e-6
        @test Set(f.keys[parent(cp)]) == Set(["Guadagni", "Medici", "Strozzi"])
        # the continuous model meets its least-squares condition at every node
        x = parent(coreperiphery(k; model = :continuous))
        Ak = T.dense_adjacency(k)
        ss = sum(abs2, x)
        @test all(i -> isapprox(x[i] * (ss - x[i]^2), sum(Ak[i, j] * x[j] for j in 1:34 if j != i); rtol = 1e-8), 1:34)
    end

    @testset "backbones" begin
        for net in ("directed", "undirected")
            g = testnet(net)
            src, dst, w, _ = T.tie_list(g)
            α = T.disparity_pvalues(g, src, dst, w)
            fix = gr(net, "disparity", "pvalue")
            ok = all(eachindex(α)) do i
                a, b = g.keys[src[i]], g.keys[dst[i]]
                e = g.directed ? get(fix, "$a|$b", nothing) : pairval(fix, a, b)
                e !== nothing && isapprox(α[i], e; rtol = 1e-9)
            end
            @test ok
            @test nties(backbone(g)) == gr1(net, "disparity", "kept,alpha=0.05")
            score, sdev = T.noise_corrected_scores(g, src, dst, w)
            fs, fd = gnx(net, "noisecorrected", "score"), gnx(net, "noisecorrected", "sdev")
            ok = all(eachindex(score)) do i
                a, b = g.keys[src[i]], g.keys[dst[i]]
                es = g.directed ? fs["$a|$b"] : pairval(fs, a, b)
                ed = g.directed ? fd["$a|$b"] : pairval(fd, a, b)
                isapprox(score[i], es; rtol = 1e-9) && isapprox(sdev[i], ed; rtol = 1e-9)
            end
            @test ok
            kept = backbone(g; method = :noisecorrected)
            @test nties(kept) == count(i -> score[i] - 1.64 * sdev[i] > 0, eachindex(score))
            th = backbone(g; method = :threshold, level = 5)
            @test nties(th) == count(>(5), w) && all(>(5), Tables.getcolumn(ties(th), 3))
            top = backbone(g; method = :topk, level = 1)
            @test all(v -> T.outdeg(g, v) + (g.directed ? T.indeg(g, v) : 0) == 0 || T.outdeg(top, v) + (g.directed ? T.indeg(top, v) : 0) >= 1, 1:nnodes(g))
        end
        u = testnet("undirected")
        st = backbone(u; method = :spanningtree)
        @test sum(Tables.getcolumn(ties(st), 3)) ≈ gr1("undirected", "spanningtree", "weight") rtol = 1e-12
        @test nties(st) == nnodes(u) - length(sizes(components(u)))
        @test_throws TiesError backbone(T.karate())
        @test_throws TiesError backbone(testnet("directed"); method = :spanningtree)
    end

    @testset "two-mode networks" begin
        s = T.southernwomen()
        @test nnodes(s) == 32 && nties(s) == 89 && T.firstmode(s) == 18 && s.modes == (:woman, :event)
        @test T.density(s) ≈ 89 / (18 * 14)
        @test nodes(s).mode == vcat(fill(:woman, 18), fill(:event, 14))
        agrees(s, degree(s; normalise = true), gnx("southernwomen", "degree", "normalise"))
        agrees(s, closeness(s; normalise = true), gnx("southernwomen", "closeness", "normalise"))
        agrees(s, betweenness(s; normalise = true), gnx("southernwomen", "betweenness", "normalise"))
        for side in (:woman, :event), (weight, opt) in (:count => "count", :newman => "newman", :jaccard => "jaccard")
            pairs_agree(ties(project(s, side; weight)), weight, gnx("southernwomen", "project", "$side,$opt"))
        end
        # cosine and proximity by hand: Evelyn (8 events) and Laura (7) share 6
        cos = ties(project(s, :woman; weight = :cosine))
        i = findfirst(j -> cos.woman_a[j] == "Evelyn Jefferson" && cos.woman_b[j] == "Laura Mandeville", eachindex(cos.cosine))
        @test cos.cosine[i] ≈ 6 / sqrt(8 * 7)
        prox = ties(project(s, :woman; weight = :proximity))
        @test prox.proximity[i] ≈ 6 / 8
        nd = nestedness(s)
        @test nd.nodf ≈ gr("southernwomen", "nestedness")["nodf"] rtol = 1e-9
        @test nd.woman ≈ gr("southernwomen", "nestedness")["rows"] rtol = 1e-9
        @test nd.event ≈ gr("southernwomen", "nestedness")["columns"] rtol = 1e-9
        @test nestedness(trade_network()).nodf ≈ gr("trade", "nestedness")["nodf"] rtol = 1e-9
        # a key in both columns names two nodes
        g = network((a = [1, 1, 2], b = [1, 2, 2]); modes = (:a, :b))
        @test nnodes(g) == 4 && nties(g) == 3 && nodes(g).mode == [:a, :a, :b, :b]
        @test_throws TiesError network((a = [1], b = [2]); modes = (:a, :b), from = :a)
        @test_throws TiesError project(T.karate(), 1)
        @test_throws TiesError project(s, :people)
    end

    @testset "economic complexity against the Growth Lab's ecomplexity" begin
        g = trade_network()
        pairs_agree(ties(g, rca()), :rca, gnx("trade", "rca"); directed = true)
        c = complexity(g)
        eci, pci = gnx("trade", "eci"), gnx("trade", "pci")
        @test all(v -> isapprox(c[v], v <= 25 ? eci[g.keys[v]] : pci[g.keys[v]]; rtol = 1e-8, atol = 1e-10), 1:nnodes(g))
        pairs_agree(ties(proximity(g)), :proximity, gnx("trade", "proximity"))
        rel = relatedness(g)
        dens = gnx("trade", "density")
        @test length(rel.relatedness) == 25 * 40
        @test all(i -> isapprox(rel.relatedness[i], dens["$(rel.country[i])|$(rel.product[i])"]; rtol = 1e-9), eachindex(rel.relatedness))
        for it in (20, 100)
            # economiccomplexity's `iterations = n` is n − 1 rounds from 1
            f = complexity(g; method = :fitness, iterations = it - 1)
            fc, fp = gr("trade", "fitness", "iterations=$it"), gr("trade", "fitness_product", "iterations=$it")
            @test all(v -> isapprox(f[v], v <= 25 ? fc[g.keys[v]] : fp[g.keys[v]]; rtol = 1e-9), 1:nnodes(g))
        end
        @test_throws TiesError complexity(T.karate())
    end

    @testset "similarity and positions against igraph, sna, concorR and blockmodeling" begin
        for net in NETS
            g = in_r_order(net)
            @test [string(k) for k in g.keys] == [string(r.key) for r in EXPECTED_G if r.network == net && r.measure == "partition" && r.options == "mod3"]
            for md in (g.directed ? ("all", "out", "in") : ("all",)), (m, index) in ("jaccard" => :jaccard, "dice" => :dice, "invlogweighted" => :adamicadar)
                # igraph's Adamic–Adar counts a pair tied both ways twice; on the collapsed network, once, as here
                fix = g.directed && md == "all" && index === :adamicadar ? gr(net, "similarity", "invlogweighted,collapsed") : gr(net, "similarity", "$m,$md")
                pairs_agree(similarity(g; index, mode = Symbol(md)), index, fix)
            end
            pairs_agree(similarity(g; index = :correlation, above = -Inf), :correlation, gr(net, "similarity", "correlation"))
            pairs_agree(similarity(g; index = :regular, above = -Inf), :regular, gr(net, "similarity", "regular"))
            for m in ("hamming", "euclidean"), k in 2:4
                same_partition(g, equivalence(g; groups = k, index = Symbol(m)), gr(net, "equivalence", "$m,k=$k"))
            end
            for k in 2:3
                same_partition(g, equivalence(g; kind = :regular, groups = k), gr(net, "equivalence", "regular,k=$k"))
            end
            for s in 1:2
                same_partition(g, concor(g; splits = s), gr(net, "concor", "splits=$s"))
            end
            bi = blockimage(g, labels_of(g, gr(net, "partition", "mod3")))
            fix = gr(net, "blockimage", "mod3")
            @test all(i -> isapprox(bi.density[i], fix["$(bi.from[i])|$(bi.to[i])"]; rtol = 1e-9), eachindex(bi.density))
        end
    end

    @testset "threads give the same groups" begin
        g = testnet("undirected")
        s = T.southernwomen()
        run() = (cliques(g), similarity(g), ties(project(s, :woman; weight = :newman)), nestedness(s))
        old = T.PARALLEL_AT[]
        T.PARALLEL_AT[] = 8
        threaded = run()
        T.USE_THREADS[] = false
        serial = run()
        T.USE_THREADS[] = true
        T.PARALLEL_AT[] = old
        @test isequal(threaded, serial)
    end
end
end
