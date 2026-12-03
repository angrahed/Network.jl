# The workload run while the package precompiles, so that a first network and
# its first measures do not compile. It runs once on a small table and once on
# one above `PARALLEL_AT`, so that the chunked paths compile too (a package
# precompiles on one thread, where chunks run in turn).

@setup_workload begin
    small = (a = ["x", "y", "z", "x", "w"], b = ["y", "z", "x", "z", "x"], w = [1.0, 2.0, 3.0, 4.0, 0.5])
    n = 3000
    large = (a = [mod(i * 7919, n) + 1 for i in 1:40_000], b = [mod(i * 104_729 + 13, n) + 1 for i in 1:40_000],
           w = [Float64(mod(i, 13)) + 1 for i in 1:40_000])
    strs = (a = string.(large.a), b = string.(large.b))
    @compile_workload begin
        g = network(small; from = :a, to = :b, weight = :w)
        nodes(g, degree(), strength(mode = :in), pagerank(), concentration(), components(), coreness())
        nodes(g, betweenness(), closeness(), harmonic(), eccentricity(), eigenvector(), clustering(), constraint())
        ties(g, tiebetweenness())
        profile(g)
        u = network(small; from = :a, to = :b, weight = :w, directed = false, multi = :sum)
        nodes(u, betweenness(cost = inv), clustering(method = :barrat), katz(), hubs())
        layout(u)
        sprint(show, MIME"text/plain"(), g)
        sprint(show, MIME"text/plain"(), pagerank(g))
        G = network(large; from = :a, to = :b, weight = :w, multi = :sum)
        nodes(G, degree(), strength(), pagerank(), components(), concentration())
        network(strs; from = :a, to = :b, multi = :first)
        k = karate()
        nodes(k, communities(), coreperiphery())
        cliques(k)
        similarity(k)
        backbone(u)
        s = southernwomen()
        project(s, :woman)
        nodes(s, degree(normalise = true))
    end
end
