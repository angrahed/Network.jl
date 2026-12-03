# Cohesive groups and cores: maximal cliques, and the core–periphery models of
# Borgatti and Everett (2000).

# ---- cliques ----

"""
    cliques(g; min = 3, max = 0)

The network's maximal cliques: groups in which every pair of nodes is tied
and to which no other node is tied by all. Each is a vector of keys in node
order; the list runs from the largest clique to the smallest, and among
cliques of one size in node order. `min` and `max` bound the sizes reported
(`max = 0` for no bound). Direction is ignored, and self-ties.

Found by Bron and Kerbosch's search with Tomita's pivot, started from each
node in the order of a degeneracy ordering (Eppstein, Löffler and Strash
2010), on threads.
"""
function cliques(g::Network; min::Integer = 3, max::Integer = 0)
    min >= 1 || throw(TiesError("`min` is 1 or more; got $min"))
    max >= 0 || throw(TiesError("`max` is 0 (no bound) or more; got $max"))
    ptr, nbr = simple_view(g)
    found = clique_ids(ptr, nbr, Int(min), max == 0 ? typemax(Int) : Int(max))
    [g.keys[c] for c in found]
end

"Maximal cliques as sorted vectors of node ids, largest first, then in node order."
function clique_ids(ptr::Vector{Int}, nbr::Vector{Id}, lo::Int, hi::Int)
    n = length(ptr) - 1
    order = degeneracy_order(ptr, nbr)
    pos = similar(order)
    for (i, v) in enumerate(order)
        pos[v] = i
    end
    ranges = evenranges(n, nchunks(length(nbr) * 4 + n))
    parts = [Vector{Int32}[] for _ in ranges]
    foreach_chunk(length(ranges)) do c
        out = parts[c]
        for i in ranges[c]
            v = order[i]
            P = Int32[]
            X = Int32[]
            for k in ptr[v]:ptr[v+1]-1
                u = Int(nbr[k])
                pos[u] > i ? push!(P, Int32(u)) : push!(X, Int32(u))
            end
            bron_kerbosch!(out, Int32[v], P, X, ptr, nbr, lo, hi)
        end
    end
    found = reduce(vcat, parts; init = Vector{Int32}[])
    for c in found
        sort!(c)
    end
    sort!(found; by = c -> (-length(c), c))
    found
end

"Nodes in the order a degeneracy ordering peels them: each has the fewest ties among those left."
function degeneracy_order(ptr::Vector{Int}, nbr::Vector{Id})
    n = length(ptr) - 1
    deg = [ptr[v+1] - ptr[v] for v in 1:n]
    maxd = maximum(deg; init = 0)
    # nodes in buckets by degree, as Batagelj and Zaversnik's peeling
    bin = zeros(Int, maxd + 2)
    for d in deg
        bin[d+1] += 1
    end
    start = 1
    for d in 0:maxd
        cnt = bin[d+1]
        bin[d+1] = start
        start += cnt
    end
    vert = Vector{Int}(undef, n)
    where = Vector{Int}(undef, n)
    for v in 1:n
        where[v] = bin[deg[v]+1]
        vert[where[v]] = v
        bin[deg[v]+1] += 1
    end
    for d in maxd:-1:1
        bin[d+1] = bin[d]
    end
    bin[1] = 1
    @inbounds for i in 1:n
        v = vert[i]
        for k in ptr[v]:ptr[v+1]-1
            u = Int(nbr[k])
            if deg[u] > deg[v]
                du = deg[u]
                pu = where[u]
                pw = bin[du+1]
                w = vert[pw]
                if u != w
                    where[u], where[w] = pw, pu
                    vert[pu], vert[pw] = w, u
                end
                bin[du+1] += 1
                deg[u] -= 1
            end
        end
    end
    vert
end

# Neighbours of u among the sorted ids in `set`.
function among_neighbours(set::Vector{Int32}, u::Int, ptr::Vector{Int}, nbr::Vector{Id})
    out = Int32[]
    i, j = 1, ptr[u]
    @inbounds while i <= length(set) && j < ptr[u+1]
        a, b = set[i], nbr[j]
        if a == b
            push!(out, a)
            i += 1
            j += 1
        elseif a < b
            i += 1
        else
            j += 1
        end
    end
    out
end

function count_among(set::Vector{Int32}, u::Int, ptr::Vector{Int}, nbr::Vector{Id})
    i, j, c = 1, ptr[u], 0
    @inbounds while i <= length(set) && j < ptr[u+1]
        a, b = set[i], nbr[j]
        if a == b
            c += 1
            i += 1
            j += 1
        elseif a < b
            i += 1
        else
            j += 1
        end
    end
    c
end

function bron_kerbosch!(out::Vector{Vector{Int32}}, R::Vector{Int32}, P::Vector{Int32}, X::Vector{Int32},
                        ptr::Vector{Int}, nbr::Vector{Id}, lo::Int, hi::Int)
    if isempty(P)
        isempty(X) && lo <= length(R) <= hi && push!(out, copy(R))
        return
    end
    length(R) + length(P) < lo && return
    sort!(P)
    sort!(X)
    # Tomita's pivot: the node of P ∪ X with most neighbours in P
    pivot, best = 0, -1
    for set in (P, X), u in set
        c = count_among(P, Int(u), ptr, nbr)
        c > best && ((pivot, best) = (Int(u), c))
    end
    for v in among_complement(P, pivot, ptr, nbr)
        push!(R, v)
        bron_kerbosch!(out, R, among_neighbours(P, Int(v), ptr, nbr), among_neighbours(X, Int(v), ptr, nbr), ptr, nbr, lo, hi)
        pop!(R)
        deleteat!(P, searchsortedfirst(P, v))
        insert!(X, searchsortedfirst(X, v), v)
    end
end

# The members of the sorted set P that are not neighbours of u.
function among_complement(P::Vector{Int32}, u::Int, ptr::Vector{Int}, nbr::Vector{Id})
    out = Int32[]
    j = ptr[u]
    @inbounds for a in P
        while j < ptr[u+1] && nbr[j] < a
            j += 1
        end
        (j < ptr[u+1] && nbr[j] == a) || push!(out, a)
    end
    out
end

# ---- core and periphery ----

"""
    coreperiphery(g; model = :discrete, weights = true)

Borgatti and Everett's (2000) core–periphery models.

- `model = :discrete` divides the nodes into a core, tied to each other and to
  the periphery, and a periphery, tied to the core but not among itself. It
  returns `true` for the core and `false` for the periphery: the division whose
  pattern of ties correlates best with the ideal one, in which a pair is tied
  unless both its nodes are in the periphery. The search starts from the best
  core made of the nodes of highest degree and then moves single nodes while
  the correlation rises, so it finds a good division, not always the best.
- `:continuous` gives each node a coreness c, such that c[i] c[j] comes as close
  as it can to the tie between i and j in least squares, as in Boyd et al.'s
  (2010) MINRES. A directed network is made symmetric, each pair weighing the
  mean of its two ties.

The notes give the correlation of the fit with the network.
"""
@measure coreperiphery (:model, :weights)

defaultname(m::Measure{:coreperiphery}) = opt(m, :model, :discrete) === :continuous ? :corescore : :core

function compute(m::Measure{:coreperiphery}, g::Network)
    model = opt(m, :model, :discrete)
    model in (:discrete, :continuous) || throw(TiesError("`model` is :discrete or :continuous; got $(repr(model))"))
    weighted = opt(m, :weights, true) && isweighted(g)
    weighted && any(x -> x < 0, g.outw) && throw(TiesError("core–periphery models need weights of 0 or more"))
    model === :discrete ? discrete_cp(m, g, weighted) : continuous_cp(m, g, weighted)
end

"The ties among distinct nodes as a weighted graph: each node's neighbours both ways, and A[i,j] out."
function cp_graph(g::Network, weighted::Bool)
    c = cgraph(g, weighted)
    c, g.directed ? 1.0 : 0.5     # an undirected graph's cells are its pairs, each in A twice
end

"""
The correlation between A and the ideal pattern Δ (1 unless both ends are in
the periphery) over the cells of A off its diagonal: N cells, N1 of them 1 in
Δ, with sum SA and sum of squares SAA, of which Wpp in the periphery's cells.
"""
@inline function cp_correlation(N::Float64, N1::Float64, SA::Float64, SAA::Float64, Wpp::Float64)
    (N1 <= 0 || N1 >= N) && return -Inf
    num = (SA - Wpp) - SA * N1 / N
    den = sqrt((SAA - SA^2 / N) * (N1 - N1^2 / N))
    den > 0 ? num / den : -Inf
end

function discrete_cp(m::Measure, g::Network, weighted::Bool)
    c, half = cp_graph(g, weighted)
    n = nv(c)
    cells(k) = g.directed ? k * (k - 1.0) : k * (k - 1.0) / 2
    N = cells(n)
    SA = 0.0
    SAA = 0.0
    @inbounds for v in 1:n, k in c.ptr[v]:c.ptr[v+1]-1
        SA += c.w[k] * half
        SAA += c.w[k]^2 * half
    end
    # tolink[v]: weight of v's ties, both ways, to periphery nodes other than itself
    tolink = zeros(n)
    @inbounds for v in 1:n
        for k in c.ptr[v]:c.ptr[v+1]-1
            tolink[v] += c.w[k]
        end
        if g.directed
            for k in c.iptr[v]:c.iptr[v+1]-1
                tolink[v] += c.iw[k]
            end
        end
    end
    core = falses(n)
    # the best core of the nodes of highest degree
    order = sortperm(tolink; rev = true, alg = Base.Sort.DEFAULT_STABLE)
    link = copy(tolink)
    Wpp = SA
    best, bestk = -Inf, 0
    for (i, v) in enumerate(order)
        Wpp -= link[v]
        flip!(link, c, v, -1.0)
        r = cp_correlation(N, N - cells(n - i), SA, SAA, Wpp)
        r > best && ((best, bestk) = (r, i))
    end
    for i in 1:bestk
        core[order[i]] = true
    end
    # then single moves, in the same order, while any raises the correlation
    link = copy(tolink)
    Wpp = SA
    for v in 1:n
        if core[v]
            Wpp -= link[v]
            flip!(link, c, v, -1.0)
        end
    end
    ncore = bestk
    sweeps = 0
    while true
        sweeps += 1
        moved = false
        for v in order
            if core[v]
                r = cp_correlation(N, N - cells(n - ncore + 1), SA, SAA, Wpp + link[v])
                if r > best + 1e-12 * abs(best)
                    best = r
                    Wpp += link[v]
                    flip!(link, c, v, 1.0)
                    core[v] = false
                    ncore -= 1
                    moved = true
                end
            else
                r = cp_correlation(N, N - cells(n - ncore - 1), SA, SAA, Wpp - link[v])
                if r > best + 1e-12 * abs(best)
                    best = r
                    Wpp -= link[v]
                    flip!(link, c, v, -1.0)
                    core[v] = true
                    ncore += 1
                    moved = true
                end
            end
        end
        (moved && sweeps < 1000) || break
    end
    notes = Note[note("fit", Printf.@sprintf("%.6f", best), "coreperiphery-fit", "correlation with the ideal pattern, in which only pairs within the periphery are untied"),
                 note("core", ncore, "coreperiphery-core", "nodes in the core")]
    weighted || !isweighted(g) || push!(notes, note("weights", "ignored", "coreperiphery-weights", "weights = false"))
    scores(Vector{Bool}(core), defaultname(m), notes, g)
end

# v changes side: its neighbours' weight to the periphery falls (v joins the core, sign −1) or rises.
function flip!(link::Vector{Float64}, c::CGraph, v::Int, sign::Float64)
    @inbounds for k in c.ptr[v]:c.ptr[v+1]-1
        link[c.nbr[k]] += sign * c.w[k]
    end
    if c.directed
        @inbounds for k in c.iptr[v]:c.iptr[v+1]-1
            link[c.inbr[k]] += sign * c.iw[k]
        end
    end
end

function continuous_cp(m::Measure, g::Network, weighted::Bool)
    c, _ = cp_graph(g, weighted)
    n = nv(c)
    scale = c.directed ? 0.5 : 1.0          # a directed network made symmetric: the mean of the two ties
    x = [c.kout[v] + c.kin[v] - 2c.self[v] for v in 1:n]
    nx = sqrt(sum(abs2, x))
    nx > 0 && (x ./= nx)
    # Coordinate descent: each node's coreness in turn set to the value that
    # minimises the squared error with the others fixed, c[i] = (A c)[i] / Σ_{j≠i} c[j]²,
    # so the error never rises.
    ss = sum(abs2, x)
    iters = 0
    converged = false
    while iters < 10_000
        iters += 1
        change = 0.0
        @inbounds for v in 1:n
            s = 0.0
            for k in c.ptr[v]:c.ptr[v+1]-1
                s += c.w[k] * x[c.nbr[k]]
            end
            if c.directed
                for k in c.iptr[v]:c.iptr[v+1]-1
                    s += c.iw[k] * x[c.inbr[k]]
                end
            end
            d = ss - x[v]^2
            new = d > 0 ? s * scale / d : 0.0
            ss += new^2 - x[v]^2
            change = max(change, abs(new - x[v]))
            x[v] = new
        end
        if change <= 1e-12 * maximum(abs, x; init = 1.0)
            converged = true
            break
        end
    end
    # the fit: the correlation between A and c c' off the diagonal
    fit = cp_continuous_fit(c, x, scale)
    notes = Note[note("fit", Printf.@sprintf("%.6f", fit), "coreperiphery-fit", "correlation of each pair's tie with the product of its corenesses"),
                 note("iterations", iters, "coreperiphery-iterations", converged ? "sweeps until no coreness changed by more than 1e-12 of the largest" : "stopped at the cap of 10,000 sweeps before converging")]
    g.directed && push!(notes, note("direction", "ignored", "coreperiphery-direction", "each pair weighs the mean of its two ties"))
    weighted || !isweighted(g) || push!(notes, note("weights", "ignored", "coreperiphery-weights", "weights = false"))
    scores(x, defaultname(m), notes, g)
end

function cp_continuous_fit(c::CGraph, x::Vector{Float64}, scale::Float64)
    n = nv(c)
    N = n * (n - 1) / 2
    N > 0 || return NaN
    # sums over pairs i < j of a = the symmetric tie and b = x[i] x[j]
    sa = saa = sab = 0.0
    @inbounds for v in 1:n
        for k in c.ptr[v]:c.ptr[v+1]-1
            u = c.nbr[k]
            a = c.w[k] * scale
            if c.directed
                # each directed tie adds half its weight to the pair, counted from its source
                sa += a
                sab += a * x[v] * x[u]
            else
                u > v || continue
                sa += a
                sab += a * x[v] * x[u]
            end
        end
    end
    if c.directed
        # the pair's tie is the mean of both directions, so its square needs both
        saa = 0.0
        @inbounds for v in 1:n
            for k in c.ptr[v]:c.ptr[v+1]-1
                u = Int(c.nbr[k])
                r = c.ptr[u]:c.ptr[u+1]-1
                j = searchsortedfirst(view(c.nbr, r), Int32(v))
                back = j <= length(r) && c.nbr[first(r)+j-1] == v ? c.w[first(r)+j-1] : 0.0
                pairw = (c.w[k] + back) / 2
                # count each pair once: from its smaller end, or from its only source
                if back == 0.0 || v < u
                    saa += pairw^2
                end
            end
        end
    else
        @inbounds for v in 1:n, k in c.ptr[v]:c.ptr[v+1]-1
            c.nbr[k] > v && (saa += c.w[k]^2)
        end
    end
    sx = sum(x)
    sxx = sum(abs2, x)
    sb = (sx^2 - sxx) / 2
    sbb = (sxx^2 - sum(xi -> xi^4, x)) / 2
    cov = sab - sa * sb / N
    va = saa - sa^2 / N
    vb = sbb - sb^2 / N
    (va > 0 && vb > 0) ? cov / sqrt(va * vb) : NaN
end
