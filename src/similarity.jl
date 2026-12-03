# Similar nodes and positions: similarity of neighbourhoods, structural and
# regular equivalence, CONCOR and the block image.

const SIMILARITIES = (:jaccard, :dice, :cosine, :adamicadar, :correlation, :regular)

"""
    similarity(g; index = :jaccard, mode = :all, above = 0)

How alike pairs of nodes are, as a table of pairs (each pair once, by key)
with the similarity in a column named by the index. No dense matrix is built
for the indices of shared neighbours, which list only the pairs that share
one:

- `:jaccard`: shared neighbours over neighbours of either.
- `:dice`: twice the shared neighbours over the sum of the two numbers of neighbours.
- `:cosine`: shared neighbours over the geometric mean of the two numbers.
- `:adamicadar`: Σ 1 / log(k) over the shared neighbours, k each one's number of
  neighbours (Adamic and Adar 2003): a shared neighbour with few others counts more.

Two indices compare every pair, so they check the n² pairs against the memory
budget:

- `:correlation`: the correlation of the two nodes' rows and columns of the
  adjacency matrix, each node's own cells left out (`sna`'s `sedist`), the
  measure of structural equivalence that CONCOR starts from.
- `:regular`: regular equivalence by White and Reitz's REGE, three
  iterations as in `blockmodeling`'s `REGE`: two nodes are alike when their
  neighbours are alike.

`mode` picks the neighbours of the first four in a directed network: those
tied to (`:out`), from (`:in`) or either way (`:all`). Self-ties are left out.
Pairs at or below `above` are dropped.
"""
function similarity(g::Network; index::Symbol = :jaccard, mode::Symbol = :all, above::Real = 0)
    index in SIMILARITIES || throw(TiesError("`index` is one of $(join(repr.(SIMILARITIES), ", ")); got $(repr(index))" * suggest(index, SIMILARITIES)))
    checkmode(mode)
    n = nnodes(g)
    if index in (:correlation, :regular)
        check_budget(8.0 * n * n * 2, "similarity of every pair of $(thousands(n)) nodes", "Use an index of shared neighbours.", nothing)
        S = index === :correlation ? profile_correlation(g) : rege(g, 3)
        a, b, v = Int[], Int[], Float64[]
        for i in 1:n, j in i+1:n
            S[i, j] > above || continue
            push!(a, i)
            push!(b, j)
            push!(v, S[i, j])
        end
    else
        a, b, v = shared_neighbour_pairs(g, index, mode, Float64(above))
    end
    cols = Pair{Symbol,AbstractVector}[Symbol(g.key, "_a") => g.keys[a], Symbol(g.key, "_b") => g.keys[b], index => v]
    materialise(g, cols)
end

"Each node's neighbours in `mode`, sorted and without itself, and the arrays to step back from a neighbour."
function neighbour_lists(g::Network, mode::Symbol)
    if !g.directed || mode === :all
        ptr, nbr = simple_view(g)
        return ptr, nbr, ptr, nbr
    end
    fwd = mode === :out ? (g.outptr, g.outnbr) : (g.inptr, g.innbr)
    back = mode === :out ? (g.inptr, g.innbr) : (g.outptr, g.outnbr)
    fwd[1], fwd[2], back[1], back[2]
end

function shared_neighbour_pairs(g::Network, index::Symbol, mode::Symbol, above::Float64)
    n = nnodes(g)
    ptr, nbr, bptr, bnbr = neighbour_lists(g, mode)
    # the number of neighbours, self-ties left out
    deg = zeros(Int, n)
    for v in 1:n, k in ptr[v]:ptr[v+1]-1
        nbr[k] != v && (deg[v] += 1)
    end
    # a shared neighbour's own number, for Adamic and Adar: its neighbours in the other direction
    bdeg = zeros(Int, n)
    for v in 1:n, k in bptr[v]:bptr[v+1]-1
        bnbr[k] != v && (bdeg[v] += 1)
    end
    ranges = evenranges(n, nchunks(length(nbr) * 4 + n))
    parts = Vector{Tuple{Vector{Int},Vector{Int},Vector{Float64}}}(undef, length(ranges))
    foreach_chunk(length(ranges)) do c
        acc = zeros(n)
        seen = falses(n)
        touched = Int[]
        a1, b1, v1 = Int[], Int[], Float64[]
        for i in ranges[c]
            for k in ptr[i]:ptr[i+1]-1
                p = Int(nbr[k])
                p == i && continue
                x = index === :adamicadar ? 1 / log(bdeg[p]) : 1.0
                for q in bptr[p]:bptr[p+1]-1
                    j = Int(bnbr[q])
                    (j > i && j != p) || continue
                    if !seen[j]
                        seen[j] = true
                        push!(touched, j)
                    end
                    acc[j] += x
                end
            end
            sort!(touched)
            for j in touched
                s = acc[j]
                val = index === :jaccard ? s / (deg[i] + deg[j] - s) :
                      index === :dice ? 2s / (deg[i] + deg[j]) :
                      index === :cosine ? s / sqrt(deg[i] * deg[j]) : s
                if val > above
                    push!(a1, i)
                    push!(b1, j)
                    push!(v1, val)
                end
                acc[j] = 0.0
                seen[j] = false
            end
            empty!(touched)
        end
        parts[c] = (a1, b1, v1)
    end
    reduce(vcat, first.(parts); init = Int[]), reduce(vcat, getindex.(parts, 2); init = Int[]), reduce(vcat, last.(parts); init = Float64[])
end

"The adjacency matrix, dense, weights in it where the network has them."
function dense_adjacency(g::Network; weighted::Bool = true)
    n = nnodes(g)
    A = zeros(n, n)
    w = weighted ? g.outw : nothing
    @inbounds for v in 1:n, k in outrange(g, v)
        A[v, g.outnbr[k]] = Float64(tieweight(w, k))
    end
    A
end

"""
The correlation of each pair's profiles, a node's row followed by its column
of the adjacency matrix, over the cells where neither node meets itself, as
`sna`'s `sedist(method = "correlation")`; NaN as 0.
"""
function profile_correlation(g::Network)
    A = dense_adjacency(g)
    profile_correlation(A)
end

function profile_correlation(A::Matrix{Float64})
    n = size(A, 1)
    X = vcat(A, permutedims(A))          # 2n × n, column i is node i's profile
    for i in 1:n
        X[i, i] = 0.0
        X[n+i, i] = 0.0
    end
    G = permutedims(X) * X
    s = vec(sum(X; dims = 1))
    q = vec(sum(abs2, X; dims = 1))
    S = Matrix{Float64}(undef, n, n)
    m = 2n - 4
    for i in 1:n
        S[i, i] = 1.0
        for j in i+1:n
            # cells i, n+i (where i meets itself) and j, n+j drop out of both profiles
            si = s[i] - X[j, i] - X[n+j, i]
            sj = s[j] - X[i, j] - X[n+i, j]
            qi = q[i] - X[j, i]^2 - X[n+j, i]^2
            qj = q[j] - X[i, j]^2 - X[n+i, j]^2
            cov = G[i, j] - si * sj / m
            den = sqrt((qi - si^2 / m) * (qj - sj^2 / m))
            r = den > 0 ? cov / den : 0.0
            S[i, j] = S[j, i] = r
        end
    end
    S
end

"""
White and Reitz's REGE for valued networks, as `blockmodeling`'s `REGE`
computes it: each pair's similarity from the best matches between their
neighbours, weighted by the neighbours' similarity in the round before.
"""
function rege(g::Network, iterations::Int)
    n = nnodes(g)
    A = dense_adjacency(g)
    # each node's neighbours either way, and the row and column sums
    nb = [Int[] for _ in 1:n]
    for v in 1:n, u in 1:n
        (A[v, u] > 0 || A[u, v] > 0) && push!(nb[v], u)
    end
    tot = [sum(view(A, v, :)) + sum(view(A, :, v)) for v in 1:n]
    E = ones(n, n)
    E2 = similar(E)
    for _ in 1:iterations
        for i in 2:n, j in 1:i-1
            num = rege_matches(A, E, nb, i, j)
            den = tot[i] + tot[j]
            E2[i, j] = E2[j, i] = den != 0 ? num / den : 1.0
        end
        for i in 1:n
            E2[i, i] = 1.0
        end
        E2 == E && break
        E, E2 = E2, E
    end
    E
end

# Σ over nodes k of the best match for k among the other node's neighbours m,
# E[k, m] (min(A[i,k], A[j,m]) + min(A[k,i], A[m,j])), from i's side and from
# j's, added k by k in the order `blockmodeling` adds them, so that ties come
# out equal to the last bit.
function rege_matches(A::Matrix{Float64}, E::Matrix{Float64}, nb::Vector{Vector{Int}}, i::Int, j::Int)
    num = 0.0
    a, b = nb[i], nb[j]
    x, y = 1, 1
    @inbounds while x <= length(a) || y <= length(b)
        k = min(x <= length(a) ? a[x] : typemax(Int), y <= length(b) ? b[y] : typemax(Int))
        bi = 0.0
        if x <= length(a) && a[x] == k
            for m in b
                v = E[k, m] * (min(A[i, k], A[j, m]) + min(A[k, i], A[m, j]))
                v > bi && (bi = v)
            end
            x += 1
        end
        bj = 0.0
        if y <= length(b) && b[y] == k
            for m in a
                v = E[k, m] * (min(A[j, k], A[i, m]) + min(A[k, j], A[m, i]))
                v > bj && (bj = v)
            end
            y += 1
        end
        num = num + bi + bj
    end
    num
end

"""
    equivalence(g; kind = :structural, groups = 2, index = :hamming)

Positions: nodes grouped with those tied to the same others, as a
[`Partition`](@ref) into `groups` positions. The distances between nodes are
clustered by complete linkage, as `sna`'s `equiv.clust` and R's `hclust` do,
and the tree cut into `groups`.

- `kind = :structural`: two nodes are equivalent when they have the same ties
  to the same nodes. Their distance compares their rows and columns of the
  adjacency matrix, each node's own cells left out: the sum of the absolute
  differences (`index = :hamming`) or the square root of the sum of squares
  (`:euclidean`).
- `:regular`: equivalent when tied to equivalent nodes (White and Reitz 1983),
  1 − the REGE similarity of [`similarity`](@ref).

The distances fill an n × n matrix, checked against the memory budget, and the
clustering takes time of order n³: for networks of a few thousand nodes.
"""
function equivalence(g::Network; kind::Symbol = :structural, groups::Integer = 2, index::Symbol = :hamming)
    kind in (:structural, :regular) || throw(TiesError("`kind` is :structural or :regular; got $(repr(kind))"))
    index in (:hamming, :euclidean) || throw(TiesError("`index` is :hamming or :euclidean; got $(repr(index))"))
    n = nnodes(g)
    1 <= groups <= max(n, 1) || throw(TiesError("`groups` is between 1 and the $n nodes; got $groups"))
    check_budget(8.0 * n * n * 3, "distances between every pair of $(thousands(n)) nodes", "", nothing)
    D = if kind === :structural
        profile_distance(dense_adjacency(g), index)
    else
        1 .- rege(g, 3)
    end
    merges = complete_linkage(D)
    labels = cut_tree(merges, n, Int(groups))
    grp, sz = renumber(labels, max(n, 1))
    notes = Note[note("distance", kind === :structural ? "$index distance of profiles" : "1 − REGE similarity", "equivalence-distance", ""),
                 note("clustering", "complete linkage, cut at $groups", "equivalence-clustering", "as R's hclust")]
    Partition(grp, sz, :position, notes, g.keys)
end

function profile_distance(A::Matrix{Float64}, index::Symbol)
    n = size(A, 1)
    D = zeros(n, n)
    for i in 1:n, j in i+1:n
        s = 0.0
        for k in 1:n
            (k == i || k == j) && continue
            d1 = A[i, k] - A[j, k]
            d2 = A[k, i] - A[k, j]
            s += index === :hamming ? abs(d1) + abs(d2) : d1^2 + d2^2
        end
        # the cells (i, j) and (j, i): node i's row meets j where j's row meets itself, so both drop out
        D[i, j] = D[j, i] = index === :hamming ? s : sqrt(s)
    end
    D
end

"""
Complete-linkage clustering as R's `hclust` (Murtagh's algorithm with lists
of nearest neighbours), ties broken the same way: the merges as pairs of
clusters, each named by its smallest member.
"""
function complete_linkage(D::Matrix{Float64})
    n = size(D, 1)
    d = copy(D)
    alive = trues(n)
    nn = zeros(Int, n)
    disnn = fill(Inf, n)
    for i in 1:n-1
        dmin = Inf
        jm = 0
        for j in i+1:n
            if dmin > d[i, j]
                dmin = d[i, j]
                jm = j
            end
        end
        nn[i] = jm
        disnn[i] = dmin
    end
    merges = Tuple{Int,Int}[]
    for _ in 1:n-1
        dmin = Inf
        im = jm = 0
        for i in 1:n-1
            if alive[i] && disnn[i] < dmin
                dmin = disnn[i]
                im = i
                jm = nn[i]
            end
        end
        i2, j2 = minmax(im, jm)
        push!(merges, (i2, j2))
        alive[j2] = false
        dmin = Inf
        jj = 0
        for k in 1:n
            (alive[k] && k != i2) || continue
            x = max(d[i2, k], d[j2, k])
            d[i2, k] = d[k, i2] = x
            if i2 < k
                if x < dmin
                    dmin = x
                    jj = k
                end
            elseif x < disnn[k]
                disnn[k] = x
                nn[k] = i2
            end
        end
        disnn[i2] = dmin
        nn[i2] = jj
        for i in 1:n-1
            if alive[i] && (nn[i] == i2 || nn[i] == j2)
                dmin = Inf
                for j in i+1:n
                    if alive[j] && d[i, j] < dmin
                        dmin = d[i, j]
                        jj = j
                    end
                end
                nn[i] = jj
                disnn[i] = dmin
            end
        end
    end
    merges
end

function find_root(parent::Vector{Int}, v::Int)
    while parent[v] != v
        v = parent[v]
    end
    v
end

"Groups after the first n − k merges: each node's cluster, named by the smallest member."
function cut_tree(merges::Vector{Tuple{Int,Int}}, n::Int, k::Int)
    parent = collect(1:n)
    for (a, b) in merges[1:n-k]
        parent[find_root(parent, b)] = find_root(parent, a)
    end
    [find_root(parent, v) for v in 1:n]
end

"""
    concor(g; splits = 1, weights = true)

CONCOR (Breiger, Boorman and Arabie 1975): positions by convergence of
iterated correlations. The correlations of the nodes' profiles (rows and
columns of the adjacency matrix, each node's own cells left out) are
correlated again and again until every one is ±1, which splits the nodes in
two; `splits` repeats the split within each part, for up to 2^splits
positions. Nodes with no ties form a position of their own. As `concorR`'s
`concor`, up to 51 rounds of correlation for each split.
"""
function concor(g::Network; splits::Integer = 1, weights::Bool = true)
    splits >= 1 || throw(TiesError("`splits` is 1 or more; got $splits"))
    n = nnodes(g)
    check_budget(8.0 * n * n * 6, "CONCOR on $(thousands(n)) nodes", "", nothing)
    full = dense_adjacency(g; weighted = weights)
    isolated = [all(iszero, view(full, v, :)) && all(iszero, view(full, :, v)) for v in 1:n]
    # nodes with no ties leave the profiles of the others too, as in concorR
    kept = findall(!, isolated)
    A = full[kept, kept]
    blocks = [collect(1:length(kept))]
    for _ in 1:splits
        next = Vector{Int}[]
        for b in blocks
            if length(b) < 2
                push!(next, b)
                continue
            end
            sgn = concor_split(A, b)
            pos = b[sgn]
            neg = b[.!sgn]
            isempty(neg) || push!(next, neg)
            isempty(pos) || push!(next, pos)
        end
        next == blocks && break
        blocks = next
    end
    labels = zeros(Int, n)
    for (k, b) in enumerate(blocks), v in b
        labels[kept[v]] = k
    end
    for v in findall(isolated)
        labels[v] = length(blocks) + 1
    end
    grp, sz = renumber(labels, max(n, 1))
    notes = Note[note("splits", splits, "concor-splits", "each part split in two by the signs of the converged correlations")]
    any(isolated) && push!(notes, note("isolates", count(isolated), "concor-isolates", "nodes with no ties, a position of their own"))
    Partition(grp, sz, :position, notes, g.keys)
end

# The members of block b on the side of its first member (true) or the other.
function concor_split(A::Matrix{Float64}, b::Vector{Int})
    n = size(A, 1)
    # profiles over all 2n cells, the node's own two cells left out pairwise
    X = vcat(A[:, b], permutedims(A[b, :]))
    m = length(b)
    own = [(b[c], n + b[c]) for c in 1:m]
    C = Matrix{Float64}(undef, m, m)
    for c1 in 1:m
        C[c1, c1] = 1.0
        for c2 in c1+1:m
            drop = (own[c1]..., own[c2]...)
            sx = sy = sxx = syy = sxy = 0.0
            cnt = 0
            for r in 1:2n
                r in drop && continue
                x, y = X[r, c1], X[r, c2]
                sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y
                cnt += 1
            end
            den = sqrt((sxx - sx^2 / cnt) * (syy - sy^2 / cnt))
            C[c1, c2] = C[c2, c1] = den > 0 ? (sxy - sx * sy / cnt) / den : NaN
        end
    end
    converged_signs(C)
end

"Correlations of correlations, as concorR's `concor1`, until every one is ±1 or 51 rounds; the side of the first column each column is on."
function converged_signs(C0::Matrix{Float64})
    C = C0
    iter = 0
    while any(x -> !isnan(x) && abs(x) <= 0.9999999, C) && iter <= 50
        C = column_correlation(C)
        iter += 1
    end
    out = BitVector(undef, size(C, 2))
    for c in 1:size(C, 2)
        out[c] = !(C[c, 1] < 0)
    end
    out
end

"The correlations of the columns of C, over the rows where both are defined."
function column_correlation(C::Matrix{Float64})
    m = size(C, 2)
    R = Matrix{Float64}(undef, m, m)
    for i in 1:m
        R[i, i] = 1.0
        for j in i+1:m
            sx = sy = sxx = syy = sxy = 0.0
            cnt = 0
            for r in 1:size(C, 1)
                x, y = C[r, i], C[r, j]
                (isnan(x) || isnan(y)) && continue
                sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y
                cnt += 1
            end
            den = sqrt((sxx - sx^2 / cnt) * (syy - sy^2 / cnt))
            R[i, j] = R[j, i] = den > 0 ? (sxy - sx * sy / cnt) / den : NaN
        end
    end
    R
end

"""
    blockimage(g, groups)

The density of ties within and between groups: for each ordered pair of
groups, the ties (or their weights) from the first to the second over the
pairs of nodes, a node never paired with itself, as `sna`'s `blockmodel`.
`groups` is a [`Partition`](@ref), a node attribute's name or a vector in node
order. A table of `from`, `to`, `density` and `ties`, groups in order of first
appearance.
"""
function blockimage(g::Network, groups)
    labels = groups isa Partition ? parent(groups) : groups isa Symbol ? attribute(g, groups) : collect(groups)
    codes = group_codes(g, labels)
    K = maximum(codes; init = 0)
    names = Vector{eltype(labels)}(undef, K)
    for (v, c) in enumerate(codes)
        names[c] = labels[v]
    end
    size_of = zeros(Int, K)
    for c in codes
        size_of[c] += 1
    end
    total = zeros(K, K)
    entries = zeros(Int, K, K)
    for v in 1:nnodes(g), k in outrange(g, v)
        u = Int(g.outnbr[k])
        u == v && continue
        total[codes[v], codes[u]] += Float64(tieweight(g.outw, k))
        entries[codes[v], codes[u]] += 1
    end
    from = Vector{eltype(names)}(undef, K * K)
    to = similar(from)
    dens = Vector{Float64}(undef, K * K)
    nt = Vector{Int}(undef, K * K)
    i = 0
    for a in 1:K, b in 1:K
        i += 1
        cells = a == b ? size_of[a] * (size_of[a] - 1) : size_of[a] * size_of[b]
        from[i] = names[a]
        to[i] = names[b]
        dens[i] = cells == 0 ? NaN : total[a, b] / cells
        # an undirected tie within a group is stored from both its ends
        nt[i] = !g.directed && a == b ? entries[a, b] ÷ 2 : entries[a, b]
    end
    materialise(g, Pair{Symbol,AbstractVector}[:from => from, :to => to, :density => dens, :ties => nt])
end
