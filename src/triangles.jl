# Triangles: counts, clustering, transitivity and the triad census.
#
# Triangles ignore direction, as igraph's do: a directed network is read as
# undirected, a pair tied both ways counting once. Each triangle is found once,
# from its node of lowest degree, by intersecting sorted lists of neighbours
# that point up the order of degree (Schank and Wagner 2005).

"The network as a simple undirected one: each node's neighbours either way, sorted, without self-ties."
function simple_view(g::Network)
    if !g.directed && g.loops == 0
        return g.outptr, g.outnbr
    end
    ptr, nbr, _ = undirected_view(g, nothing)
    ptr, nbr
end

"Each node's neighbours higher in the order of (degree, id), kept sorted: the oriented lists triangles are found from."
function oriented(ptr::Vector{Int}, nbr::Vector{Id})
    n = length(ptr) - 1
    deg(v) = ptr[v+1] - ptr[v]
    above(u, v) = (deg(v), v) > (deg(u), u)
    optr = Vector{Int}(undef, n + 1)
    optr[1] = 1
    for v in 1:n
        c = 0
        for k in ptr[v]:ptr[v+1]-1
            above(v, Int(nbr[k])) && (c += 1)
        end
        optr[v+1] = optr[v] + c
    end
    onbr = Vector{Id}(undef, optr[end] - 1)
    foreach_range(balanced(ptr, nchunks(length(nbr) + n))) do r
        for v in r
            p = optr[v]
            for k in ptr[v]:ptr[v+1]-1
                w = nbr[k]
                if above(v, Int(w))
                    onbr[p] = w
                    p += 1
                end
            end
        end
    end
    optr, onbr
end

"""
Each node's number of triangles. Each triangle is found once, from its lowest
node, and counted for all three by atomic additions: integers, so the order
in which threads arrive does not matter.
"""
function triangle_counts(ptr::Vector{Int}, nbr::Vector{Id})
    n = length(ptr) - 1
    optr, onbr = oriented(ptr, nbr)
    tri = zeros(Int, n)
    ranges = balanced(optr, nchunks(length(onbr) * 4 + n))
    pool = workspace_pool(() -> zeros(Id, n), length(ranges))
    foreach_chunk(length(ranges)) do c
        with_workspace(pool) do mark
            each_triangle!(mark, optr, onbr, ranges[c]) do u, v, w
                atomic_add!(tri, u, 1)
                atomic_add!(tri, v, 1)
                atomic_add!(tri, w, 1)
            end
        end
    end
    tri
end

"The number of triangles, each chunk counting its own and the counts added: no atomics."
function triangle_total(ptr::Vector{Int}, nbr::Vector{Id})
    n = length(ptr) - 1
    optr, onbr = oriented(ptr, nbr)
    ranges = balanced(optr, nchunks(length(onbr) * 4 + n))
    parts = zeros(Int, length(ranges))
    pool = workspace_pool(() -> zeros(Id, n), length(ranges))
    foreach_chunk(length(ranges)) do c
        parts[c] = with_workspace(mark -> count_from!(mark, optr, onbr, ranges[c]), pool)
    end
    sum(parts)
end

# Each node u marks its neighbours up the order with its own id, then reads
# each such neighbour's list against the marks: a triangle for every hit. The
# mark is u's id, so a workspace needs no clearing between nodes or chunks.
function count_from!(mark::Vector{Id}, optr::Vector{Int}, onbr::Vector{Id}, r::UnitRange{Int})
    t = 0
    @inbounds for u in r
        a = optr[u]:optr[u+1]-1
        length(a) < 2 && continue
        for k in a
            mark[onbr[k]] = Id(u)
        end
        for k in a
            v = onbr[k]
            for j in optr[v]:optr[v+1]-1
                t += mark[onbr[j]] == u
            end
        end
    end
    t
end

# Calls f(u, v, w) for each triangle found from the nodes in r, by the same marks.
@inline function each_triangle!(f, mark::Vector{Id}, optr::Vector{Int}, onbr::Vector{Id}, r::UnitRange{Int})
    @inbounds for u in r
        a = optr[u]:optr[u+1]-1
        length(a) < 2 && continue
        for k in a
            mark[onbr[k]] = Id(u)
        end
        for k in a
            v = Int(onbr[k])
            for j in optr[v]:optr[v+1]-1
                w = onbr[j]
                mark[w] == u && f(u, v, Int(w))
            end
        end
    end
end

"""
    triangles(g)

Each node's number of triangles, direction ignored.
"""
@measure triangles ()

compute(m::Measure{:triangles}, g::Network) = scores(triangle_counts(simple_view(g)...), :triangles, Note[], g)

"""
    clustering(g; method = :local)

Each node's clustering coefficient: the share of pairs of its neighbours that
are tied to each other (Watts and Strogatz 1998), direction ignored. NaN for a
node with fewer than two neighbours. With weights, in an undirected network:

- `method = :barrat`, Barrat et al. (2004): each triangle counts by the mean
  weight of the node's two ties into it;
- `method = :onnela`, Onnela et al. (2005): each triangle counts by the
  geometric mean of its three weights, each divided by the largest weight.
"""
@measure clustering (:method,)
defaultname(m::Measure{:clustering}) = (k = opt(m, :method, :local); k === :local ? :clustering : Symbol(:clustering_, k))

function compute(m::Measure{:clustering}, g::Network)
    method = opt(m, :method, :local)
    method in (:local, :barrat, :onnela) || throw(TiesError("`method` is :local, :barrat or :onnela; got $(repr(method))"))
    n = nnodes(g)
    notes = Note[]
    if method === :local
        ptr, nbr = simple_view(g)
        tri = triangle_counts(ptr, nbr)
        c = [(d = ptr[v+1] - ptr[v]; d < 2 ? NaN : 2 * tri[v] / (d * (d - 1))) for v in 1:n]
        g.directed && push!(notes, note("direction", "ignored", "clustering-undirected", "a pair tied both ways counts as one tie"))
    else
        g.directed && throw(TiesError("weighted clustering needs an undirected network; `symmetrise(g)` makes one"))
        isweighted(g) || throw(TiesError("`method = :$method` needs weights; the network has none"))
        c = weighted_clustering(g, method)
    end
    short = count(isnan, c)
    short > 0 && push!(notes, note("NaN", thousands(short), "clustering-short", "nodes with fewer than two neighbours"))
    scores(c, defaultname(m), notes, g)
end

function weighted_clustering(g::Network, method::Symbol)
    n = nnodes(g)
    ptr, nbr, w = g.outptr, g.outnbr, g.outw
    wmax = maximum(w; init = 0.0)
    out = Vector{Float64}(undef, n)
    foreach_range(balanced(ptr, nchunks(length(nbr) * 4 + n))) do r
        @inbounds for v in r
            a = ptr[v]:ptr[v+1]-1
            k = count(i -> nbr[i] != v, a)
            s = sum((w[i] for i in a if nbr[i] != v); init = 0.0)
            if k < 2
                out[v] = NaN
                continue
            end
            acc = 0.0
            for ij in a
                j = nbr[ij]
                j == v && continue
                b = ptr[j]:ptr[j+1]-1
                i1, i2 = first(a), first(b)
                while i1 <= last(a) && i2 <= last(b)
                    x, y = nbr[i1], nbr[i2]
                    if x == y
                        # h = x: a neighbour of both v and j; count each pair once, with h > j
                        if x > j && x != v
                            if method === :barrat
                                acc += w[ij] + w[i1]
                            else
                                acc += cbrt((w[ij] / wmax) * (w[i1] / wmax) * (w[i2] / wmax))
                            end
                        end
                        i1 += 1
                        i2 += 1
                    elseif x < y
                        i1 += 1
                    else
                        i2 += 1
                    end
                end
            end
            out[v] = method === :barrat ? acc / (s * (k - 1)) : 2acc / (k * (k - 1))
        end
    end
    out
end

"""
    transitivity(g)

The share of connected triples that close into triangles: three times the
triangles over the paths of length two, direction ignored.
"""
function transitivity(g::Network)
    ptr, nbr = simple_view(g)
    triples = sum(((d = ptr[v+1] - ptr[v]); d * (d - 1) ÷ 2) for v in 1:nnodes(g); init = 0)
    triples == 0 ? NaN : 3 * triangle_total(ptr, nbr) / triples
end

# ---- censuses ----

const TRIAD_NAMES = ("003", "012", "102", "021D", "021U", "021C", "111D", "111U",
                     "030T", "030C", "201", "120D", "120U", "120C", "210", "300")
# The type of a triad from its six possible ties as bits (Batagelj and Mrvar 2001).
const TRICODES = (1, 2, 2, 3, 2, 4, 6, 8, 2, 6, 5, 7, 3, 8, 7, 11, 2, 6, 4, 8, 5, 9, 9, 13, 6, 10, 9, 14, 7, 14, 12,
                  15, 2, 5, 6, 7, 6, 9, 10, 14, 4, 9, 9, 12, 8, 13, 14, 15, 3, 7, 8, 11, 7, 12, 14, 15, 8, 14, 13, 15,
                  11, 15, 15, 16)

"""
    triads(g)

The triad census of a directed network: how many of its triples of nodes fall
into each of the 16 types of Holland and Leinhardt (1976), named by their
mutual, asymmetric and null pairs ("003" has none of either, "300" three
mutual pairs). Counted in O(m Δ) by Batagelj and Mrvar's (2001) method, which
never visits triples with no ties. A table with columns `type` and `count`.
"""
function triads(g::Network)
    g.directed || throw(TiesError("the triad census is for directed networks"))
    n = nnodes(g)
    ptr, nbr = simple_view(g)
    tie(a, b) = findtie(g, a, b) != 0
    code(v, u, w) = tie(v, u) * 1 + tie(u, v) * 2 + tie(v, w) * 4 + tie(w, v) * 8 + tie(u, w) * 16 + tie(w, u) * 32
    isnbr(a, b) = (r = ptr[a]:ptr[a+1]-1; k = searchsortedfirst(view(nbr, r), Id(b)); k <= length(r) && nbr[first(r)+k-1] == b)
    ranges = balanced(ptr, nchunks(length(nbr) * 8 + n))
    parts = zeros(Int, 16, length(ranges))           # counts are integers, so the chunks' order does not matter
    foreach_chunk(length(ranges)) do c
        cs = view(parts, :, c)
        S = Int[]
        @inbounds for v in ranges[c]
            for kv in ptr[v]:ptr[v+1]-1
                u = Int(nbr[kv])
                u > v || continue
                # S = neighbours of u or v, other than u and v
                empty!(S)
                a, b = ptr[u]:ptr[u+1]-1, ptr[v]:ptr[v+1]-1
                i, j = first(a), first(b)
                while i <= last(a) || j <= last(b)
                    x = i <= last(a) ? nbr[i] : typemax(Id)
                    y = j <= last(b) ? nbr[j] : typemax(Id)
                    z = min(x, y)
                    x == z && (i += 1)
                    y == z && (j += 1)
                    z == u || z == v || push!(S, Int(z))
                end
                cs[(tie(v, u) && tie(u, v)) ? 3 : 2] += n - length(S) - 2
                for w in S
                    if u < w || (v < w && w < u && !isnbr(v, w))
                        cs[TRICODES[code(v, u, w)+1]] += 1
                    end
                end
            end
        end
    end
    census = vec(sum(parts; dims = 2))
    census[1] = Int(binomial(Int128(n), 3) - sum(census[2:end]))
    materialise(g, Pair{Symbol,AbstractVector}[:type => collect(String, TRIAD_NAMES), :count => census])
end

"""
    dyads(g)

The dyad census: pairs of nodes tied both ways (mutual), one way
(asymmetric) or not at all (null). Self-ties are left out.
"""
function dyads(g::Network)
    n = nnodes(g)
    mutual, asym = 0, 0
    @inbounds for v in 1:n, k in outrange(g, v)
        w = Int(g.outnbr[k])
        w == v && continue
        if !g.directed
            w > v && (mutual += 1)
        elseif findtie(g, w, v) != 0
            w > v && (mutual += 1)
        else
            asym += 1
        end
    end
    (mutual = mutual, asymmetric = asym, null = n * (n - 1) ÷ 2 - mutual - asym)
end

# ---- ties in triangles ----

"""
    embeddedness(g)

For each tie, the number of neighbours its two ends share, direction
ignored: how many triangles hold it. For [`ties`](@ref).
"""
@measure embeddedness ()
level(::Measure{:embeddedness}) = :tie

"""
    overlap(g)

For each tie, the share of its two ends' other neighbours that they share:
shared / (kᵤ − 1 + kᵥ − 1 − shared), the topological overlap of Onnela et al.
(2007). NaN where neither end has another neighbour. For [`ties`](@ref).
"""
@measure overlap ()
level(::Measure{:overlap}) = :tie

function compute(m::Union{Measure{:embeddedness},Measure{:overlap}}, g::Network)
    ptr, nbr = simple_view(g)
    entries = tie_entries(g)
    src = entry_sources(g)
    out = Vector{Float64}(undef, length(entries))
    foreach_range(evenranges(length(entries), nchunks(length(entries)))) do r
        @inbounds for t in r
            k = entries[t]
            u, v = Int(src[k]), Int(g.outnbr[k])
            if u == v
                out[t] = NaN
                continue
            end
            a, b = ptr[u]:ptr[u+1]-1, ptr[v]:ptr[v+1]-1
            i, j, c = first(a), first(b), 0
            while i <= last(a) && j <= last(b)
                x, y = nbr[i], nbr[j]
                x == y ? (c += 1; i += 1; j += 1) : x < y ? (i += 1) : (j += 1)
            end
            if kind(m) === :embeddedness
                out[t] = c
            else
                den = (length(a) - 1) + (length(b) - 1) - c
                out[t] = den == 0 ? NaN : c / den
            end
        end
    end
    vals = kind(m) === :embeddedness ? Int.(out) : out
    Scores(vals, kind(m), Note[], tie_labels(g))
end
