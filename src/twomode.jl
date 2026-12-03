# Two-mode networks: ties only between nodes of two kinds, such as women and
# the events they attended, or countries and the products they export. A
# two-mode network is undirected; its first mode's nodes come first, and the
# node attribute `mode` names each node's mode.

"The number of a two-mode network's first-mode nodes, which are nodes 1 to that number."
function firstmode(g::Network)
    g.modes === nothing && throw(TiesError("the network has one mode; build a two-mode network with `network(table; modes = (:a, :b))`"))
    modes = attribute(g, :mode)
    i = findfirst(!=(g.modes[1]), modes)
    i === nothing ? nnodes(g) : i - 1
end

"Which mode `mode` names: 1 or 2, from a mode's name or its number."
function mode_index(g::Network, mode)
    g.modes === nothing && throw(TiesError("the network has one mode; build a two-mode network with `network(table; modes = (:a, :b))`"))
    mode isa Integer && mode in (1, 2) && return Int(mode)
    mode isa Symbol && mode === g.modes[1] && return 1
    mode isa Symbol && mode === g.modes[2] && return 2
    throw(TiesError("the modes are $(repr(g.modes[1])) and $(repr(g.modes[2])); got $(repr(mode))" * suggest(mode, g.modes)))
end

"""
The largest betweenness a node of a mode of `n` nodes can have when the other
mode has `m` (Borgatti and Everett 1997), as NetworkX computes it.
"""
function twomode_bmax(n::Int, m::Int)
    m == 0 && return NaN
    s, t = divrem(n - 1, m)
    (m^2 * (s + 1)^2 + m * (s + 1) * (2t - s - 1) - t * (2s - t + 3)) / 2
end

function twomode_betweenness!(v::Vector{Float64}, g::Network)
    n = nnodes(g)
    n1 = firstmode(g)
    top, bottom = twomode_bmax(n1, n - n1), twomode_bmax(n - n1, n1)
    for i in 1:n
        v[i] /= i <= n1 ? top : bottom
    end
    v
end

"Closeness against the shortest distances a node of its mode can have, times the share of other nodes reached."
function twomode_closeness(g::Network, reached, total)
    n = nnodes(g)
    n1 = firstmode(g)
    out = Vector{Float64}(undef, n)
    for i in 1:n
        own, other = i <= n1 ? (n1, n - n1) : (n - n1, n1)
        out[i] = reached[i] == 0 ? NaN : (other + 2 * (own - 1)) / total[i] * reached[i] / (n - 1)
    end
    out
end

const PROJECTIONS = (:count, :newman, :jaccard, :cosine, :proximity, :product)

"""
    project(g, mode; weight = :count)

The one-mode network of a two-mode network's nodes of `mode` (its name, or 1
or 2), two of them tied when they share a partner of the other mode. The tie's
weight is set by `weight`, from the partners they share (s), each node's
number of partners (k) and each partner's (kₚ):

- `:count`: s.
- `:newman`: Σ 1/(kₚ − 1) over the shared partners, Newman's (2001) weight for
  collaborations, in which a partner with many nodes ties each pair weakly.
- `:jaccard`: s / (kᵢ + kⱼ − s).
- `:cosine`: s / √(kᵢ kⱼ).
- `:proximity`: s / max(kᵢ, kⱼ), the smaller of the two conditional
  probabilities, as in the product space of Hidalgo et al. (2007).
- `:product`: Σ wᵢₚ wⱼₚ, the weights multiplied; `:count` for an unweighted network.

Nodes keep their order and attributes (but not `mode`).
"""
function project(g::Network, mode; weight::Symbol = :count)
    weight in PROJECTIONS || throw(TiesError("`weight` is one of $(join(repr.(PROJECTIONS), ", ")); got $(repr(weight))" * suggest(weight, PROJECTIONS)))
    side = mode_index(g, mode)
    n = nnodes(g)
    n1 = firstmode(g)
    nodes_of = side == 1 ? (1:n1) : (n1+1:n)
    offset = first(nodes_of) - 1
    k = length(nodes_of)
    src, dst, w = projected_ties(g, nodes_of, weight)
    keys = g.keys[nodes_of]
    attrs = Pair{Symbol,AbstractVector}[nm => v[nodes_of] for (nm, v) in g.attrs if nm !== :mode]
    text = "projection of a two-mode network on its $(thousands(k)) $(g.modes[side]) nodes, ties weighted by $weight"
    assemble(RowFilter(src, dst, w, false), k, false, nothing, keys, g.key, attrs, Pair{Symbol,AbstractVector}[], nothing,
             (Symbol(g.modes[side], "_a"), Symbol(g.modes[side], "_b")), weight, g.sink, derived_report(g, text))
end

"""
The projected ties among `nodes_of`, each pair once from its smaller node,
numbered from 1: per chunk of nodes, in node order, so the list is the same on
any number of threads.
"""
function projected_ties(g::Network, nodes_of::UnitRange{Int}, weight::Symbol)
    n = nnodes(g)
    offset = first(nodes_of) - 1
    k = length(nodes_of)
    ranges = evenranges(k, nchunks(length(g.outnbr) * 4 + k))
    parts = Vector{Tuple{Vector{Id},Vector{Id},Vector{Float64}}}(undef, length(ranges))
    foreach_chunk(length(ranges)) do c
        acc = zeros(n)
        seen = falses(n)
        touched = Int[]
        s1, d1, w1 = Id[], Id[], Float64[]
        for a in ranges[c]
            i = a + offset
            for kp in outrange(g, i)
                p = Int(g.outnbr[kp])
                kpdeg = outdeg(g, p)
                wip = Float64(tieweight(g.outw, kp))
                for kq in outrange(g, p)
                    j = Int(g.outnbr[kq])
                    j > i || continue
                    x = weight === :newman ? (kpdeg > 1 ? 1 / (kpdeg - 1) : 0.0) :
                        weight === :product ? wip * Float64(tieweight(g.outw, kq)) : 1.0
                    if !seen[j]
                        seen[j] = true
                        push!(touched, j)
                    end
                    acc[j] += x
                end
            end
            sort!(touched)
            ki = outdeg(g, i)
            for j in touched
                s = acc[j]
                kj = outdeg(g, j)
                x = weight === :jaccard ? s / (ki + kj - s) :
                    weight === :cosine ? s / sqrt(ki * kj) :
                    weight === :proximity ? s / max(ki, kj) : s
                push!(s1, Id(a))
                push!(d1, Id(j - offset))
                push!(w1, x)
                acc[j] = 0.0
                seen[j] = false
            end
            empty!(touched)
        end
        parts[c] = (s1, d1, w1)
    end
    reduce(vcat, first.(parts); init = Id[]), reduce(vcat, getindex.(parts, 2); init = Id[]), reduce(vcat, last.(parts); init = Float64[])
end

"""
    nestedness(g)

How nested a two-mode network is: whether the partners of nodes with few
partners are a subset of the partners of nodes with more, as in ecology's
species and sites or trade's countries and products. NODF (Almeida-Neto et
al. 2008), from 0 to 100: over every pair of nodes of one mode with different
numbers of partners, the share of the smaller one's partners that the larger
one has too, averaged over the pairs of both modes. A named tuple of the
whole (`nodf`) and of each mode's pairs alone, named by mode.
"""
function nestedness(g::Network)
    n = nnodes(g)
    n1 = firstmode(g)
    a, pa = nodf_pairs(g, 1:n1)
    b, pb = nodf_pairs(g, n1+1:n)
    whole = pa + pb == 0 ? NaN : (a + b) / (pa + pb)
    NamedTuple{(:nodf, g.modes[1], g.modes[2])}((whole, pa == 0 ? NaN : a / pa, pb == 0 ? NaN : b / pb))
end

# The sum over pairs of one mode's nodes of 100 × shared partners / the smaller number of partners,
# for pairs with different numbers, and the number of pairs.
function nodf_pairs(g::Network, nodes_of::UnitRange{Int})
    src, dst, s = projected_ties(g, nodes_of, :count)
    offset = first(nodes_of) - 1
    total = 0.0
    for i in eachindex(src)
        ka = outdeg(g, Int(src[i]) + offset)
        kb = outdeg(g, Int(dst[i]) + offset)
        ka == kb && continue
        total += 100 * s[i] / min(ka, kb)
    end
    k = length(nodes_of)
    total, k * (k - 1) / 2
end
