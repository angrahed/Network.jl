# New networks from old: parts, other ties, groups as nodes. Each returns a
# new network; the one given never changes.

derived_report(g::Network, text::String) = BuildReport(0, 0, 0, 0, 0, 0, nothing, g.endpoints[1], g.endpoints[2],
                                                      isweighted(g) ? g.weightname : nothing, :derived, 0, String[text])

# The ties of g as id pairs, in entry order, with weights and source rows; for an undirected network each tie once.
function tie_list(g::Network)
    entries = tie_entries(g)
    src = entry_sources(g)[entries]
    dst = g.outnbr[entries]
    w = g.outw === nothing ? nothing : g.outw[entries]
    rows = g.tierows === nothing ? nothing : g.tierows[entries]
    src, dst, w, rows
end

"""
    subnetwork(g, keep; ties)

The network on the nodes `keep` selects, with the ties among them: a `Bool`
vector in node order, a vector of keys, or a function of a node's row (its
key and attributes, as a named tuple). `ties`, a `Bool` vector in the order
of `ties(g)`, keeps some ties only. Nodes keep their order and attributes.
"""
function subnetwork(g::Network, keep = nothing; ties = nothing)
    n = nnodes(g)
    mask = node_mask(g, keep)
    newid = zeros(Id, n)
    k = 0
    for v in 1:n
        mask[v] && (k += 1; newid[v] = k)
    end
    src, dst, w, rows = tie_list(g)
    tmask = ties === nothing ? trues(length(src)) : ties
    length(tmask) == length(src) || throw(TiesError("`ties` has $(length(tmask)) values for $(length(src)) ties"))
    sel = [i for i in eachindex(src) if tmask[i] && mask[src[i]] && mask[dst[i]]]
    s2, d2 = newid[src[sel]], newid[dst[sel]]
    w2 = w === nothing ? nothing : w[sel]
    keys = g.keys[mask]
    attrs = Pair{Symbol,AbstractVector}[nm => v[mask] for (nm, v) in g.attrs]
    text = "a part of a network of $(thousands(n)) nodes: $(thousands(k)) kept"
    assemble(RowFilter(s2, d2, w2, true), k, g.directed, nothing, keys, g.key, attrs, rows === nothing ? Pair{Symbol,AbstractVector}[] : g.tiecols,
             rows === nothing ? nothing : rows[sel], g.endpoints, g.weightname, g.sink, derived_report(g, text); modes = g.modes)
end

function node_mask(g::Network, keep)
    n = nnodes(g)
    keep === nothing && return trues(n)
    if keep isa AbstractVector{Bool}
        length(keep) == n || throw(TiesError("`keep` has $(length(keep)) values for $n nodes"))
        return BitVector(keep)
    elseif keep isa Function
        names = (g.key, first.(g.attrs)...)
        return BitVector([keep(NamedTuple{names}((g.keys[v], (last(a)[v] for a in g.attrs)...))) for v in 1:n])
    elseif keep isa AbstractVector
        mask = falses(n)
        for k in keep
            mask[nodeid(g, k)] = true
        end
        return mask
    end
    throw(TiesError("`keep` is a Bool vector in node order, a vector of keys, or a function of a node's row"))
end

"""
    giant(g; mode = :weak)

The largest component (the first of the largest, if two tie), as a network.
"""
function giant(g::Network; mode::Symbol = :weak)
    p = components(g; mode)
    isempty(p.sizes) && return g
    big = argmax(p.sizes)
    subnetwork(g, parent(p) .== big)
end

"""
    ego(g, node; order = 1, mode = :all)

The ego network of `node`: it, the nodes within `order` steps of it (either
way, by default), and the ties among them.
"""
function ego(g::Network, node; order::Integer = 1, mode::Symbol = :all)
    s = nodeid(g, node)
    lv = bfs_levels(g, s, checkmode(mode); maxlevel = Int(order))
    subnetwork(g, lv .>= 0)
end

"""
    symmetrise(g; rule = :either, combine = :sum)

An undirected network from a directed one. `rule = :either` ties a pair tied
either way; `:both` only a pair tied both ways. A pair tied both ways gets
the weights combined by `combine`: `:sum`, `:max`, `:min` or `:mean`.
"""
function symmetrise(g::Network; rule::Symbol = :either, combine::Symbol = :sum)
    rule in (:either, :both) || throw(TiesError("`rule` is :either or :both; got $(repr(rule))"))
    combine in (:sum, :max, :min, :mean) || throw(TiesError("`combine` is :sum, :max, :min or :mean; got $(repr(combine))"))
    g.directed || return g
    n = nnodes(g)
    src, dst = Id[], Id[]
    W = isweighted(g) ? Float64[] : nothing
    @inbounds for v in 1:n, k in outrange(g, v)
        w = Int(g.outnbr[k])
        back = findtie(g, w, v)
        if back != 0
            v <= w || continue                 # the pair once, from its smaller end
        else
            rule === :both && continue
        end
        push!(src, Id(v)); push!(dst, Id(w))
        if W !== nothing
            a = Float64(g.outw[k])
            b = back == 0 || w == v ? NaN : Float64(g.outw[back])
            push!(W, isnan(b) ? a : combine === :sum ? a + b : combine === :max ? max(a, b) : combine === :min ? min(a, b) : (a + b) / 2)
        end
    end
    assemble(RowFilter(src, dst, W, true), n, false, nothing, g.keys, g.key, g.attrs, Pair{Symbol,AbstractVector}[], nothing,
             g.endpoints, g.weightname, g.sink, derived_report(g, "symmetrised (rule = :$rule" * (isweighted(g) ? ", combine = :$combine)" : ")")))
end
const symmetrize = symmetrise

"""
    reverse(g)

The same network with every tie turned around.
"""
function Base.reverse(g::Network)
    g.directed || return g
    src, dst, w, rows = tie_list(g)
    assemble(RowFilter(dst, src, w, true), nnodes(g), true, nothing, g.keys, g.key, g.attrs,
             rows === nothing ? Pair{Symbol,AbstractVector}[] : g.tiecols, rows, (g.endpoints[2], g.endpoints[1]),
             g.weightname, g.sink, derived_report(g, "reversed"))
end

"""
    reweight(g, f)

The same ties with new weights: `f` is a function of the weight, or the name
of a tie column kept from the edge table.
"""
function reweight(g::Network, f)
    src, dst, w, rows = tie_list(g)
    neww = if f isa Symbol
        i = findfirst(p -> first(p) === f, g.tiecols)
        (i === nothing || rows === nothing) && throw(TiesError("no tie column `$f`" * suggest(f, first.(g.tiecols))))
        collect(last(g.tiecols[i])[rows])
    else
        isweighted(g) || throw(TiesError("`reweight(g, f)` with a function needs weights; name a tie column instead"))
        map(f, w)
    end
    any(ismissing, neww) && throw(TiesError("the new weights have missing values"))
    assemble(RowFilter(src, dst, neww, true), nnodes(g), g.directed, nothing, g.keys, g.key, g.attrs,
             rows === nothing ? Pair{Symbol,AbstractVector}[] : g.tiecols, rows, g.endpoints,
             f isa Symbol ? f : g.weightname, g.sink, derived_report(g, "reweighted"); modes = g.modes)
end

"""
    dichotomise(g; above = 0)

An unweighted network of the ties whose weight is above `above`.
"""
function dichotomise(g::Network; above::Real = 0)
    src, dst, w, rows = tie_list(g)
    keep = w === nothing ? trues(length(src)) : w .> above
    assemble(RowFilter(src[keep], dst[keep], nothing, true), nnodes(g), g.directed, nothing, g.keys, g.key, g.attrs,
             rows === nothing ? Pair{Symbol,AbstractVector}[] : g.tiecols, rows === nothing ? nothing : rows[keep],
             g.endpoints, g.weightname, g.sink, derived_report(g, "ties above $above kept, weights dropped"); modes = g.modes)
end
const dichotomize = dichotomise

"""
    contract(g, groups; loops = true)

One node per group, the ties between groups added up: weights summed, or
counted in an unweighted network. `groups` is a node attribute's name, a
vector in node order or a [`Partition`](@ref). Ties within a group become
self-ties unless `loops = false`. Groups keep the order of their first node.
"""
function contract(g::Network, groups; loops::Bool = true)
    labels = groups isa Symbol ? attribute(g, groups) : groups isa Partition ? parent(groups) : groups
    codes = group_codes(g, collect(labels))
    K = maximum(codes; init = 0)
    keys = similar(collect(labels), K)
    for (v, c) in enumerate(codes)
        keys[c] = labels[v]
    end
    src, dst, w, _ = tie_list(g)
    s2, d2 = Id.(codes[src]), Id.(codes[dst])
    w2 = w === nothing ? ones(Int, length(src)) : w
    keyname = groups isa Symbol ? groups : :group
    assemble(RowFilter(s2, d2, w2, loops), K, g.directed, :sum, keys, keyname, Pair{Symbol,AbstractVector}[],
             Pair{Symbol,AbstractVector}[], nothing, g.endpoints, isweighted(g) ? g.weightname : :ties, g.sink,
             derived_report(g, "$(thousands(nnodes(g))) nodes contracted into $(thousands(K)) groups"))
end
