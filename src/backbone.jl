# Backbones: the ties of a weighted network that carry its structure.

const BACKBONES = (:disparity, :noisecorrected, :threshold, :topk, :spanningtree)

"""
    backbone(g; method = :disparity, level)

The network with only the ties that carry its structure: the same nodes, some
of the ties, the weights unchanged. A dense weighted network, such as world
trade, is unreadable until most of its ties are dropped; these methods drop
them by a rule.

- `method = :disparity` (Serrano, Boguñá and Vespignani 2009): a tie stays if
  its weight is too large a share of an end's strength to come from spreading
  that strength over the end's ties at random: the chance (1 − p)^(k − 1), for
  share p of a node of k ties, is below `level` (0.05) at either end. In a
  directed network the source is judged on its ties out and the target on its
  ties in.
- `:noisecorrected` (Coscia and Neffke 2017): a tie stays if its weight exceeds
  what the strengths of its two ends predict by more than `level` (1.64)
  standard deviations, on the scale of their transformed lift.
- `:threshold`: ties weighing more than `level`.
- `:topk`: each node's `level` heaviest ties (out and in, for a directed
  network), a tie staying if either end keeps it.
- `:spanningtree`: the maximum spanning forest, the heaviest ties that join
  each component without a cycle (undirected networks).

`connected = true` keeps a maximum spanning forest as well, so that the
backbone cuts no piece of the network off from the rest: the product space of
Hidalgo et al. (2007) is drawn so. In a directed network each tie counts by
its own weight. Self-ties are left out of every backbone. The network's report
gives the method, the level and the ties kept.
"""
function backbone(g::Network; method::Symbol = :disparity, level = nothing, connected::Bool = false)
    method in BACKBONES || throw(TiesError("`method` is one of $(join(repr.(BACKBONES), ", ")); got $(repr(method))" * suggest(method, BACKBONES)))
    if method !== :spanningtree
        isweighted(g) || throw(TiesError("`method = :$method` needs weights; the network has none"))
    end
    if isweighted(g) && any(x -> x < 0, g.outw)
        throw(TiesError("backbones need weights of 0 or more; the network has negative weights"))
    end
    src, dst, w, rows = tie_list(g)
    keep, text = if method === :disparity
        lv = level === nothing ? 0.05 : Float64(level)
        0 < lv <= 1 || throw(TiesError("`level` for the disparity filter is a probability; got $lv"))
        disparity_keep(g, src, dst, w, lv), "disparity filter at level $lv"
    elseif method === :noisecorrected
        δ = level === nothing ? 1.64 : Float64(level)
        noise_corrected_keep(g, src, dst, w, δ), "noise-corrected backbone at $δ standard deviations"
    elseif method === :threshold
        level === nothing && throw(TiesError("`method = :threshold` needs a `level`: the weight a tie must exceed"))
        [s != d && x > level for (s, d, x) in zip(src, dst, w)], "ties weighing more than $level"
    elseif method === :topk
        (level isa Integer && level >= 1) || throw(TiesError("`method = :topk` needs a `level`: the number of ties each node keeps, 1 or more"))
        topk_keep(g, src, dst, w, Int(level)), "each node's $level heaviest ties"
    else
        g.directed && throw(TiesError("a spanning tree is for undirected networks; `symmetrise(g)` first"))
        spanning_keep(nnodes(g), src, dst, w), "maximum spanning forest"
    end
    if connected && method !== :spanningtree
        keep = keep .| spanning_keep(nnodes(g), src, dst, w)
        text *= ", with a maximum spanning forest"
    end
    kept = count(keep)
    text = "backbone of a network of $(thousands(length(src))) ties: $text, $(thousands(kept)) kept"
    w2 = w === nothing ? nothing : w[keep]
    assemble(RowFilter(src[keep], dst[keep], w2, true), nnodes(g), g.directed, nothing, g.keys, g.key, g.attrs,
             rows === nothing ? Pair{Symbol,AbstractVector}[] : g.tiecols, rows === nothing ? nothing : rows[keep],
             g.endpoints, g.weightname, g.sink, derived_report(g, text); modes = g.modes)
end

# Each node's strength and number of ties of positive weight, out and in, self-ties left out.
function strengths_without_loops(n::Int, src, dst, w, directed::Bool)
    sout = zeros(n)
    kout = zeros(Int, n)
    sin = directed ? zeros(n) : sout
    kin = directed ? zeros(Int, n) : kout
    @inbounds for i in eachindex(src)
        s, d, x = Int(src[i]), Int(dst[i]), Float64(w[i])
        (s == d || x <= 0) && continue
        sout[s] += x
        kout[s] += 1
        sin[d] += x
        kin[d] += 1
    end
    sout, kout, sin, kin
end

"Each tie's disparity p-value, the smaller of its two ends'; NaN for a self-tie or a tie of weight 0."
function disparity_pvalues(g::Network, src, dst, w)
    sout, kout, sin, kin = strengths_without_loops(nnodes(g), src, dst, w, g.directed)
    α = fill(NaN, length(src))
    @inbounds for i in eachindex(src)
        s, d, x = Int(src[i]), Int(dst[i]), Float64(w[i])
        (s == d || x <= 0) && continue
        a = (1 - x / sout[s])^(kout[s] - 1)
        b = (1 - x / sin[d])^(kin[d] - 1)
        α[i] = min(a, b)
    end
    α
end

disparity_keep(g::Network, src, dst, w, level::Float64) = BitVector([!isnan(a) && a < level for a in disparity_pvalues(g, src, dst, w)])

"""
Coscia and Neffke's (2017) score of each tie and its standard deviation, on
the adjacency matrix: an undirected tie is in it both ways, so the total is
twice the network's weight.
"""
function noise_corrected_scores(g::Network, src, dst, w)
    n = nnodes(g)
    sout, _, sin, _ = strengths_without_loops(n, src, dst, w, g.directed)
    total = sum(sout)                 # the sum of the matrix without its diagonal
    score = fill(NaN, length(src))
    sdev = fill(NaN, length(src))
    @inbounds for i in eachindex(src)
        s, d, x = Int(src[i]), Int(dst[i]), Float64(w[i])
        (s == d || x <= 0) && continue
        ni, nj, N = sout[s], sin[d], total
        prior_mean = ni * nj / N / N
        κ = N / (ni * nj)
        score[i] = (κ * x - 1) / (κ * x + 1)
        prior_var = ni * nj * (N - ni) * (N - nj) / (N^2 * N^2 * (N - 1))
        α = prior_mean^2 / prior_var * (1 - prior_mean) - prior_mean
        β = prior_mean / prior_var * (1 - prior_mean^2) - (1 - prior_mean)
        post = (α + x) / (α + x + N - x + β)
        var_n = post * (1 - post) * N
        dd = 1 / (ni * nj) - N * (ni + nj) / (ni * nj)^2
        var_c = var_n * (2 * (κ + x * dd) / (κ * x + 1)^2)^2
        sdev[i] = sqrt(var_c)
    end
    score, sdev
end

function noise_corrected_keep(g::Network, src, dst, w, δ::Float64)
    score, sdev = noise_corrected_scores(g, src, dst, w)
    BitVector([!isnan(score[i]) && score[i] - δ * sdev[i] > 0 for i in eachindex(src)])
end

function topk_keep(g::Network, src, dst, w, k::Int)
    n = nnodes(g)
    keep = falses(length(src))
    # each node's ties, out and in (or both ends, undirected), as positions in the tie list
    byout = [Int[] for _ in 1:n]
    byin = g.directed ? [Int[] for _ in 1:n] : byout
    for i in eachindex(src)
        s, d = Int(src[i]), Int(dst[i])
        s == d && continue
        push!(byout[s], i)
        push!(byin[d], i)
    end
    for lists in (g.directed ? (byout, byin) : (byout,)), v in 1:n
        list = lists[v]
        # heaviest first; among equal weights, the tie listed first
        sort!(list; by = i -> -Float64(w[i]), alg = Base.Sort.DEFAULT_STABLE)
        for j in 1:min(k, length(list))
            keep[list[j]] = true
        end
    end
    keep
end

"Kruskal's maximum spanning forest: ties by weight, heaviest first, kept while they join two trees."
function spanning_keep(n::Int, src, dst, w)
    order = w === nothing ? collect(eachindex(src)) : sortperm(-Float64.(w); alg = Base.Sort.DEFAULT_STABLE)
    parent = collect(1:n)
    function root(v)
        while parent[v] != v
            parent[v] = parent[parent[v]]
            v = parent[v]
        end
        v
    end
    keep = falses(length(src))
    for i in order
        a, b = root(Int(src[i])), root(Int(dst[i]))
        a == b && continue
        a < b ? (parent[b] = a) : (parent[a] = b)
        keep[i] = true
    end
    keep
end
