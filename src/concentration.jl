# Concentration and inequality: of one node's ties, and of any vector.

const INDICES = (:hhi, :effective, :entropy, :theil, :gini, :top)

"""
    concentration(g; index = :hhi, mode = :out, k = 1)

How concentrated each node's ties are, over their weights: whether a country
sells to few partners or many. The index is one of

- `:hhi`, the Herfindahl–Hirschman index, the sum of squared shares (1 when
  one tie carries everything, 1/k for k equal ties);
- `:effective`, its inverse, the number of equal partners that would give the
  same index;
- `:entropy`, Shannon's entropy of the shares, in nats;
- `:theil`, Theil's T index, the log of the number of ties less the entropy;
- `:gini`, the Gini coefficient of the weights;
- `:top`, the share of the largest `k` ties.

`mode` chooses the ties out (the default), in, or both. A node with no ties,
or whose ties all weigh 0, gets NaN. In an unweighted network every tie
weighs 1, so the index depends on the degree alone.
"""
@measure concentration (:index, :mode, :k)

function defaultname(m::Measure{:concentration})
    index = opt(m, :index, :hhi)
    base = index === :effective ? :effective_partners : index === :top ? :topshare : index
    moded(base, m, :out)
end

function compute(m::Measure{:concentration}, g::Network)
    index = opt(m, :index, :hhi)
    index in INDICES || throw(TiesError("`index` is one of " * join(repr.(INDICES), ", ") * "; got $(repr(index))" * suggest(index, INDICES)))
    k = Int(opt(m, :k, 1))
    mode = modeof(m, g, :out)
    isweighted(g) && any(<(0), g.outw) && throw(TiesError("concentration needs weights of 0 or more; the network has negative weights"))
    n = nnodes(g)
    out = Vector{Float64}(undef, n)
    dirs = mode === :all ? (direction(g, :out), direction(g, :in)) : (direction(g, mode),)
    foreach_range(node_chunks(first(dirs))) do r
        buf = Float64[]
        for v in r
            empty!(buf)
            for d in dirs, j in dirrange(d, v)
                push!(buf, dirweight(d, j))
            end
            out[v] = index_of(buf, index, k)
        end
    end
    notes = Note[]
    empties = count(isnan, out)
    empties > 0 && push!(notes, note("NaN", thousands(empties), "concentration-empty", "nodes with no ties$(isweighted(g) ? ", or ties of weight 0," : "") get NaN"))
    g.directed && !haskey(m.opts, :mode) && push!(notes, note("mode", ":out", "concentration-mode", "over each node's ties out; give `mode = :in` or `:all` for others"))
    isweighted(g) || push!(notes, note("weights", "none", "concentration-unweighted", "every tie weighs 1, so the index depends on the degree alone"))
    scores(out, defaultname(m), notes, g)
end

# The index over one node's weights (which `buf` holds and may be sorted).
function index_of(buf::Vector{Float64}, index::Symbol, k::Int)
    s = sum(buf; init = 0.0)
    (isempty(buf) || s <= 0) && return NaN
    if index === :hhi || index === :effective
        h = 0.0
        for x in buf
            h += (x / s)^2
        end
        return index === :hhi ? h : 1 / h
    elseif index === :entropy || index === :theil
        e = 0.0
        for x in buf
            x > 0 && (p = x / s; e -= p * log(p))
        end
        return index === :entropy ? e : log(length(buf)) - e
    elseif index === :gini
        return gini_sorted(sort!(buf), nothing)
    else
        length(buf) <= k && return 1.0
        partialsort!(buf, 1:k; rev = true)
        return sum(view(buf, 1:k)) / s
    end
end

# ---- over any vector ----

function check_values(x, weights)
    any(ismissing, x) && throw(TiesError("the values have missing entries; drop them first"))
    weights === nothing || length(weights) == length(x) || throw(TiesError("`weights` has $(length(weights)) values for $(length(x))"))
    v = Float64.(x)
    any(<(0), v) && throw(TiesError("the values must be 0 or more"))
    w = weights === nothing ? nothing : Float64.(weights)
    w === nothing || any(<(0), w) && throw(TiesError("`weights` must be 0 or more"))
    v, w
end

"""
    hhi(x)

The Herfindahl–Hirschman index of `x`: the sum of each value's squared share
of the total. 1 when one value holds everything, 1/n when n hold equal shares.
"""
function hhi(x::AbstractVector)
    v, _ = check_values(x, nothing)
    index_of(v, :hhi, 1)
end

"""
    gini(x; weights)

The Gini coefficient of `x`: 0 when every value is equal, approaching 1 when
one holds everything. With `weights`, each value stands for that many units
(a region's income per head, weighted by its people). Computed as one minus
twice the area under the Lorenz curve, so with equal weights it is the
population Gini, Σᵢ (2i − n − 1) x₍ᵢ₎ / (n Σ x).
"""
function gini(x::AbstractVector; weights = nothing)
    v, w = check_values(x, weights)
    isempty(v) && return NaN
    p = sortperm(v)
    gini_sorted(v[p], w === nothing ? nothing : w[p])
end

function gini_sorted(v::Vector{Float64}, w)
    n = length(v)
    W = w === nothing ? Float64(n) : sum(w)
    S = w === nothing ? sum(v) : sum(v .* w)
    (S <= 0 || W <= 0) && return NaN
    area = 0.0
    cum = 0.0
    @inbounds for i in 1:n
        wi = w === nothing ? 1.0 : w[i]
        prev = cum
        cum += wi * v[i] / S
        area += (wi / W) * (prev + cum)
    end
    1 - area
end

"""
    theil(x; weights)

Theil's T index of `x`, the mean of (xᵢ/μ) log(xᵢ/μ): 0 when every value is
equal, log n when one value holds everything. Values of 0 add nothing.
"""
function theil(x::AbstractVector; weights = nothing)
    v, w = check_values(x, weights)
    isempty(v) && return NaN
    W = w === nothing ? Float64(length(v)) : sum(w)
    S = w === nothing ? sum(v) : sum(v .* w)
    S > 0 || return NaN
    μ = S / W
    t = 0.0
    for i in eachindex(v)
        v[i] > 0 || continue
        wi = w === nothing ? 1.0 : w[i]
        t += wi * v[i] / S * log(v[i] / μ)
    end
    t
end

"""
    Ties.entropy(x)

Shannon's entropy, in nats, of the shares of `x` in its total. Not exported,
since StatsBase exports `entropy`.
"""
function entropy(x::AbstractVector)
    v, _ = check_values(x, nothing)
    index_of(v, :entropy, 1)
end

"""
    topshare(x, k = 1)

The share of the total held by the `k` largest values. (Charts.jl exports
`share`.)
"""
function topshare(x::AbstractVector, k::Integer = 1)
    v, _ = check_values(x, nothing)
    index_of(v, :top, Int(k))
end

"""
    lorenz(x; weights)

The Lorenz curve of `x` as a table: the cumulative share of the population
(`population`) against the cumulative share of the total (`total`), from
(0, 0) to (1, 1), sorted from the smallest value.
"""
function lorenz(x::AbstractVector; weights = nothing)
    v, w = check_values(x, weights)
    p = sortperm(v)
    v = v[p]
    w = w === nothing ? ones(length(v)) : w[p]
    W, S = sum(w), sum(v .* w)
    pop = [0.0; cumsum(w) ./ W]
    tot = [0.0; cumsum(v .* w) ./ S]
    (population = pop, total = tot)
end

# ---- across the network ----

"""
    centralisation(g, measure; normalise = true)

Freeman's centralisation: how far the network is dominated by its most
central node, Σᵢ (max c − cᵢ), for any node measure (`degree()`,
`betweenness()`, `closeness()`, …). Normalised by the same sum on a star of
as many nodes, the most centralised network, so that a star scores 1 and a
network where every node is equal 0. On a directed network the star's ties
run the way the measure reads them: out of the centre for `mode = :out`,
into it for `:in`, both ways otherwise. NaN if any node's value is NaN (an
isolate's closeness), as igraph.
"""
function centralisation(g::Network, m::Measure; normalise::Bool = true)
    level(m) === :node || throw(TiesError("centralisation needs a node measure"))
    c = Float64.(parent(compute(m, g)))
    (isempty(c) || any(isnan, c)) && return NaN
    num = sum(maximum(c) .- c)
    normalise || return num
    mode = opt(m, :mode, :all)
    star = star_network(nnodes(g), g.directed, mode === :out || mode === :in ? mode : :all)
    cs = Float64.(parent(compute(m, star)))
    den = sum(maximum(cs) .- cs)
    num / den
end
const centralization = centralisation

function star_network(n::Int, directed::Bool, mode::Symbol)
    leaves = collect(2:n)
    a, b = fill(1, n - 1), leaves
    if directed && mode === :in
        a, b = b, a
    elseif directed && mode === :all
        a, b = vcat(a, b), vcat(b, a)
    end
    network((a = a, b = b); from = :a, to = :b, directed, nodes = (node = collect(1:n),), key = :node)
end

"""
    diversity(g; group, index = :blau, mode = :out)

How varied each node's partners are: the shares of its ties (by weight) going
to each category of `group` (a node attribute's name or a vector), combined
by Blau's index, 1 − Σ shareᶜ² (`index = :blau`), or by their entropy in nats
(`:entropy`). NaN for a node with no ties.
"""
@measure diversity (:group, :index, :mode)
defaultname(m::Measure{:diversity}) = moded(Symbol(:diversity_, opt(m, :index, :blau)), m, :out)

function compute(m::Measure{:diversity}, g::Network)
    haskey(m.opts, :group) || throw(TiesError("`diversity` needs `group`, a node attribute's name or a vector"))
    index = opt(m, :index, :blau)
    index in (:blau, :entropy) || throw(TiesError("`index` is :blau or :entropy; got $(repr(index))"))
    codes = group_codes(g, opt(m, :group, nothing))
    K = maximum(codes; init = 0)
    mode = modeof(m, g, :out)
    dirs = mode === :all ? (direction(g, :out), direction(g, :in)) : (direction(g, mode),)
    n = nnodes(g)
    out = Vector{Float64}(undef, n)
    foreach_range(node_chunks(first(dirs))) do r
        acc = zeros(K)
        for v in r
            fill!(acc, 0.0)
            for d in dirs, k in dirrange(d, v)
                acc[codes[d.nbr[k]]] += dirweight(d, k)
            end
            s = sum(acc)
            if s <= 0
                out[v] = NaN
            elseif index === :blau
                out[v] = 1 - sum(x -> (x / s)^2, acc)
            else
                out[v] = -sum(x -> x > 0 ? (x / s) * log(x / s) : 0.0, acc)
            end
        end
    end
    scores(out, defaultname(m), Note[], g)
end
