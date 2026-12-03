# Measures of the whole network.

"""
    Ties.density(g)

The share of possible ties that are present: ties over n(n − 1) in a directed
network, over n(n − 1)/2 in an undirected one, over n₁n₂ in a two-mode one.
Self-ties count in none. Not exported, since Charts.jl exports `density`.
"""
function density(g::Network)
    n = nnodes(g)
    if g.modes !== nothing
        n1 = firstmode(g)
        return n1 * (n - n1) == 0 ? NaN : nties(g) / (n1 * (n - n1))
    end
    n < 2 && return NaN
    m = nties(g) - g.loops
    g.directed ? m / (n * (n - 1)) : 2m / (n * (n - 1))
end

"""
    reciprocity(g)

The share of ties whose reverse is also a tie, self-ties left out: igraph's
default. 1 for an undirected network.
"""
function reciprocity(g::Network)
    g.directed || return 1.0
    ranges = balanced(g.outptr, nchunks(length(g.outnbr) * 4 + nnodes(g)))
    parts = zeros(Int, 2, length(ranges))
    foreach_chunk(length(ranges)) do c
        both, all_ = 0, 0                      # names of their own: the closure must not share them
        @inbounds for v in ranges[c], k in outrange(g, v)
            w = g.outnbr[k]
            w == v && continue
            all_ += 1
            findtie(g, w, v) != 0 && (both += 1)
        end
        parts[1, c], parts[2, c] = both, all_
    end
    mutual, total = sum(parts[1, :]), sum(parts[2, :])
    total == 0 ? NaN : mutual / total
end

"""
    profile(g)

One row describing the network, in the source table's type: its size,
density, reciprocity, transitivity, mean clustering, weak components and the
largest one's share of the nodes, mean distance and diameter, degree
assortativity and centralisation, and the Gini coefficient of degree. On a
network of more than 10,000 nodes, distances come from 1,000 sources chosen
with a fixed seed, so the mean is an estimate and the diameter a lower bound;
the column `distances` says which.
"""
function profile(g::Network)
    cols = profile_columns(g)
    materialise(g, Pair{Symbol,AbstractVector}[k => [v] for (k, v) in cols])
end

const PROFILE_EXACT = Ref(10_000)

function profile_columns(g::Network)
    n = nnodes(g)
    comps = components(g)
    cl = filter(!isnan, parent(clustering(g)))
    deg = parent(degree(g))
    d = path_direction(g, :out, nothing)
    exact = n <= PROFILE_EXACT[]
    sources = exact ? collect(1:n) : sort!(Random.randperm(Random.Xoshiro(1), n)[1:1000])
    r = msbfs(d, n, sources)
    meand = sum(r.total[sources]) / sum(r.reached[sources])
    diam = n == 0 ? 0 : Int(maximum(r.ecc[sources]))
    Pair{Symbol,Any}[
        :nodes => n,
        :ties => nties(g),
        :directed => g.directed,
        :weighted => isweighted(g),
        :density => density(g),
        :reciprocity => reciprocity(g),
        :transitivity => transitivity(g),
        :clustering => isempty(cl) ? NaN : sum(cl) / length(cl),
        :components => ngroups(comps),
        :giant => isempty(comps.sizes) ? NaN : maximum(comps.sizes) / n,
        :meandistance => meand,
        :diameter => diam,
        :assortativity => nties(g) > 0 ? assortativity(g) : NaN,
        :centralisation => n > 2 ? centralisation(g, degree()) : NaN,
        :gini => n > 0 && sum(deg) > 0 ? gini(deg) : NaN,
        :distances => exact ? "exact" : "estimated from 1,000 sources",
    ]
end
