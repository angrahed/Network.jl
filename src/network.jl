# The network: a value built once and only read.
#
# Ties are held in compressed sparse rows. Node v's ties out are
# `outnbr[outptr[v]:outptr[v+1]-1]`, its neighbours sorted ascending, with
# their weights at the same places in `outw`. A directed network also holds
# the ties in, sorted the same way; `inpos` gives each one's place among the
# ties out, where its weight is, and is kept only for weighted networks. An
# undirected network holds each tie twice, once from each end (a self-tie
# once), and its arrays in and out are the same arrays.

"How a network was built: rows read, kept, combined and dropped, and why."
struct BuildReport
    rows::Int                     # rows of the edge table
    missing_endpoint::Int         # rows dropped: an endpoint missing
    missing_weight::Int           # rows dropped: the weight missing or NaN
    unknown::Int                  # rows dropped: an endpoint not in the node table
    loops_dropped::Int            # rows dropped: self-ties, with `loops = false`
    merged::Int                   # rows combined into a tie already seen
    multi::Union{Nothing,Symbol}
    from::Symbol
    to::Symbol
    weight::Union{Nothing,Symbol}
    strategy::Symbol              # how endpoints became ids
    nodetable::Int                # nodes listed in the node table (0 for none)
    notes::Vector{String}
end

"""
    Network

A network built by [`network`](@ref): nodes with their keys and attributes,
ties with their weights, held for fast reading. It never changes; functions
that alter a network return a new one.
"""
struct Network{W}
    directed::Bool
    outptr::Vector{Int}
    outnbr::Vector{Id}
    outw::W                                   # nothing, or one weight per tie out
    inptr::Vector{Int}
    innbr::Vector{Id}
    inpos::Vector{Id}                         # weighted directed networks: where each tie in sits among the ties out
    loops::Int                                # self-ties
    keys::AbstractVector                      # each node's key
    key::Symbol                               # the name of the key column
    attrs::Vector{Pair{Symbol,AbstractVector}}  # node attributes, in node order
    tierows::Union{Nothing,Vector{Int}}       # the source row of each tie out, when other columns are kept
    tiecols::Vector{Pair{Symbol,AbstractVector}}
    endpoints::NTuple{2,Symbol}               # names for the two ends in `ties(g)`
    weightname::Symbol
    sink::Any                                 # the source's materializer
    report::BuildReport
    lookup::Base.RefValue{Any}                # key → id, made when first asked for
    modes::Union{Nothing,NTuple{2,Symbol}}    # a two-mode network's two modes; its first mode's nodes come first
end

const Weighted = Network{<:AbstractVector}
const Unweighted = Network{Nothing}

nnodes(g::Network) = length(g.outptr) - 1
"""
    nnodes(g), nties(g)

The number of nodes, and of ties. An undirected tie counts once.
"""
nties(g::Network) = g.directed ? length(g.outnbr) : (length(g.outnbr) + g.loops) ÷ 2
isdirected(g::Network) = g.directed
isweighted(g::Network) = g.outw !== nothing
weighttype(::Network{Nothing}) = Int
weighttype(::Network{V}) where {V} = eltype(V)

@inline outrange(g::Network, v::Integer) = @inbounds g.outptr[v]:(g.outptr[v+1]-1)
@inline inrange(g::Network, v::Integer) = @inbounds g.inptr[v]:(g.inptr[v+1]-1)
@inline outdeg(g::Network, v::Integer) = @inbounds g.outptr[v+1] - g.outptr[v]
@inline indeg(g::Network, v::Integer) = @inbounds g.inptr[v+1] - g.inptr[v]

# The weight of the k-th tie out, 1 when the network has none.
@inline tieweight(w::Nothing, k) = 1
@inline tieweight(w::AbstractVector, k) = @inbounds w[k]
# The weight of the k-th tie in.
@inline inweight(g::Network{Nothing}, k) = 1
@inline function inweight(g::Network, k)
    g.directed ? (@inbounds g.outw[g.inpos[k]]) : (@inbounds g.outw[k])
end

"The arrays for walking ties in direction `mode`: (ptr, nbr, weights in that order or `nothing`, pos)."
function adjacency(g::Network, mode::Symbol)
    if !g.directed || mode === :out
        return g.outptr, g.outnbr
    elseif mode === :in
        return g.inptr, g.innbr
    end
    throw(TiesError("`mode` is :out, :in or :all; got :$mode"))
end

function checkmode(mode::Symbol)
    mode in (:out, :in, :all) || throw(TiesError("`mode` is :out, :in or :all; got :$mode"))
    mode
end

# ---- nodes by key ----

function lookup(g::Network)
    d = g.lookup[]
    d === nothing || return d
    d = make_lookup(g.keys)
    g.lookup[] = d
    d
end

function make_lookup(keys::AbstractVector{K}) where {K}
    d = Dict{K,Int}()
    sizehint!(d, length(keys))
    for (i, k) in enumerate(keys)
        d[k] = i
    end
    d
end

"The id of the node with key `k`, with a suggestion when there is none."
function nodeid(g::Network, k)
    d = lookup(g)
    i = get(d, k, 0)
    i == 0 || return i
    options = length(g.keys) <= 10_000 ? g.keys : g.keys[1:10_000]
    throw(TiesError("no node has the key $(repr(k))" * suggest(k, options)))
end

"""
    neighbours(g, node; mode = :out)

The keys of a node's neighbours: those it has ties to (`mode = :out`), ties
from (`:in`) or either (`:all`). An undirected network ignores `mode`.
"""
function neighbours(g::Network, node; mode::Symbol = :out)
    v = nodeid(g, node)
    ids = neighbour_ids(g, v, checkmode(mode))
    g.keys[ids]
end

function neighbour_ids(g::Network, v::Integer, mode::Symbol)
    out = g.outnbr[outrange(g, v)]
    (!g.directed || mode === :out) && return Int.(out)
    inn = g.innbr[inrange(g, v)]
    mode === :in && return Int.(inn)
    Int.(sort!(unique!(vcat(out, inn))))
end

# Where w sits among v's ties out, or 0. Neighbours are sorted, so a binary search.
@inline function findtie(g::Network, v::Integer, w::Integer)
    r = outrange(g, v)
    k = searchsortedfirst(view(g.outnbr, r), Id(w))
    k <= length(r) && @inbounds(g.outnbr[first(r)+k-1]) == w ? first(r) + k - 1 : 0
end

"""
    hastie(g, a, b)

Whether there is a tie from `a` to `b` (between them, if undirected).
"""
hastie(g::Network, a, b) = findtie(g, nodeid(g, a), nodeid(g, b)) != 0

"""
    weight(g, a, b)

The weight of the tie from `a` to `b`: 1 in an unweighted network, 0 where
there is no tie.
"""
function weight(g::Network, a, b)
    k = findtie(g, nodeid(g, a), nodeid(g, b))
    k == 0 ? zero(weighttype(g)) : tieweight(g.outw, k)
end

# Whether v has a self-tie; a self-tie is the one tie whose neighbour is v itself.
hasloop(g::Network, v::Integer) = g.loops > 0 && findtie(g, v, v) != 0

# ---- display ----

function Base.show(io::IO, g::Network)
    kind = g.modes !== nothing ? "two-mode" : g.directed ? "directed" : "undirected"
    print(io, "Network(", thousands(nnodes(g)), " nodes, ", thousands(nties(g)), " ", kind, " ties",
          isweighted(g) ? ", weighted" : "", ")")
end

function Base.show(io::IO, ::MIME"text/plain", g::Network)
    kind = g.modes !== nothing ? "two-mode" : g.directed ? "directed" : "undirected"
    w = isweighted(g) ? ", weighted" * (g.weightname === :weight ? "" : " ($(g.weightname))") : ""
    if g.modes !== nothing
        n1 = firstmode(g)
        println(io, "Network: ", thousands(nnodes(g)), " nodes (", thousands(n1), " ", g.modes[1], ", ", thousands(nnodes(g) - n1), " ", g.modes[2],
                "), ", thousands(nties(g)), " ", kind, " ties", w)
    else
        println(io, "Network: ", thousands(nnodes(g)), " nodes, ", thousands(nties(g)), " ", kind, " ties", w)
    end
    show_report(io, g.report, g)
end

function show_report(io::IO, r::BuildReport, g::Network)
    if r.rows == 0
        print(io, isempty(r.notes) ? "built from no table" : join(r.notes, "\n  "))
        return
    end
    print(io, "built from ", thousands(r.rows), " row", r.rows == 1 ? "" : "s")
    lines = String[]
    r.merged > 0 && push!(lines, "$(thousands(r.merged)) row$(r.merged == 1 ? "" : "s") combined into ties already seen (multi = :$(r.multi))")
    r.missing_endpoint > 0 && push!(lines, "$(thousands(r.missing_endpoint)) row$(r.missing_endpoint == 1 ? "" : "s") dropped, $(r.from) or $(r.to) missing")
    r.missing_weight > 0 && push!(lines, "$(thousands(r.missing_weight)) row$(r.missing_weight == 1 ? "" : "s") dropped, $(r.weight) missing or NaN")
    r.unknown > 0 && push!(lines, "$(thousands(r.unknown)) row$(r.unknown == 1 ? "" : "s") dropped, an endpoint not in the node table")
    r.loops_dropped > 0 && push!(lines, "$(thousands(r.loops_dropped)) self-tie$(r.loops_dropped == 1 ? "" : "s") dropped (loops = false)")
    g.loops > 0 && push!(lines, "$(thousands(g.loops)) self-tie$(g.loops == 1 ? "" : "s") kept")
    if r.nodetable > 0
        iso = count_isolates(g)
        iso > 0 && push!(lines, "$(thousands(iso)) node$(iso == 1 ? "" : "s") with no ties, from the node table")
    end
    append!(lines, r.notes)
    for l in lines
        print(io, "\n  ", l)
    end
end

function count_isolates(g::Network)
    c = 0
    for v in 1:nnodes(g)
        outdeg(g, v) == 0 && (!g.directed || indeg(g, v) == 0) && (c += 1)
    end
    c
end

"""
    Ties.report(g)

How the network was built: rows read, combined and dropped, and why.
"""
report(g::Network) = (show_report(stdout, g.report, g); println(); nothing)

"""
    Ties.asgraph(g)

The network as a Graphs.jl graph, sharing its arrays, so that any Graphs.jl
algorithm runs on it without a copy. Needs `using Graphs`. Nodes keep the
network's order; `g.keys[v]` names node v.
"""
function asgraph end
