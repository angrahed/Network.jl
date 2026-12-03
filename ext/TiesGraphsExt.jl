# Graphs.jl's algorithms on a network, and networks from Graphs.jl's graphs.
#
# A `Network` cannot be an `AbstractGraph` without Graphs.jl as a dependency,
# so `Ties.asgraph(g)` gives a view that is one, sharing the network's arrays:
# nothing is copied, and every Graphs.jl algorithm runs on it.
module TiesGraphsExt

using Ties
using Ties: Network, Id, nnodes, outrange, inrange, TiesError
using Graphs: Graphs, AbstractGraph, AbstractEdge, SimpleEdge, SimpleGraph, SimpleDiGraph, add_edge!

"""
A network seen as a Graphs.jl graph, nodes numbered as in the network. `D`
says whether it is directed: Graphs.jl chooses its methods by the type's
answer to `is_directed`, so the direction is part of the type.
"""
struct TiesGraph{D} <: AbstractGraph{Int32}
    g::Network
end

function Ties.asgraph(g::Network)
    nnodes(g) < typemax(Int32) || throw(TiesError("a Graphs.jl view numbers nodes in Int32; this network has too many"))
    TiesGraph{g.directed}(g)
end

Graphs.is_directed(::Type{<:TiesGraph{D}}) where {D} = D
Graphs.is_directed(::TiesGraph{D}) where {D} = D
Graphs.nv(t::TiesGraph) = Int32(nnodes(t.g))
Graphs.ne(t::TiesGraph) = nties(t.g)
Graphs.vertices(t::TiesGraph) = Base.OneTo(Int32(nnodes(t.g)))
Graphs.has_vertex(t::TiesGraph, v::Integer) = 1 <= v <= nnodes(t.g)
Graphs.outneighbors(t::TiesGraph, v::Integer) = reinterpret(Int32, view(t.g.outnbr, outrange(t.g, v)))
Graphs.inneighbors(t::TiesGraph, v::Integer) = reinterpret(Int32, view(t.g.innbr, inrange(t.g, v)))
Graphs.has_edge(t::TiesGraph, u::Integer, v::Integer) = Ties.findtie(t.g, u, v) != 0
Graphs.edgetype(::TiesGraph) = SimpleEdge{Int32}
Base.eltype(::TiesGraph) = Int32
Base.zero(::Type{<:TiesGraph}) = throw(TiesError("a network view has no empty counterpart; convert with SimpleDiGraph(g) first"))

function Graphs.edges(t::TiesGraph)
    g = t.g
    src = Ties.entry_sources(g)
    (SimpleEdge{Int32}(Int32(src[k]), Int32(g.outnbr[k])) for k in Ties.tie_entries(g))
end

Graphs.weights(t::TiesGraph) = Graphs.DefaultDistance(nnodes(t.g))

"""
    SimpleDiGraph(g::Network), SimpleGraph(g::Network)

The network as a Graphs.jl graph, nodes numbered as in the network; weights
are left behind.
"""
function Graphs.SimpleDiGraph(g::Network)
    h = SimpleDiGraph(nnodes(g))
    src = Ties.entry_sources(g)
    for k in eachindex(g.outnbr)
        add_edge!(h, Int(src[k]), Int(g.outnbr[k]))
        g.directed || add_edge!(h, Int(g.outnbr[k]), Int(src[k]))
    end
    h
end

function Graphs.SimpleGraph(g::Network)
    h = SimpleGraph(nnodes(g))
    src = Ties.entry_sources(g)
    for k in eachindex(g.outnbr)
        add_edge!(h, Int(src[k]), Int(g.outnbr[k]))
    end
    h
end

"""
    network(h::AbstractGraph; keys, key = :node)

A network from a Graphs.jl graph: its vertices become nodes 1 to n (or
`keys`), its edges ties, directed if the graph is.
"""
function Ties.network(h::AbstractGraph; keys = nothing, key = :node)
    n = Graphs.nv(h)
    names = keys === nothing ? collect(1:n) : collect(keys)
    length(names) == n || throw(TiesError("`keys` has $(length(names)) names for $n vertices"))
    es = collect(Graphs.edges(h))
    t = (from = names[Graphs.src.(es)], to = names[Graphs.dst.(es)])
    network(t; from = :from, to = :to, directed = Graphs.is_directed(h), nodes = NamedTuple{(Symbol(key),)}((names,)), key = key)
end

end
