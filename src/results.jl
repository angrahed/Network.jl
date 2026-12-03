# What measures return: values in node order (or tie order), with notes.

"""
    Scores

A measure's values, one per node (or per tie) in the network's order, with the
notes that record what the computation decided. A `Scores` is an
`AbstractVector`, so it can be indexed, summed and broadcast; `notes(s)` gives
the notes.
"""
struct Scores{T} <: AbstractVector{T}
    values::Vector{T}
    name::Symbol
    notes::Vector{Note}
    labels::AbstractVector        # node keys, or tie labels, for display
end

Base.size(s::Scores) = size(s.values)
Base.@propagate_inbounds Base.getindex(s::Scores, i::Int) = s.values[i]
Base.IndexStyle(::Type{<:Scores}) = IndexLinear()
Base.parent(s::Scores) = s.values

"""
    notes(result)

The decisions a computation made that the call did not specify: how many
iterations, which rule for a case the definition leaves open, what was left
out.
"""
notes(s::Scores) = s.notes

function Base.show(io::IO, ::MIME"text/plain", s::Scores)
    n = length(s.values)
    println(io, s.name, ": ", thousands(n), " value", n == 1 ? "" : "s")
    show_pairs(io, s.labels, s.values)
    for nt in s.notes
        print(io, "\n  ", nt)
    end
end

function show_pairs(io::IO, labels, values)
    n = length(values)
    shown = n <= 12 ? (1:n) : vcat(1:8, n-2:n)
    w = maximum(length(string(labels[i])) for i in shown; init = 1)
    for (j, i) in enumerate(shown)
        if n > 12 && j == 9
            print(io, "  ", lpad("⋮", w), "\n")
        end
        print(io, "  ", rpad(string(labels[i]), w), "  ", format_value(values[i]))
        i == last(shown) || print(io, "\n")
    end
end

format_value(x::AbstractFloat) = isnan(x) ? "NaN" : (x == round(x) && abs(x) < 1e15 ? string(Int(x)) * ".0" : sprintf_g(x))
format_value(x) = string(x)
sprintf_g(x) = Printf.@sprintf("%.6g", x)

"""
    Partition

Nodes in groups: one group id per node, groups numbered 1, 2, … in order of
their first node. A `Partition` is an `AbstractVector{Int}`; `sizes(p)` gives
each group's number of nodes, and `notes(p)` the notes.
"""
struct Partition <: AbstractVector{Int}
    groups::Vector{Int}
    sizes::Vector{Int}
    name::Symbol
    notes::Vector{Note}
    labels::AbstractVector
end

Base.size(p::Partition) = size(p.groups)
Base.@propagate_inbounds Base.getindex(p::Partition, i::Int) = p.groups[i]
Base.IndexStyle(::Type{Partition}) = IndexLinear()
Base.parent(p::Partition) = p.groups
notes(p::Partition) = p.notes
"""
    sizes(p::Partition)

The number of nodes in each group.
"""
sizes(p::Partition) = p.sizes
ngroups(p::Partition) = length(p.sizes)

function Base.show(io::IO, ::MIME"text/plain", p::Partition)
    k = length(p.sizes)
    print(io, p.name, ": ", thousands(length(p.groups)), " nodes in ", thousands(k), " group", k == 1 ? "" : "s")
    if k > 0
        top = sort(p.sizes; rev = true)[1:min(5, k)]
        print(io, "; largest ", join(thousands.(top), ", "))
    end
    for nt in p.notes
        print(io, "\n  ", nt)
    end
end

"Groups renumbered 1, 2, … in order of their first node, with their sizes."
function renumber(labels::AbstractVector{<:Integer}, maxlabel::Integer)
    newid = zeros(Int, maxlabel)
    groups = Vector{Int}(undef, length(labels))
    sizes = Int[]
    @inbounds for (v, l) in enumerate(labels)
        g = newid[l]
        if g == 0
            push!(sizes, 0)
            g = newid[l] = length(sizes)
        end
        groups[v] = g
        sizes[g] += 1
    end
    groups, sizes
end

# ---- tables out ----

# Columns to the source's own table type, through its materializer. The
# columns are the package's own vectors, so the result shares no memory with
# the source.
function materialise(g::Network, cols::Vector{Pair{Symbol,AbstractVector}})
    names = first.(cols)
    dup = findfirst(i -> names[i] in names[1:i-1], eachindex(names))
    dup === nothing || throw(TiesError("two columns are named `$(names[dup])`; name a measure with a pair, as in `:inpagerank => pagerank(mode = :in)`"))
    nt = NamedTuple{Tuple(names)}(Tuple(last.(cols)))
    sink = g.sink
    sink === nothing ? nt : sink(nt)
end

"""
    nodes(g, measures...)

The node table: each node's key and attributes, and a column for each measure,
in the source table's own type. A measure is written without the network
(`pagerank()`, `strength(mode = :in)`) and named by a pair when the default
name will not do (`:exports => strength(mode = :out)`). Measures that share a
pass over the network, such as betweenness and closeness, are computed in one.

Without a network, `nodes(measures...)` is a function of a network, so that
`nodes(pagerank()) ∘ network(from = :a, to = :b)` is a function of an edge
table, for a line of a Wrangle.jl pipeline.
"""
function nodes(g::Network, measures...)
    cols = Pair{Symbol,AbstractVector}[g.key => copy(g.keys)]
    for (nm, v) in g.attrs
        push!(cols, nm => copy(v))
    end
    for (nm, r) in run_measures(g, collect(Any, measures), :node)
        push!(cols, nm => copy(parent(r)))
    end
    materialise(g, cols)
end

nodes(measures...) = NodesStep(collect(Any, measures))

"""The node table of a network to come: `nodes(measures...)` without one."""
struct NodesStep <: Function
    measures::Vector{Any}
end
(s::NodesStep)(g::Network) = nodes(g, s.measures...)
(s::NodesStep)(table) = throw(TiesError("`nodes(...)` needs a network; compose it with one: `nodes(...) ∘ network(from = …, to = …)`"))

"""
    ties(g, measures...)

The tie table: each tie's two ends (by key), its weight, the edge table's
other columns where each tie came from one row, and a column for each tie
measure. An undirected tie appears once, with its ends in node order.
"""
function ties(g::Network, measures...)
    entries = tie_entries(g)
    src = entry_sources(g)
    cols = Pair{Symbol,AbstractVector}[]
    a, b = g.endpoints
    push!(cols, a => g.keys[src[entries]])
    push!(cols, b => g.keys[g.outnbr[entries]])
    isweighted(g) && push!(cols, g.weightname => g.outw[entries])
    if g.tierows !== nothing
        rows = g.tierows[entries]
        for (nm, col) in g.tiecols
            push!(cols, nm => col[rows])
        end
    end
    for (nm, r) in run_measures(g, collect(Any, measures), :tie)
        push!(cols, nm => copy(parent(r)))
    end
    materialise(g, cols)
end

"Each tie's entry among the ties out: all of them if directed, those with source ≤ target if not."
function tie_entries(g::Network)
    g.directed && return collect(1:length(g.outnbr))
    out = Int[]
    sizehint!(out, nties(g))
    @inbounds for v in 1:nnodes(g), k in outrange(g, v)
        g.outnbr[k] >= v && push!(out, k)
    end
    out
end

"The source node of each entry among the ties out."
function entry_sources(g::Network)
    src = Vector{Id}(undef, length(g.outnbr))
    @inbounds for v in 1:nnodes(g), k in outrange(g, v)
        src[k] = Id(v)
    end
    src
end

# Labels for tie results: "a → b" or "a – b".
function tie_labels(g::Network)
    entries = tie_entries(g)
    src = entry_sources(g)
    arrow = g.directed ? " → " : " – "
    [string(g.keys[src[k]], arrow, g.keys[g.outnbr[k]]) for k in entries]
end
