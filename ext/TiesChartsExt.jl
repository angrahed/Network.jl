# The chart layer: networks drawn with Charts.jl's grammar.
#
#   chart(data(g, :ties) * mapping(size = :value) * link() +
#         data(g, :nodes) * mapping(size = pagerank(), color = :region) * point(),
#         layout(:stress); title = "…")
#
# `data(g, :nodes)` and `data(g, :ties)` hold the network until the chart is
# compiled; `layout(...)` is a chart part that says how to place the nodes. At
# compile time Charts asks each layer's data to prepare it (`prepare_layer`),
# and the network answers with a table: the nodes' or ties' columns, their
# positions, and a column for each measure the mapping names, computed on the
# network. The defaults that the plan calls rules are applied there too, and
# each leaves a note, so `explain(c)` lists them.
module TiesChartsExt

using Ties
using Ties: Network, Measure, nnodes, nties, TiesError, Note
using Charts
using Charts: ChartPart, Layers, Layer, Mapping, Context, LinkMark, PointMark, TextMark, TileMark
using PrecompileTools: @setup_workload, @compile_workload

const Tables = Ties.Tables

# ---- the data and the layout part ----

"""
A network waiting to become a table: its nodes or its ties, and the layout
once one is given. `dot` is set by the quick form, which draws every node as a
dot beneath its sized point: the share of the largest value below which a
point would be smaller than its dot, and is left out.
"""
struct NetworkData
    g::Network
    which::Symbol
    spec::Any
    dot::Float64
end
NetworkData(g, which, spec) = NetworkData(g, which, spec, 0.0)

"""
    layout(method = :auto; labels = 10, aggregate = 1000, backbone = true, options...)

A chart part that places a network's nodes: `chart(data(g, :ties) * link() +
data(g, :nodes) * point(), layout(:stress))`. `method` and `options` are those
of `layout(g; method, ...)`. It also gives the panel equal units on both axes
and hides the axes. The rules it applies, each noted for `explain`:

- `layout-auto`: `:auto` picks the layout by the network's shape.
- `network-aggregate`: a network of more than `aggregate` nodes is drawn as one
  node per community, sized by its members.
- `ties-backbone`: a weighted network with more than 12 ties per node keeps the
  ties of its disparity backbone with a maximum spanning forest, and is laid
  out by them (`backbone = false` keeps all).
- `groups-other`: groups beyond the palette's six colours: the five largest
  keep theirs and the rest share one, "other".
- `ties-opacity`: ties grow fainter as there are more of them.
- `direction-taper`: a directed network's ties narrow towards their targets
  (Holten and van Wijk 2009); `link(arrow = true)` or `taper = false` overrides it.
- `labels-top`: a text layer of nodes labels the `labels` largest, by the
  measure sizing the points, or by degree.
"""
struct NetworkLayout <: ChartPart
    method::Symbol
    options::NamedTuple
    labels::Int
    aggregate::Int
    backbone::Bool
    cache::Dict{UInt,Any}                 # the network drawn and its positions, computed once for all of a chart's builds
end

Ties.layout(method::Symbol = :auto; labels::Integer = 10, aggregate::Integer = 1000, backbone::Bool = true, kw...) =
    NetworkLayout(method, values(kw), Int(labels), Int(aggregate), backbone, Dict{UInt,Any}())

"""
    data(g::Network, which = :nodes)

A network's nodes (`:nodes`), ties (`:ties`) or adjacency matrix (`:matrix`) as a
layer's data. Map measures directly, as in `mapping(size = pagerank())`; the
positions `x`, `y` (and `xend`, `yend` for ties) come from the chart's
`layout(...)`.
"""
function Charts.data(g::Network, which::Symbol = :nodes)
    which in (:nodes, :ties) || throw(TiesError("a network's data is `:nodes` or `:ties`; got $(repr(which)) (the matrix is `chart(g; kind = :matrix)`)"))
    Layers([Layer(data = NetworkData(g, which, nothing))])
end

const NETWORK_THEME = theme("grid.color" => :none, "zero.show" => false, "axis.ticks" => false, "axis.titles" => false,
                            "axis.line.color" => :none)

function Charts.apply(c::Charts.Chart, p::NetworkLayout)
    tagged = [l.data isa NetworkData ? Layer(NetworkData(l.data.g, l.data.which, p, l.data.dot), l.mapping, l.mark, l.attributes, l.rules) : l
              for l in c.layers.layers]
    any(l -> l.data isa NetworkData, tagged) || throw(TiesError("`layout(...)` places a network's nodes, but the chart has no layer of `data(g, :nodes)` or `data(g, :ties)`"))
    c2 = Charts.with(c; layers = Layers(tagged))
    blank = v -> ""
    foldl(Charts.apply, (coord(aspect = 1), NETWORK_THEME, scale(:x; format = blank, label = ""), scale(:y; format = blank, label = "")); init = c2)
end

# ---- the network drawn: aggregated, placed ----

"""
The network as drawn (whole, or one node per community), the ties drawn
(all, or a backbone) and the positions of the nodes, laid out by the ties
drawn, with the notes they leave.
"""
function placed(d::NetworkData)
    spec = d.spec
    get!(spec.cache, objectid(d.g)) do
        g = d.g
        notes = Note[]
        drawn = g
        members = nothing
        if nnodes(g) > spec.aggregate
            p = communities(g; seed = get(spec.options, :seed, 1))       # the layout's seed, as everything random in the chart
            drawn = Ties.contract(g, p; loops = false)
            members = Ties.sizes(p)
            push!(notes, Ties.note("nodes", "$(Ties.thousands(nnodes(drawn))) communities for $(Ties.thousands(nnodes(g))) nodes", "network-aggregate",
                                   "more nodes than a reader can tell apart: one node per community (Leiden), sized by its members"))
        end
        tiesnet = drawn
        if spec.backbone && Ties.isweighted(drawn) && nnodes(drawn) > 0 && 2nties(drawn) / nnodes(drawn) > 12
            tiesnet = Ties.backbone(drawn; connected = true)
            push!(notes, Ties.note("ties", "$(Ties.thousands(nties(tiesnet))) of $(Ties.thousands(nties(drawn)))", "ties-backbone",
                                   "more than 12 ties per node: the disparity filter's backbone at 0.05 (Serrano et al. 2009) with a maximum spanning forest, which the layout follows"))
        end
        X, lnotes = Ties.layout_positions(tiesnet, spec.method; spec.options...)
        append!(notes, lnotes)
        (drawn = drawn, ties = tiesnet, X = X, members = members, notes = notes)
    end
end

function note_all!(ctx::Context, notes)
    for n in notes
        Charts.note!(ctx, n.property, n.value, n.rule, n.because)
    end
end

# ---- the tables ----

# The measures a mapping names, computed, and the mapping with their columns in
# their place. A partition's groups are categories, so they become text.
function measured(m::Mapping, compute, ctx::Context)
    cols = Pair{Symbol,AbstractVector}[]
    named = Pair{Symbol,Any}[]
    for (k, v) in m.named
        if v isa Measure
            nm = Ties.defaultname(v)
            r = compute(v)
            push!(cols, nm => (r isa Ties.Partition ? group_labels(r, ctx) : collect(parent(r))))
            push!(named, k => nm)
        else
            push!(named, k => v)
        end
    end
    Mapping(copy(m.positional), named), cols
end

has_aes(m::Mapping, a::Symbol) = any(p -> first(p) === a, m.named)

const PALETTE_SIZE = 6        # Charts' default palette, charts6

"""
groups-other: a partition's groups as text. When there are more than six, the
five largest keep their own, numbered in node order, and the rest are "other".
"""
function group_labels(p::Ties.Partition, ctx::Context)
    sz = Ties.sizes(p)
    K = length(sz)
    K <= PALETTE_SIZE && return string.(parent(p))
    keep = PALETTE_SIZE - 1
    largest = Set(sortperm(sz; rev = true, alg = MergeSort)[1:keep])
    number = Dict{Int,Int}()
    for gi in parent(p)
        gi in largest && !haskey(number, gi) && (number[gi] = length(number) + 1)
    end
    Charts.note!(ctx, "groups", "$keep of $K, the rest \"other\"", "groups-other",
                 "more groups than the palette's $PALETTE_SIZE colours: the $keep largest keep theirs")
    [haskey(number, gi) ? string(number[gi]) : "other" for gi in parent(p)]
end
attr(l::Layer, k::Symbol) = (i = findfirst(p -> first(p) === k, l.attributes); i === nothing ? nothing : last(l.attributes[i]))
with_attr(attrs, k, v) = vcat(attrs, Pair{Symbol,Any}[k => v])

function Charts.prepare_layer(d::NetworkData, l::Layer, ctx::Context)
    d.spec === nothing && throw(TiesError("a network layer needs a layout: add the chart part `layout()`, or `layout(:stress)` and the like"))
    P = placed(d)
    # each layer notes the network's rules once per build
    seen = get!(ctx.cache, :ties_noted, Set{UInt}())
    if !(objectid(d.g) in seen)
        push!(seen, objectid(d.g))
        note_all!(ctx, P.notes)
    end
    d.which === :nodes ? node_layer(d, P, l, ctx) : tie_layer(d, P, l, ctx)
end

function node_layer(d::NetworkData, P, l::Layer, ctx::Context)
    g = P.drawn
    n = nnodes(g)
    m0, mcols = measured(l.mapping, m -> m(g), ctx)
    cols = Pair{Symbol,AbstractVector}[g.key => collect(g.keys)]
    for (nm, v) in g.attrs
        push!(cols, nm => collect(v))
    end
    push!(cols, :x => P.X[:, 1], :y => P.X[:, 2])
    P.members === nothing || push!(cols, :members => P.members)
    text = l.mark isa TextMark
    # nodes of the "other" group last, so that the legend lists it after the groups it stands beside
    order = sortperm([any(c -> last(c)[v] == "other", mcols) for v in 1:n]; alg = MergeSort)
    rows = text ? labelled_rows(ctx, d, g) : order
    named = copy(m0.named)
    attrs = copy(l.attributes)
    if text
        has_aes(m0, :label) || push!(named, :label => g.key)
        attr(l, :repel) === nothing && push!(attrs, :repel => true)
        attr(l, :halo) === nothing && push!(attrs, :halo => true)
    end
    positional = isempty(m0.positional) && !has_aes(m0, :x) ? Any[:x, :y] : m0.positional
    all_ = vcat(cols, mcols)
    table = NamedTuple{Tuple(first.(all_))}(Tuple(collect(v)[rows] for v in last.(all_)))
    Layer(table, Mapping(positional, named), l.mark, attrs, dotted_rules(d, l, named, table))
end

# The quick form's sized points, left out where they would be smaller than the dot beneath them.
function dotted_rules(d::NetworkData, l::Layer, named, table)
    d.dot > 0 && l.mark isa PointMark || return l.rules
    i = findfirst(p -> first(p) === :size, named)
    i === nothing && return l.rules
    col = last(named[i])
    vals = Float64.(Tables.getcolumn(Tables.columns(table), Symbol(col)))
    thr = maximum(vals; init = 0.0) * d.dot
    vcat(l.rules, Charts.StyleRule(Symbol(col) => (x -> x < thr), Pair{Symbol,Any}[:opacity => 0.0]))
end

"labels-top: the rows of the nodes to label, the largest by the measure that sizes the points, or by degree."
function labelled_rows(ctx::Context, d::NetworkData, g::Network)
    n = nnodes(g)
    k = d.spec.labels
    k < n || return collect(1:n)
    size_by = point_size(ctx, d)
    vals = size_by === nothing ? Float64.(parent(degree(g))) :
           size_by isa Measure ? Float64.(parent(size_by(g))) : Float64.(collect(Ties.attribute(g, size_by)))
    Charts.note!(ctx, "labels", "$k of $(Ties.thousands(n)) nodes", "labels-top",
                 "the nodes with the largest $(size_by === nothing ? "degree" : size_by isa Measure ? Ties.defaultname(size_by) : size_by) are labelled")
    sort(sortperm(vals; rev = true, alg = MergeSort)[1:k])
end

# The measure or column sizing a point layer of the same network, if any.
function point_size(ctx::Context, d::NetworkData)
    for l in ctx.chart.layers.layers
        l.data isa NetworkData && l.data.g === d.g && l.data.which === :nodes && l.mark isa PointMark || continue
        i = findfirst(p -> first(p) === :size, l.mapping.named)
        i === nothing || return last(l.mapping.named[i])
    end
    nothing
end

function tie_layer(d::NetworkData, P, l::Layer, ctx::Context)
    g = P.ties
    X = P.X
    attrs = copy(l.attributes)
    mapping, mcols = measured(l.mapping, m -> m(g), ctx)
    t = ties(g)
    names = collect(Tables.columnnames(t))
    cols = Pair{Symbol,AbstractVector}[nm => collect(Tables.getcolumn(t, nm)) for nm in names]
    src = Ties.entry_sources(g)[Ties.tie_entries(g)]
    dst = g.outnbr[Ties.tie_entries(g)]
    a, b = Int.(src), Int.(dst)
    # an arc diagram draws every tie above its line: undirected ties from left to right
    if d.spec.method === :arc && !g.directed
        for i in eachindex(a)
            X[a[i], 1] > X[b[i], 1] && ((a[i], b[i]) = (b[i], a[i]))
        end
    end
    push!(cols, :x => X[a, 1], :y => X[a, 2], :xend => X[b, 1], :yend => X[b, 2])
    if isempty(a) && nnodes(g) > 0
        # Charts draws no layer without rows: one tie of no length, unseen, at the first node
        cols = Pair{Symbol,AbstractVector}[nm => similar(v, 1) for (nm, v) in cols if nm ∉ (:x, :y, :xend, :yend)]
        for (nm, v) in cols
            v isa AbstractVector{<:AbstractString} ? (v[1] = "") : v isa AbstractVector{<:Real} ? (v[1] = 0) : nothing
        end
        push!(cols, :x => [X[1, 1]], :y => [X[1, 2]], :xend => [X[1, 1]], :yend => [X[1, 2]])
        attrs = with_attr(attrs, :opacity, 0.0)
        Charts.note!(ctx, "ties", "none", "ties-none", "the network drawn has no ties")
        mapping = Mapping(Any[:x, :y], Pair{Symbol,Any}[:xend => :xend, :yend => :yend])
        table = NamedTuple{Tuple(first.(cols))}(Tuple(last.(cols)))
        return Layer(table, mapping, l.mark, attrs, l.rules)
    end
    if l.mark isa LinkMark
        if g.directed && attr(l, :taper) === nothing && attr(l, :arrow) === nothing
            attrs = with_attr(attrs, :taper, true)
            attr(l, :width) === nothing && !has_aes(mapping, :size) && (attrs = with_attr(attrs, :width, 1.25pt))
            Charts.note!(ctx, "ties", "tapered", "direction-taper", "a directed tie narrows towards its target, which readers follow better than arrowheads (Holten and van Wijk 2009)")
        end
        if attr(l, :opacity) === nothing && !has_aes(mapping, :opacity)
            op = clamp(25 / sqrt(max(nties(g), 1)), 0.15, 1.0)
            if op < 1
                attrs = with_attr(attrs, :opacity, round(op; digits = 2))
                Charts.note!(ctx, "ties.opacity", round(op; digits = 2), "ties-opacity", "$(Ties.thousands(nties(g))) ties: fainter, so that where they overlap reads as density")
            end
        end
        attr(l, :color) === nothing && !has_aes(mapping, :color) && (attrs = with_attr(attrs, :color, :muted))
        d.spec.method === :arc && attr(l, :curve) === nothing && (attrs = with_attr(attrs, :curve, 0.5))
    end
    isempty(mapping.positional) && !has_aes(mapping, :x) &&
        (mapping = Mapping(Any[:x, :y], vcat(mapping.named, Pair{Symbol,Any}[:xend => :xend, :yend => :yend])))
    table = NamedTuple{Tuple(first.(vcat(cols, mcols)))}(Tuple(last.(vcat(cols, mcols))))
    Layer(table, mapping, l.mark, attrs, l.rules)
end

# ---- the quick form ----

"""
    chart(g::Network, parts...; kind = :nodelink, layout = :auto, size = degree(), color, labels = 10, title, ...)

The network as a node-link diagram: ties as links (tapered if directed),
nodes as points sized by `size` (a measure or a node attribute) and coloured
by `color` (an attribute, or a measure such as `communities()`), the `labels`
largest labelled. `layout` is a method of `layout(g; method)`, or a
`layout(...)` part with options. `kind = :matrix` draws the adjacency matrix
instead, its nodes in the order of `seriate(g; by = order)`. `parts` and the
other keywords are those of Charts.jl's `chart`.
"""
function Charts.chart(g::Network, parts::ChartPart...; kind::Symbol = :nodelink, layout = :auto, size = degree(), color = nothing,
                      labels::Integer = 10, order = :communities, kwargs...)
    kind in (:nodelink, :matrix) || throw(TiesError("`kind` is :nodelink or :matrix; got $(repr(kind))"))
    kind === :matrix && return matrix_chart(g, order, parts...; kwargs...)
    spec = layout isa NetworkLayout ? layout : Ties.layout(layout; labels)
    colour = color === nothing && g.modes !== nothing ? :mode : color
    # points shrink as there are more of them: the largest 8 pt across for a few dozen nodes, 3 pt for a thousand;
    # a network drawn as its communities keeps the largest, so that their sizes compare
    rmax = nnodes(g) > spec.aggregate ? 8.0 : clamp(50 / sqrt(max(nnodes(g), 1)), 3.0, 8.0)
    # every node as a dot, so that one whose measure is 0 shows; over it, its sized point
    # unless that would be smaller than the dot (a half-point disc in a white ring)
    rdot = 2.0
    dot = point(radius = rdot * pt, stroke = :none)
    dots = colour === nothing ? data(g, :nodes) * dot : data(g, :nodes) * mapping(color = colour) * dot
    sized = colour === nothing ? mapping(size = size) : mapping(size = size, color = colour)
    sized_nodes = Layers([Layer(data = NetworkData(g, :nodes, nothing, (rdot / rmax)^2))])
    layers = data(g, :ties) * link() + dots + sized_nodes * sized * point()
    labels > 0 && (layers = layers + data(g, :nodes) * text())
    chart(layers, spec, scale(:size; range = (1.5pt, rmax * pt)), parts...; kwargs...)
end

function matrix_chart(g::Network, order, parts::ChartPart...; kwargs...)
    n = nnodes(g)
    n <= 300 || throw(TiesError("an adjacency matrix of $(Ties.thousands(n)) nodes has cells too small to read; draw a part of the network"))
    rank = parent(seriate(g; by = order))
    levels = [string(g.keys[v]) for v in sortperm(rank)]
    rows = Int[]
    cols = Int[]
    w = Float64[]
    for v in 1:n, k in Ties.outrange(g, v)
        push!(rows, v)
        push!(cols, Int(g.outnbr[k]))
        push!(w, Float64(Ties.tieweight(g.outw, k)))
    end
    a, b = g.endpoints
    t = NamedTuple{(a, b, :weight)}((string.(g.keys[rows]), string.(g.keys[cols]), w))
    m = Ties.isweighted(g) ? mapping(b, a, color = :weight => string(g.weightname)) : mapping(b, a)
    layer = data(t) * m * tile()
    # the first node at the top left, the diagonal running down to the right, cells about square
    square = (; size = (130mm, 130mm + (haskey(kwargs, :title) ? 12mm : 0mm)))
    kw = haskey(kwargs, :size) ? NamedTuple(kwargs) : merge(NamedTuple(kwargs), square)
    chart(layer, scale(:x; order = levels, label = ""), scale(:y; order = levels, label = ""),
          theme("grid.color" => :none), parts...; kw...)
end

# A first network chart, compiled while the extension precompiles.
@setup_workload begin
    t = (a = ["x", "y", "z", "x", "w"], b = ["y", "z", "x", "w", "v"])
    @compile_workload begin
        g = network(t; from = :a, to = :b, directed = false)
        svg(chart(g; color = communities(), title = "A network"))
        svg(chart(network(t; from = :a, to = :b); size = pagerank()))
        svg(chart(g; kind = :matrix))
    end
end

end
