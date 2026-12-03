# Building a network from an edge table.
#
# The endpoints are coded (codes.jl), and the ties placed by a counting sort
# on the source node. The sort is stable: each node's ties keep the order of
# their rows, which then decides how repeated pairs combine and makes the
# result the same on any number of threads. Each node's ties are then sorted
# by neighbour, repeats combined by the `multi` rule, and the ties in found by
# transposing the ties out, which leaves them sorted too.

const MULTI = (:sum, :count, :first, :last)

"""
    network(table; from, to, weight, directed = true, nodes, key = :node,
            multi, loops = true, unmatched = :error, strict = false)
    network(table; modes = (:a, :b), weight, ...)
    network(; from, to, ...)

A network from an edge table: one row per tie, from the node in column `from`
to the node in column `to`, with an optional `weight` column. Any Tables.jl
table works, and tables built later from the network (`nodes`, `ties`) come
back in the same type.

- `directed = false` makes ties run both ways.
- `nodes = table` gives a node table, whose column `key` names the nodes and
  whose other columns become attributes. Its order sets the nodes' order, and
  nodes with no ties are kept. An endpoint the node table lacks is an error
  unless `unmatched = :add` (a new node) or `:drop` (its row is dropped).
- `key` names the node column in tables built from the network.
- A pair of nodes listed twice is an error unless `multi` says how to combine
  the rows: `:sum` adds their weights, `:count` counts them, `:first` and
  `:last` keep one. In an undirected network, A–B and B–A are the same pair.
- `loops = false` drops self-ties; by default they are kept, and counted.
- Rows with a missing endpoint or weight are dropped and counted;
  `strict = true` stops at the first instead.
- `modes = (:woman, :event)`, in place of `from` and `to`, builds a two-mode
  network: undirected, with ties only between a node of the first column and
  one of the second. Each column is coded apart, so a key in both names two
  nodes; the first column's nodes come first, and the attribute `mode` names
  each node's mode.

Without a table, `network(; from, to, ...)` is a function of a table, for a
line of a Wrangle.jl pipeline.

```julia
g = network(trade; from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
```
"""
function network(@nospecialize(table); from = nothing, to = nothing, weight = nothing, directed::Bool = true,
                 nodes = nothing, key = nothing, multi = nothing, loops::Bool = true,
                 unmatched::Symbol = :error, strict::Bool = false, keep = :auto, modes = nothing)
    if modes !== nothing
        (from === nothing && to === nothing) || throw(TiesError("give either `modes` or `from` and `to`, not both"))
        (length(modes) == 2 && Symbol(modes[1]) !== Symbol(modes[2])) ||
            throw(TiesError("`modes` names two different columns, one for each kind of node, as in `modes = (:woman, :event)`"))
        nodes === nothing || throw(TiesError("a node table for a two-mode network is not supported yet"))
        return build_table(table, Symbol(modes[1]), Symbol(modes[2]), weight, false, nothing, key, multi, loops, unmatched, strict, keep, true)
    end
    from === nothing && throw(TiesError("`network` needs `from`, the column of the nodes ties start from, or `modes` for a two-mode network"))
    to === nothing && throw(TiesError("`network` needs `to`, the column of the nodes ties go to"))
    build_table(table, from, to, weight, directed, nodes, key, multi, loops, unmatched, strict, keep, false)
end

function build_table(@nospecialize(table), from, to, weight, directed::Bool, nodes, key, multi, loops::Bool,
                     unmatched::Symbol, strict::Bool, keep, twomode::Bool)
    multi === nothing || multi in MULTI || throw(TiesError("`multi` is :sum, :count, :first or :last; got $(repr(multi))"))
    unmatched in (:error, :add, :drop) || throw(TiesError("`unmatched` is :error, :add or :drop; got $(repr(unmatched))"))
    Tables.istable(table) || throw(TiesError("`network` needs a table that implements Tables.jl, such as a DataFrame or a named tuple of vectors; got a $(typeof(table))"))
    cols = Tables.columns(table)
    names = Symbol[Tables.columnnames(cols)...]
    fromcol = column(cols, names, Symbol(from), "from")
    tocol = column(cols, names, Symbol(to), "to")
    wcol = weight === nothing ? nothing : column(cols, names, Symbol(weight), "weight")
    keyname = key === nothing ? :node : Symbol(key)
    # the node table
    seed = nothing
    attrs = Pair{Symbol,AbstractVector}[]
    if nodes !== nothing
        Tables.istable(nodes) || throw(TiesError("`nodes` must be a table, such as a DataFrame; got a $(typeof(nodes))"))
        ncols = Tables.columns(nodes)
        nnames = Symbol[Tables.columnnames(ncols)...]
        key === nothing && throw(TiesError("with a node table, `key` names its column of node keys"))
        seed = column(ncols, nnames, keyname, "key")
        any(ismissing, seed) && throw(TiesError("the node table's key column `$keyname` has missing values"))
        for nm in nnames
            nm === keyname && continue
            push!(attrs, nm => Tables.getcolumn(ncols, nm))
        end
    end
    sink = Tables.materializer(table)
    extras = Symbol[nm for nm in names if nm ∉ (Symbol(from), Symbol(to)) && (weight === nothing || nm !== Symbol(weight))]
    keepcols = keep === :auto ? extras : keep === false || keep === nothing ? Symbol[] : Symbol[Symbol(k) for k in keep]
    for k in keepcols
        k in names || throw(TiesError("`keep` names `$k`, which the edge table lacks" * suggest(k, names)))
    end
    build(fromcol, tocol, wcol, cols, keepcols, seed, attrs; directed, keyname, multi, loops, unmatched, strict, sink,
          endpoints = (Symbol(from), Symbol(to)), weightname = weight === nothing ? :weight : Symbol(weight),
          modes = twomode ? (Symbol(from), Symbol(to)) : nothing)
end

network(; kwargs...) = NetworkStep(kwargs)

"""A network to be built from a table: `network(; from, to, ...)` without one."""
struct NetworkStep <: Function
    kwargs::Any
end
(s::NetworkStep)(table) = network(table; s.kwargs...)
Base.show(io::IO, s::NetworkStep) = print(io, "network(; ", join(("$k = $(repr(v))" for (k, v) in s.kwargs), ", "), ")")

function column(cols, names::Vector{Symbol}, name::Symbol, role::String)
    name in names || throw(TiesError("the table has no column `$name` for `$role`" * suggest(name, names)))
    Tables.getcolumn(cols, name)
end

# What the build keeps of each row.
struct RowFilter{S,W}
    src::S
    dst::S
    w::W                     # nothing, or the weight column
    loops::Bool
end
@inline function keeprow(f::RowFilter, i::Int)
    @inbounds s, d = f.src[i], f.dst[i]
    (s == 0 || d == 0) && return false
    (!f.loops && s == d) && return false
    f.w === nothing && return true
    x = @inbounds f.w[i]
    !(ismissing(x) || (x isa AbstractFloat && isnan(x)))
end

function build(@nospecialize(fromcol::AbstractVector), @nospecialize(tocol::AbstractVector), @nospecialize(wcol), cols,
               keepcols::Vector{Symbol}, seed, attrs; directed::Bool, keyname::Symbol, multi, loops::Bool,
               unmatched::Symbol, strict::Bool, sink, endpoints, weightname, modes = nothing)
    rows = length(fromcol)
    coded = modes === nothing ? code_endpoints(fromcol, tocol, seed, unmatched) : code_modes(fromcol, tocol)
    src, dst = coded.src, coded.dst
    n = length(coded.keys)
    if modes !== nothing
        any(p -> first(p) === :mode, attrs) && throw(TiesError("a two-mode network names its nodes' modes in an attribute `mode`; the node table has one already"))
        n1 = count_first_mode(dst, src)
        attrs = Pair{Symbol,AbstractVector}[:mode => vcat(fill(modes[1], n1), fill(modes[2], n - n1))]
    end
    n < typemax(Id) || throw(TiesError("a network holds at most $(typemax(Id) - 1) nodes"))
    # count what will be dropped, and why
    wvec = wcol === nothing ? nothing : weight_column(wcol)
    miss_end, unknown, miss_w, loopsdropped = count_dropped(src, dst, fromcol, tocol, wvec, loops)
    if strict && miss_end + miss_w + unknown > 0
        miss_end > 0 && throw(TiesError("$(thousands(miss_end)) rows have a missing $(endpoints[1]) or $(endpoints[2]), and `strict = true`"))
        miss_w > 0 && throw(TiesError("$(thousands(miss_w)) rows have a missing or NaN $(weightname), and `strict = true`"))
        throw(TiesError("$(thousands(unknown)) rows name a node the node table lacks, and `strict = true`"))
    end
    # node attributes, in node order; nodes added beyond the node table have none
    nodeattrs = Pair{Symbol,AbstractVector}[]
    for (nm, col) in attrs
        k = length(col)
        v = k == n ? collect(col) : vcat(Vector{Union{Missing,eltype(col)}}(col), fill(missing, n - k))
        push!(nodeattrs, nm => v)
    end
    tiecols = isempty(keepcols) ? Pair{Symbol,AbstractVector}[] : Pair{Symbol,AbstractVector}[k => Tables.getcolumn(cols, k) for k in keepcols]
    report = BuildReport(rows, miss_end, miss_w, unknown, loopsdropped, 0, multi, endpoints[1], endpoints[2],
                         wcol === nothing ? nothing : weightname, coded.strategy, seed === nothing ? 0 : length(seed), String[])
    assemble(RowFilter(src, dst, wvec, loops), n, directed, multi, coded.keys, keyname, nodeattrs, tiecols, nothing,
             endpoints, weightname, sink, report; modes)
end

"""
The two columns of a two-mode network coded apart, each in order of first
appearance: the first column's nodes are 1 to n₁, the second's follow. A key
in both columns names two nodes, one of each mode.
"""
function code_modes(@nospecialize(a::AbstractVector), @nospecialize(b::AbstractVector))
    ca = code_endpoints(a, a, nothing, :error)
    cb = code_endpoints(b, b, nothing, :error)
    n1 = length(ca.keys)
    dst = shift_ids(cb.dst, n1)
    K = promote_type(eltype(ca.keys), eltype(cb.keys))
    keys = K === Any ? vcat(Vector{Any}(ca.keys), Vector{Any}(cb.keys)) : vcat(Vector{K}(ca.keys), Vector{K}(cb.keys))
    Coded(ca.src, dst, keys, ca.strategy, Any[], 0)
end

function shift_ids(ids::Vector{Id}, by::Int)
    out = similar(ids)
    @inbounds for i in eachindex(ids)
        out[i] = ids[i] == 0 ? Id(0) : ids[i] + Id(by)
    end
    out
end

"The number of first-mode nodes: one less than the smallest second-mode id."
function count_first_mode(dst::Vector{Id}, src::Vector{Id})
    lo = typemax(Id)
    @inbounds for d in dst
        d != 0 && d < lo && (lo = d)
    end
    lo == typemax(Id) ? Int(maximum(src; init = Id(0))) : Int(lo) - 1
end

"Ties above which a build collects garbage between its stages."
const LARGE_BUILD = 1 << 24

"""
A network from ties given as node ids: placed, sorted, repeats combined by
`multi`, ties in found. `rowmap` maps the filter's rows to the rows of the
edge table the tie columns belong to (`nothing` when they are the same).
"""
function assemble(filter::RowFilter, n::Int, directed::Bool, multi, keys::AbstractVector, keyname::Symbol,
                  nodeattrs::Vector{Pair{Symbol,AbstractVector}}, tiecols::Vector{Pair{Symbol,AbstractVector}}, rowmap,
                  endpoints, weightname::Symbol, sink, report::BuildReport; modes = nothing)
    keeprows = !isempty(tiecols)
    unweighted = filter.w === nothing
    adj = place_ties(filter, n, directed, filter.w, keeprows)
    # The coded endpoints are no longer needed. With no reference left, a quick
    # collection can give their memory back before the ties in are allocated.
    # Its effect on the peak is not yet measured (PLAN.md, 2.5).
    filter = nothing
    length(adj.nbr) >= LARGE_BUILD && GC.gc(false)
    notes = copy(report.notes)
    adj, merged = combine_repeats(adj, multi, directed, keys, endpoints, unweighted, notes)
    if keeprows && merged > 0 && multi in (:sum, :count)
        keeprows = false
        tiecols = Pair{Symbol,AbstractVector}[]
        push!(notes, "other columns of the edge table left out: $(merged) rows were combined (multi = :$multi)")
    end
    outw = adj.w
    nloops = count_loops(adj.ptr, adj.nbr)
    if directed
        inptr, innbr, inpos = transpose_ties(adj.ptr, adj.nbr, n, outw !== nothing)
    else
        inptr, innbr, inpos = adj.ptr, adj.nbr, Id[]
    end
    tierows = keeprows ? (rowmap === nothing ? adj.rows : rowmap[adj.rows]) : nothing
    r = report
    report = BuildReport(r.rows, r.missing_endpoint, r.missing_weight, r.unknown, r.loops_dropped, r.merged + merged, multi,
                         r.from, r.to, r.weight, r.strategy, r.nodetable, notes)
    Network(directed, adj.ptr, adj.nbr, outw, inptr, innbr, inpos, nloops, keys, keyname, nodeattrs,
            tierows, tiecols, endpoints, weightname, sink, report, Ref{Any}(nothing), modes)
end

"""
Rows a build drops, by reason: an endpoint missing, an endpoint the node table
lacks, the weight missing or NaN, a self-tie with `loops = false`. A function
of its own, so that the loop runs on known types.
"""
function count_dropped(src::Vector{Id}, dst::Vector{Id}, fromcol, tocol, wvec, loops::Bool)
    rows = length(src)
    ranges = evenranges(rows, nchunks(rows))
    parts = zeros(Int, 4, length(ranges))
    foreach_chunk(length(ranges)) do c
        me = mu = mw = ld = 0
        @inbounds for i in ranges[c]
            if src[i] == 0 || dst[i] == 0
                ismissing(fromcol[i]) || ismissing(tocol[i]) ? (me += 1) : (mu += 1)
            elseif wvec !== nothing && (ismissing(wvec[i]) || (wvec[i] isa AbstractFloat && isnan(wvec[i])))
                mw += 1
            elseif !loops && src[i] == dst[i]
                ld += 1
            end
        end
        parts[:, c] .= (me, mu, mw, ld)
    end
    t = vec(sum(parts; dims = 2))
    t[1], t[2], t[3], t[4]
end

# The weight column as a vector of numbers (missing kept, to be dropped by the filter).
function weight_column(@nospecialize(col::AbstractVector))
    T = nonmissing(eltype(col))
    T <: Real || throw(TiesError("the weight column holds $(T) values; weights must be numbers"))
    T <: Bool && return Int[ismissing(x) ? 0 : Int(x) for x in col]
    col
end

"Ties placed in rows: pointers, neighbours, weights and source rows, before repeats are combined."
struct Placed{W}
    ptr::Vector{Int}
    nbr::Vector{Id}
    w::W
    rows::Union{Nothing,Vector{Int}}
end

function place_ties(filter::RowFilter, n::Int, directed::Bool, wvec, keeprows::Bool)
    T = wvec === nothing ? Nothing : nonmissing(eltype(wvec))
    place_typed(filter, n, directed, T, keeprows)
end

function place_typed(filter::RowFilter, n::Int, directed::Bool, ::Type{T}, keeprows::Bool) where {T}
    rows = length(filter.src)
    # each node's number of ties out
    ptr = zeros(Int, n + 1)
    count_ties!(ptr, filter, directed, rows)
    # cumulative: ptr[v] is where v's ties start
    ptr[1] = 1
    for v in 1:n
        ptr[v+1] += ptr[v]
    end
    m = ptr[end] - 1
    nbr = Vector{Id}(undef, m)
    w = T === Nothing ? nothing : Vector{T}(undef, m)
    rowof = keeprows ? Vector{Int}(undef, m) : nothing
    # Each piece of the nodes scans every row and places the ties of its own
    # nodes, in row order; so the order does not depend on how many pieces.
    pieces = threaded(m + n) ? balanced(ptr, Threads.nthreads()) : UnitRange{Int}[1:n]
    foreach_range(pieces) do r
        scatter!(nbr, w, rowof, ptr, filter, directed, first(r), last(r), rows)
    end
    Placed(ptr, nbr, w, rowof)
end

threaded(work::Integer) = work >= PARALLEL_AT[] && Threads.nthreads() > 1 && USE_THREADS[]

function count_ties!(ptr::Vector{Int}, filter::RowFilter, directed::Bool, rows::Int)
    if threaded(rows)
        foreach_range(evenranges(rows, nchunks(rows))) do r
            @inbounds for i in r
                keeprow(filter, i) || continue
                s, d = filter.src[i], filter.dst[i]
                atomic_add!(ptr, Int(s) + 1, 1)
                directed || s == d || atomic_add!(ptr, Int(d) + 1, 1)
            end
        end
    else
        @inbounds for i in 1:rows
            keeprow(filter, i) || continue
            s, d = filter.src[i], filter.dst[i]
            ptr[s+1] += 1
            directed || s == d || (ptr[d+1] += 1)
        end
    end
    nothing
end

function scatter!(nbr, w, rowof, ptr, filter::RowFilter, directed::Bool, lo::Int, hi::Int, rows::Int)
    cursor = ptr[lo:hi]
    @inbounds for i in 1:rows
        s, d = filter.src[i], filter.dst[i]
        ins, ind = lo <= s <= hi, !directed && s != d && lo <= d <= hi
        (ins || ind) || continue
        keeprow(filter, i) || continue
        if ins
            p = cursor[s-lo+1]
            cursor[s-lo+1] = p + 1
            nbr[p] = d
            w === nothing || (w[p] = filter.w[i])
            rowof === nothing || (rowof[p] = i)
        end
        if ind
            p = cursor[d-lo+1]
            cursor[d-lo+1] = p + 1
            nbr[p] = s
            w === nothing || (w[p] = filter.w[i])
            rowof === nothing || (rowof[p] = i)
        end
    end
    nothing
end

# ---- sorting each node's ties and combining repeats ----

"""
Each node's ties sorted by neighbour, stably, so that repeated pairs stay in
row order; then repeats combined by `multi`. Returns the ties and how many
rows were combined into ties already seen.
"""
function combine_repeats(p::Placed, multi, directed::Bool, keys, endpoints, unweighted::Bool, notes::Vector{String})
    n = length(p.ptr) - 1
    pieces = threaded(length(p.nbr) + n) ? balanced(p.ptr, nchunks(length(p.nbr) + n)) : UnitRange{Int}[1:n]
    distinct = Vector{Int}(undef, n)
    foreach_range(pieces) do r
        sort_rows!(p, r, distinct)
    end
    m = length(p.nbr)
    total = sum(distinct)
    total == m && return p, 0
    # repeats: find the first, for the message
    if multi === nothing
        v, w = first_repeat(p)
        a, b = keys[v], keys[w]
        rowsrep = directed ? m - total : repeated_rows(p, distinct)
        arrow = directed ? " → " : " – "
        extra = directed ? "" : " An undirected network counts $(repr(a)) – $(repr(b)) and $(repr(b)) – $(repr(a)) as one pair."
        throw(TiesError("$(thousands(rowsrep)) $(rowsrep == 1 ? "row repeats" : "rows repeat") a pair already listed, such as $(repr(a))$arrow$(repr(b)); " *
                        "pass `multi = :sum`, `:count`, `:first` or `:last` to say how to combine them.$extra"))
    end
    if unweighted && multi in (:sum, :count)
        push!(notes, "weights are the number of rows for each pair (multi = :$multi, no weight column)")
    end
    merged = directed ? m - total : repeated_rows(p, distinct)
    q = combined(p, distinct, multi, pieces, unweighted)
    q, merged
end

# Rows combined in an undirected network: each repeated non-loop pair appears in two rows of the arrays.
function repeated_rows(p::Placed, distinct::Vector{Int})
    loops_before = count_loops_all(p.ptr, p.nbr)
    loops_after = 0
    n = length(p.ptr) - 1
    for v in 1:n
        r = p.ptr[v]:p.ptr[v+1]-1
        prev = Id(0)
        for k in r
            u = p.nbr[k]
            u == v && u != prev && (loops_after += 1)
            prev = u
        end
    end
    before = (length(p.nbr) - loops_before) ÷ 2 + loops_before
    after = (sum(distinct) - loops_after) ÷ 2 + loops_after
    before - after
end

count_loops_all(ptr, nbr) = count(v -> any(k -> nbr[k] == v, ptr[v]:ptr[v+1]-1), 1:length(ptr)-1)

function first_repeat(p::Placed)
    for v in 1:length(p.ptr)-1
        for k in p.ptr[v]+1:p.ptr[v+1]-1
            p.nbr[k] == p.nbr[k-1] && return v, Int(p.nbr[k])
        end
    end
    error("no repeat found")
end

function sort_rows!(p::Placed, r::UnitRange{Int}, distinct::Vector{Int})
    keybuf = UInt64[]
    wbuf = p.w === nothing ? nothing : similar(p.w, 0)
    rbuf = p.rows === nothing ? nothing : Int[]
    @inbounds for v in r
        lo, hi = p.ptr[v], p.ptr[v+1] - 1
        len = hi - lo + 1
        if len > 1
            if p.w === nothing && p.rows === nothing
                sort!(view(p.nbr, lo:hi))
            elseif len <= 16
                insertion_sort!(p, lo, hi)
            else
                packed_sort!(p, lo, hi, keybuf, wbuf, rbuf)
            end
        end
        d = len > 0 ? 1 : 0
        for k in lo+1:hi
            p.nbr[k] != p.nbr[k-1] && (d += 1)
        end
        distinct[v] = d
    end
    nothing
end

# Stable: equal neighbours keep their order, which is the rows' order.
function insertion_sort!(p::Placed, lo::Int, hi::Int)
    nbr, w, rows = p.nbr, p.w, p.rows
    @inbounds for k in lo+1:hi
        x = nbr[k]
        wx = w === nothing ? nothing : w[k]
        rx = rows === nothing ? 0 : rows[k]
        j = k - 1
        while j >= lo && nbr[j] > x
            nbr[j+1] = nbr[j]
            w === nothing || (w[j+1] = w[j])
            rows === nothing || (rows[j+1] = rows[j])
            j -= 1
        end
        nbr[j+1] = x
        w === nothing || (w[j+1] = wx)
        rows === nothing || (rows[j+1] = rx)
    end
end

# Neighbour and place packed into one UInt64, sorted, then the weights and rows moved to match.
function packed_sort!(p::Placed, lo::Int, hi::Int, keybuf::Vector{UInt64}, wbuf, rbuf)
    len = hi - lo + 1
    resize!(keybuf, len)
    @inbounds for k in 1:len
        keybuf[k] = (UInt64(p.nbr[lo+k-1]) << 32) | UInt64(k - 1)
    end
    sort!(keybuf)
    if wbuf !== nothing
        resize!(wbuf, len)
        copyto!(wbuf, 1, p.w, lo, len)
    end
    if rbuf !== nothing
        resize!(rbuf, len)
        copyto!(rbuf, 1, p.rows, lo, len)
    end
    @inbounds for k in 1:len
        x = keybuf[k]
        p.nbr[lo+k-1] = Id(x >> 32)
        j = Int(x & 0xffffffff) + 1
        wbuf === nothing || (p.w[lo+k-1] = wbuf[j])
        rbuf === nothing || (p.rows[lo+k-1] = rbuf[j])
    end
end

function combined(p::Placed, distinct::Vector{Int}, multi::Symbol, pieces, unweighted::Bool)
    n = length(p.ptr) - 1
    ptr = Vector{Int}(undef, n + 1)
    ptr[1] = 1
    for v in 1:n
        ptr[v+1] = ptr[v] + distinct[v]
    end
    m = ptr[end] - 1
    nbr = Vector{Id}(undef, m)
    countw = unweighted && multi in (:sum, :count)
    w = countw ? Vector{Int}(undef, m) : multi === :count ? Vector{Int}(undef, m) : p.w === nothing ? nothing : similar(p.w, m)
    rows = p.rows === nothing ? nothing : Vector{Int}(undef, m)
    foreach_range(pieces) do r
        combine_range!(nbr, w, rows, ptr, p, r, multi)
    end
    Placed(ptr, nbr, w, rows)
end

function combine_range!(nbr, w, rows, ptr, p::Placed, r::UnitRange{Int}, multi::Symbol)
    @inbounds for v in r
        out = ptr[v] - 1
        lo, hi = p.ptr[v], p.ptr[v+1] - 1
        k = lo
        while k <= hi
            u = p.nbr[k]
            j = k
            while j < hi && p.nbr[j+1] == u
                j += 1
            end
            out += 1
            nbr[out] = u
            if w !== nothing
                if multi === :count || p.w === nothing
                    w[out] = j - k + 1
                elseif multi === :sum
                    s = p.w[k]
                    for t in k+1:j
                        s += p.w[t]
                    end
                    w[out] = s
                elseif multi === :first
                    w[out] = p.w[k]
                else
                    w[out] = p.w[j]
                end
            end
            rows === nothing || (rows[out] = multi === :last ? p.rows[j] : p.rows[k])
            k = j + 1
        end
    end
end

function count_loops(ptr::Vector{Int}, nbr::Vector{Id})
    c = 0
    @inbounds for v in 1:length(ptr)-1
        r = ptr[v]:ptr[v+1]-1
        isempty(r) && continue
        k = searchsortedfirst(view(nbr, r), Id(v))
        k <= length(r) && nbr[first(r)+k-1] == v && (c += 1)
    end
    c
end

# ---- the ties in ----

"""
The ties in of a directed network, from its ties out: a counting sort on the
target. Scanning sources in order leaves each node's ties in sorted by source.
"""
function transpose_ties(ptr::Vector{Int}, nbr::Vector{Id}, n::Int, withpos::Bool)
    m = length(nbr)
    inptr = zeros(Int, n + 1)
    @inbounds for k in 1:m
        inptr[nbr[k]+1] += 1
    end
    inptr[1] = 1
    for v in 1:n
        inptr[v+1] += inptr[v]
    end
    innbr = Vector{Id}(undef, m)
    inpos = withpos ? Vector{Id}(undef, m) : Id[]
    m < typemax(Id) || !withpos || throw(TiesError("a weighted directed network holds at most $(typemax(Id) - 1) ties"))
    pieces = threaded(m + n) ? balanced(inptr, Threads.nthreads()) : UnitRange{Int}[1:n]
    foreach_range(pieces) do r
        transpose_range!(innbr, inpos, inptr, ptr, nbr, first(r), last(r), withpos)
    end
    inptr, innbr, inpos
end

function transpose_range!(innbr, inpos, inptr, ptr, nbr, lo::Int, hi::Int, withpos::Bool)
    cursor = inptr[lo:hi]
    n = length(ptr) - 1
    @inbounds for u in 1:n
        for k in ptr[u]:ptr[u+1]-1
            v = nbr[k]
            lo <= v <= hi || continue
            p = cursor[v-lo+1]
            cursor[v-lo+1] = p + 1
            innbr[p] = Id(u)
            withpos && (inpos[p] = Id(k))
        end
    end
    nothing
end

# ---- from a matrix ----

"""
    network(A::AbstractMatrix; keys, key = :node, directed)

A network from an adjacency matrix: a tie from i to j wherever `A[i, j]` is
not zero, weighted by it unless every such entry is 1. `keys` names the nodes
(1 to n by default). A symmetric matrix gives an undirected network unless
`directed = true`. With SparseArrays loaded, a sparse matrix is read without
visiting its zeros.
"""
function network(A::AbstractMatrix; keys = nothing, key = :node, directed = nothing)
    size(A, 1) == size(A, 2) || throw(TiesError("an adjacency matrix must be square; this one is $(size(A, 1)) × $(size(A, 2))"))
    idx = findall(!iszero, A)
    I = [c[1] for c in idx]
    J = [c[2] for c in idx]
    V = [A[c] for c in idx]
    from_matrix(I, J, V, size(A), keys, key, directed, A == transpose(A))
end

function from_matrix(I::AbstractVector{<:Integer}, J::AbstractVector{<:Integer}, V::AbstractVector, dims, keys, key, directed, symmetric::Bool)
    n = dims[1]
    names = keys === nothing ? collect(1:n) : collect(keys)
    length(names) == n || throw(TiesError("`keys` has $(length(names)) names for $n nodes"))
    dir = directed === nothing ? !symmetric : directed
    keep = dir ? trues(length(I)) : I .<= J
    weighted = !all(isone, V)
    t = weighted ? (from = names[I[keep]], to = names[J[keep]], weight = V[keep]) : (from = names[I[keep]], to = names[J[keep]])
    network(t; from = :from, to = :to, weight = weighted ? :weight : nothing, directed = dir,
            nodes = NamedTuple{(Symbol(key),)}((names,)), key = key)
end
