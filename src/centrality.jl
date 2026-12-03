# Degree, strength and the centralities computed by iteration.

# ---- degree and strength ----

"""
    degree(g; mode = :all, loops = true, normalise = false)

Each node's number of ties: out (`mode = :out`), in (`:in`) or both (`:all`,
the default). An undirected network ignores `mode`. A self-tie counts twice
in an undirected network and in `:all`, once in `:out` and `:in`, as in
igraph; `loops = false` leaves self-ties out. `normalise = true` divides by
the n − 1 other nodes, and in a two-mode network by the number of nodes of the
other mode (Borgatti and Everett 1997).
"""
@measure degree (:mode, :loops, :normalise)

function compute(m::Measure{:degree}, g::Network)
    mode = modeof(m, g, :all)
    loops = opt(m, :loops, true)
    n = nnodes(g)
    out = Vector{Int}(undef, n)
    @inbounds for v in 1:n
        d = mode === :in ? indeg(g, v) : outdeg(g, v)
        mode === :all && (d += indeg(g, v))
        if g.loops > 0 && hasloop(g, v)
            if g.directed
                loops || (d -= mode === :all ? 2 : 1)
            else
                d += loops ? 1 : -1                  # stored once, counted twice
            end
        end
        out[v] = d
    end
    notes = Note[]
    g.directed && !haskey(m.opts, :mode) && push!(notes, note("mode", ":all", "degree-mode", "ties in and out counted; give `mode = :out` or `:in` for one direction"))
    opt(m, :normalise, false) || return scores(out, defaultname(m), notes, g)
    v = Float64.(out)
    if g.modes !== nothing
        n1 = firstmode(g)
        for i in 1:n
            v[i] /= i <= n1 ? n - n1 : n1
        end
        push!(notes, note("normalise", "by the other mode's nodes", "twomode-degree", "a two-mode network (Borgatti and Everett 1997)"))
    elseif n > 1
        v ./= n - 1
    end
    scores(v, defaultname(m), notes, g)
end

"""
    strength(g; mode = :all)

Each node's sum of tie weights: out, in or both, as [`degree`](@ref). In an
unweighted network it equals the degree. A self-tie counts as in `degree`.
"""
@measure strength (:mode,)

function compute(m::Measure{:strength}, g::Network)
    isweighted(g) || return scores(Float64.(parent(compute(Measure{:degree}(m.opts), g))), defaultname(m), Note[note("weights", "none", "strength-unweighted", "the network has no weights, so strength is the degree")], g)
    mode = modeof(m, g, :all)
    n = nnodes(g)
    s = mode === :all ? rowsums(direction(g, :out), n) .+ rowsums(direction(g, :in), n) : rowsums(direction(g, mode), n)
    if !g.directed && g.loops > 0
        @inbounds for v in 1:n
            k = findtie(g, v, v)
            k == 0 || (s[v] += g.outw[k])
        end
    end
    notes = Note[]
    g.directed && !haskey(m.opts, :mode) && push!(notes, note("mode", ":all", "strength-mode", "weights in and out added; give `mode = :out` or `:in` for one direction"))
    scores(s, defaultname(m), notes, g)
end

# ---- PageRank ----

"""
    pagerank(g; damping = 0.85, personal, weights = true, dangling = :reset, tol = 1e-12, maxiter = 10_000)

The stationary distribution of a random walk that follows ties with
probability `damping`, in proportion to their weights, and otherwise jumps to
a node drawn from the reset distribution: uniform, or `personal` (a vector in
node order, a node attribute's name, or pairs `key => weight`). A node with no
ties out sends its walker to the reset distribution (`dangling = :reset`, as
igraph does) or to any node with equal chance (`:uniform`). In an undirected
network the walk follows ties either way. The values sum to 1. Iteration
stops when the values change by less than `tol` in total.
"""
@measure pagerank (:damping, :personal, :weights, :dangling, :tol, :maxiter)

function compute(m::Measure{:pagerank}, g::Network)
    n = nnodes(g)
    d = Float64(opt(m, :damping, 0.85))
    0 <= d < 1 || throw(TiesError("`damping` is between 0 and 1 (not 1 itself); got $d"))
    weighted = opt(m, :weights, true) && isweighted(g)
    weighted && any(<(0), g.outw) && throw(TiesError("PageRank needs weights of 0 or more; the network has negative weights"))
    tol = Float64(opt(m, :tol, 1e-12))
    maxiter = Int(opt(m, :maxiter, 10_000))
    reset = reset_vector(g, opt(m, :personal, nothing))
    dangling = opt(m, :dangling, :reset)
    dangling in (:reset, :uniform) || throw(TiesError("`dangling` is :reset or :uniform; got $(repr(dangling))"))
    dang = dangling === :uniform ? fill(1 / n, n) : reset
    notes = Note[]
    n == 0 && return scores(Float64[], defaultname(m), notes, g)
    x, iters, change, ndangling = pagerank_iterate(g, d, reset, dang, weighted, tol, maxiter)
    append!(notes, convergence_notes("pagerank", "total change", iters, change, tol, maxiter))
    ndangling > 0 && push!(notes, note("dangling", thousands(ndangling), "pagerank-dangling",
        "nodes with no ties out send their walker to " * (dangling === :uniform ? "any node, with equal chance" : "the reset distribution")))
    isweighted(g) && !weighted && push!(notes, note("weights", "ignored", "pagerank-weights", "weights = false"))
    scores(x, defaultname(m), notes, g)
end

function reset_vector(g::Network, personal)
    n = nnodes(g)
    personal === nothing && return fill(1 / n, n)
    v = if personal isa Symbol
        i = findfirst(p -> first(p) === personal, g.attrs)
        i === nothing && throw(TiesError("no node attribute `$personal` for `personal`" * suggest(personal, first.(g.attrs))))
        Float64[ismissing(x) ? 0.0 : Float64(x) for x in last(g.attrs[i])]
    elseif personal isa AbstractVector{<:Pair} || personal isa AbstractDict
        r = zeros(n)
        for (k, w) in personal
            r[nodeid(g, k)] = w
        end
        r
    elseif personal isa AbstractVector
        length(personal) == n || throw(TiesError("`personal` has $(length(personal)) values for $n nodes"))
        Float64.(personal)
    else
        throw(TiesError("`personal` is a vector in node order, a node attribute's name, or pairs `key => weight`"))
    end
    any(<(0), v) && throw(TiesError("`personal` has negative values"))
    s = sum(v)
    s > 0 || throw(TiesError("`personal` sums to zero"))
    v ./ s
end

function pagerank_iterate(g::Network, d::Float64, reset::Vector{Float64}, dang::Vector{Float64}, weighted::Bool, tol::Float64, maxiter::Int)
    n = nnodes(g)
    outdir = direction(g, :out; weighted)
    indir = direction(g, :in; weighted)
    outs = rowsums(outdir, n)
    ranges = node_chunks(indir)
    ndangling = count(iszero, outs)
    x = fill(1 / n, n)
    y = Vector{Float64}(undef, n)
    xnew = Vector{Float64}(undef, n)
    iters = 0
    change = Inf
    while iters < maxiter
        iters += 1
        change = pagerank_step!(xnew, x, y, outs, reset, dang, d, indir, ranges)
        x, xnew = xnew, x
        change < tol && break
    end
    total = chunked_sum(Base.Fix1(getindex, x), ranges)
    x ./= total
    x, iters, change, ndangling
end

# One step of the walk: xnew from x, in two passes over the nodes. The first
# divides each node's value by its ties out and adds up the dangling nodes'
# values; the second pulls along the ties in and adds the jumps, each chunk
# summing its own change. The vectors come in as arguments, so no closure
# captures a name the loop reassigns.
function pagerank_step!(xnew, x, y, outs, reset, dang, d::Float64, indir::Dir, ranges)
    parts = zeros(length(ranges))
    foreach_chunk(length(ranges)) do c
        parts[c] = spread!(y, x, outs, ranges[c])
    end
    dmass = sum_in_order(parts)
    foreach_chunk(length(ranges)) do c
        parts[c] = gather!(xnew, x, y, reset, dang, d, dmass, indir, ranges[c])
    end
    sum_in_order(parts)
end

function spread!(y, x, outs, r::UnitRange{Int})
    m = 0.0
    @inbounds for v in r
        if outs[v] == 0
            y[v] = 0.0
            m += x[v]
        else
            y[v] = x[v] / outs[v]
        end
    end
    m
end

function gather!(xnew, x, y, reset, dang, d::Float64, dmass::Float64, indir::Dir, r::UnitRange{Int})
    change = 0.0
    @inbounds for v in r
        s = 0.0
        for k in dirrange(indir, v)
            s += y[indir.nbr[k]] * dirweight(indir, k)
        end
        xv = (1 - d) * reset[v] + d * dmass * dang[v] + d * s
        change += abs(xv - x[v])
        xnew[v] = xv
    end
    change
end
