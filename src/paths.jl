# Shortest paths: the sweep behind betweenness, closeness, harmonic centrality
# and eccentricity, and the functions that return distances and paths.
#
# A weight is a tie's strength, never its length. A path measure counts steps
# unless `cost` says how long each tie is: the name of a tie column (the
# weight column among them) or a function of the weight, such as `inv`.

# ---- costs ----

"""
The length of each tie out, or `nothing` for steps. `cost` is `nothing`, a
column name, or a function of the weight.
"""
function tie_costs(g::Network, cost)
    cost === nothing && return nothing
    c = if cost isa Symbol
        if isweighted(g) && cost === g.weightname
            Float64.(g.outw)
        else
            i = findfirst(p -> first(p) === cost, g.tiecols)
            i === nothing && throw(TiesError("`cost = :$cost` names no tie column" *
                (isweighted(g) ? "; the weight column is `$(g.weightname)`" : "") * suggest(cost, vcat(g.weightname, first.(g.tiecols)))))
            g.tierows === nothing && throw(TiesError("the tie columns were left out when the network was built"))
            Float64[Float64(x) for x in last(g.tiecols[i])[g.tierows]]
        end
    elseif cost isa Base.Callable
        isweighted(g) || throw(TiesError("`cost = $cost` is a function of the weight, but the network has no weights"))
        Float64[Float64(cost(w)) for w in g.outw]
    else
        throw(TiesError("`cost` is a tie column's name or a function of the weight, such as `inv`; got $(repr(cost))"))
    end
    all(x -> x > 0 && isfinite(x), c) || throw(TiesError("every tie's cost must be a positive number; " *
        "$(count(x -> !(x > 0 && isfinite(x)), c)) are not (a weight of 0 under `cost = inv` gives Inf)"))
    c
end

"Where each tie in sits among the ties out: kept for weighted networks, found when needed for others."
function in_positions(g::Network)
    !isempty(g.inpos) && return g.inpos
    _, _, pos = transpose_ties(g.outptr, g.outnbr, nnodes(g), true)
    pos
end

"""
The ties to walk for direction `mode`, with costs: `:out` and `:in` follow
direction; `:all` ignores it, a pair tied both ways counting as one tie of
the smaller cost.
"""
function path_direction(g::Network, mode::Symbol, costs::Union{Nothing,Vector{Float64}})
    if !g.directed || mode === :out
        return Dir(g.outptr, g.outnbr, costs, nothing)
    elseif mode === :in
        return costs === nothing ? Dir(g.inptr, g.innbr, nothing, nothing) : Dir(g.inptr, g.innbr, costs, in_positions(g))
    end
    ptr, nbr, c = undirected_view(g, costs)
    Dir(ptr, nbr, c, nothing)
end

"""
Each node's neighbours either way, sorted, each once, self-ties left out;
with costs, the smaller of a pair's two.
"""
function undirected_view(g::Network, costs::Union{Nothing,Vector{Float64}})
    n = nnodes(g)
    pos = costs === nothing || !g.directed ? nothing : in_positions(g)
    ptr = Vector{Int}(undef, n + 1)
    ptr[1] = 1
    counts = Vector{Int}(undef, n)
    ranges = balanced(g.outptr, nchunks(length(g.outnbr) + n))
    foreach_range(ranges) do r
        for v in r
            counts[v] = merged_count(g, v)
        end
    end
    for v in 1:n
        ptr[v+1] = ptr[v] + counts[v]
    end
    nbr = Vector{Id}(undef, ptr[end] - 1)
    c = costs === nothing ? nothing : Vector{Float64}(undef, ptr[end] - 1)
    foreach_range(ranges) do r
        for v in r
            merge_into!(nbr, c, ptr[v], g, v, costs, pos)
        end
    end
    ptr, nbr, c
end

function merged_count(g::Network, v::Int)
    a, b = outrange(g, v), g.directed ? inrange(g, v) : (1:0)
    i, j, cnt = first(a), first(b), 0
    @inbounds while i <= last(a) || j <= last(b)
        x = i <= last(a) ? g.outnbr[i] : typemax(Id)
        y = j <= last(b) ? g.innbr[j] : typemax(Id)
        u = min(x, y)
        x == u && (i += 1)
        y == u && (j += 1)
        u == v || (cnt += 1)
    end
    cnt
end

function merge_into!(nbr, c, start::Int, g::Network, v::Int, costs, pos)
    a, b = outrange(g, v), g.directed ? inrange(g, v) : (1:0)
    i, j, p = first(a), first(b), start
    @inbounds while i <= last(a) || j <= last(b)
        x = i <= last(a) ? g.outnbr[i] : typemax(Id)
        y = j <= last(b) ? g.innbr[j] : typemax(Id)
        u = min(x, y)
        cost = Inf
        if x == u
            costs === nothing || (cost = min(cost, costs[i]))
            i += 1
        end
        if y == u
            costs === nothing || (cost = min(cost, costs[pos[j]]))
            j += 1
        end
        u == v && continue
        nbr[p] = u
        c === nothing || (c[p] = cost)
        p += 1
    end
end

# Two path lengths are equal when they differ by less than this share of the
# larger, as igraph compares them; sums of the same costs in another order
# can differ in the last bits.
const PATH_EPS = 1e-10
@inline pathequal(a::Float64, b::Float64) = abs(a - b) <= PATH_EPS * max(abs(a), abs(b))

# ---- the sweep ----

"A sweep's key: the direction, the cost and, for sampled sweeps, the sample."
struct SweepKey
    mode::Symbol
    cost::Any
end
Base.:(==)(a::SweepKey, b::SweepKey) = a.mode === b.mode && a.cost === b.cost
Base.hash(k::SweepKey, h::UInt) = hash(k.mode, hash(objectid(k.cost), h))

sweep_text(k::SweepKey) = "shortest paths from every node (" * string(k.mode) * ", " *
    (k.cost === nothing ? "steps" : "cost = " * (k.cost isa Symbol ? ":" * string(k.cost) : string(k.cost))) * ")"

"The workspace of one task: distances, path counts, dependencies, the order nodes were reached in, a heap."
struct SweepSpace
    dist::Vector{Int32}
    distf::Vector{Float64}
    sigma::Vector{Float64}
    delta::Vector{Float64}
    order::Vector{Int32}
    heap::Vector{Int32}
    place::Vector{Int32}       # each node's place in the heap; 0 if not in it, -1 once settled
end
SweepSpace(n::Int) = SweepSpace(fill(Int32(-1), n), fill(Inf, n), zeros(n), zeros(n), Vector{Int32}(undef, n),
                                Vector{Int32}(undef, n), zeros(Int32, n))

"What a sweep is asked for."
mutable struct SweepWants
    betweenness::Bool
    tiebetweenness::Bool
    closeness::Bool
    harmonic::Bool
    eccentricity::Bool
end

"""
Runs the measures that share a sweep: one search from each node, its results
read by every measure that needs them.
"""
function run_sweep(g::Network, key::SweepKey, ms::Vector{Measure})
    n = nnodes(g)
    costs = tie_costs(g, key.cost)
    d = path_direction(g, key.mode, costs)
    wants = SweepWants(false, false, false, false, false)
    for m in ms
        k = kind(m)
        k === :betweenness && (wants.betweenness = true)
        k === :tiebetweenness && (wants.tiebetweenness = true)
        k === :closeness && (wants.closeness = true)
        k === :harmonic && (wants.harmonic = true)
        k === :eccentricity && (wants.eccentricity = true)
    end
    res = if wants.betweenness || wants.tiebetweenness || costs !== nothing
        brandes(d, n, wants, costs !== nothing)
    else
        msbfs(d, n, collect(1:n))
    end
    [sweep_result(m, g, key, res, costs !== nothing) for m in ms]
end

"Per-source results of a sweep."
struct SweepResult
    total::Vector{Float64}       # sum of distances to the nodes reached
    reached::Vector{Int}         # nodes reached, the source left out
    harmonic::Vector{Float64}    # sum of 1/distance
    ecc::Vector{Float64}         # largest distance to a node reached
    bet::Vector{Float64}         # betweenness, summed over sources (each ordered pair once)
    tie::Vector{Float64}         # per entry of the direction walked
end

function sweep_chunks(n::Int, nsources::Int, keep_partials::Bool)
    C = nsources < 64 || n * 64 < PARALLEL_AT[] ? 1 : clamp(cld(nsources, 32), 1, 64)
    keep_partials && (C = clamp(min(C, (1 << 29) ÷ max(8n, 1)), 1, 64))     # partial sums within 512 MB
    C
end

"Brandes's algorithm from every node: breadth-first search, or Dijkstra's with costs."
function brandes(d::Dir, n::Int, wants::SweepWants, weighted::Bool)
    m = length(d.nbr)
    total, harm, ecc = zeros(n), zeros(n), zeros(n)
    reached = zeros(Int, n)
    needbet = wants.betweenness || wants.tiebetweenness
    C = sweep_chunks(n, n, needbet)
    ranges = evenranges(n, C)
    betp = wants.betweenness ? [zeros(n) for _ in 1:C] : Vector{Float64}[]
    tiep = wants.tiebetweenness ? [zeros(m) for _ in 1:C] : Vector{Float64}[]
    pool = workspace_pool(() -> SweepSpace(n), C)
    foreach_chunk(C) do c
        with_workspace(pool) do ws
            bet = wants.betweenness ? betp[c] : nothing
            tie = wants.tiebetweenness ? tiep[c] : nothing
            for s in ranges[c]
                cnt = weighted ? dijkstra_sigma!(ws, d, s) : bfs_sigma!(ws, d, s)
                source_stats!(total, reached, harm, ecc, ws, s, cnt, weighted)
                needbet && accumulate!(bet, tie, ws, d, s, cnt, weighted)
                reset!(ws, cnt)
            end
        end
    end
    SweepResult(total, reached, harm, ecc, wants.betweenness ? sum_partials(betp) : Float64[],
                wants.tiebetweenness ? sum_partials(tiep) : Float64[])
end

"Runs `f(ws)` with a workspace from the pool, and always gives it back."
function with_workspace(f, pool::Channel{Any})
    ws = take!(pool)
    try
        f(ws)
    finally
        put!(pool, ws)
    end
end

function workspace_pool(make, C::Int)
    k = min(C, Threads.nthreads())
    pool = Channel{Any}(k)
    for _ in 1:k
        put!(pool, make())
    end
    pool
end

"Partial sums added in chunk order, so the result does not depend on the threads."
function sum_partials(parts::Vector{Vector{Float64}})
    out = copy(parts[1])
    for p in parts[2:end]
        out .+= p
    end
    out
end

function bfs_sigma!(ws::SweepSpace, d::Dir, s::Int)
    dist, sigma, order = ws.dist, ws.sigma, ws.order
    @inbounds begin
        dist[s] = 0
        sigma[s] = 1.0
        order[1] = s
        head, tail = 1, 1
        while head <= tail
            v = order[head]
            head += 1
            dv = dist[v]
            for k in dirrange(d, v)
                w = d.nbr[k]
                if dist[w] < 0
                    dist[w] = dv + 1
                    tail += 1
                    order[tail] = w
                end
                dist[w] == dv + 1 && (sigma[w] += sigma[v])
            end
        end
    end
    tail
end

function dijkstra_sigma!(ws::SweepSpace, d::Dir, s::Int)
    dist, sigma, order, heap, place = ws.distf, ws.sigma, ws.order, ws.heap, ws.place
    cnt = 0
    hn = 0
    @inbounds begin
        dist[s] = 0.0
        sigma[s] = 1.0
        hn = heap_push!(heap, place, dist, hn, Int32(s))
        while hn > 0
            v, hn = heap_pop!(heap, place, dist, hn)
            cnt += 1
            order[cnt] = v
            place[v] = -1
            dv = dist[v]
            for k in dirrange(d, v)
                w = d.nbr[k]
                place[w] == -1 && continue
                alt = dv + dirweight(d, k)
                if place[w] == 0
                    dist[w] = alt
                    sigma[w] = sigma[v]
                    hn = heap_push!(heap, place, dist, hn, Int32(w))
                elseif pathequal(alt, dist[w])
                    sigma[w] += sigma[v]
                elseif alt < dist[w]
                    dist[w] = alt
                    sigma[w] = sigma[v]
                    heap_up!(heap, place, dist, Int(place[w]))
                end
            end
        end
    end
    cnt
end

# A four-ary min-heap of nodes keyed by distance; `place` holds each node's index in it.
@inline function heap_push!(heap, place, key, hn::Int, v::Int32)
    hn += 1
    @inbounds heap[hn] = v
    @inbounds place[v] = hn
    heap_up!(heap, place, key, hn)
    hn
end

@inline function heap_up!(heap, place, key, i::Int)
    @inbounds begin
        v = heap[i]
        kv = key[v]
        while i > 1
            p = (i - 2) ÷ 4 + 1
            u = heap[p]
            key[u] <= kv && break
            heap[i] = u
            place[u] = i
            i = p
        end
        heap[i] = v
        place[v] = i
    end
end

@inline function heap_pop!(heap, place, key, hn::Int)
    @inbounds begin
        top = heap[1]
        last = heap[hn]
        hn -= 1
        if hn > 0
            i = 1
            kl = key[last]
            while true
                c1 = 4(i - 1) + 2
                c1 > hn && break
                best, kb = c1, key[heap[c1]]
                for c in c1+1:min(c1 + 3, hn)
                    kc = key[heap[c]]
                    kc < kb && (best = c; kb = kc)
                end
                kb >= kl && break
                heap[i] = heap[best]
                place[heap[i]] = i
                i = best
            end
            heap[i] = last
            place[last] = i
        end
        return top, hn
    end
end

function source_stats!(total, reached, harm, ecc, ws::SweepSpace, s::Int, cnt::Int, weighted::Bool)
    t, h, e = 0.0, 0.0, 0.0
    @inbounds for i in 2:cnt
        v = ws.order[i]
        dv = weighted ? ws.distf[v] : Float64(ws.dist[v])
        t += dv
        h += 1 / dv
        e = max(e, dv)
    end
    @inbounds total[s], reached[s], harm[s], ecc[s] = t, cnt - 1, h, e
end

# Dependencies accumulated from the farthest node back, through each node's successors.
function accumulate!(bet, tie, ws::SweepSpace, d::Dir, s::Int, cnt::Int, weighted::Bool)
    sigma, delta, order = ws.sigma, ws.delta, ws.order
    @inbounds for i in cnt:-1:1
        v = order[i]
        dv = weighted ? ws.distf[v] : Float64(ws.dist[v])
        acc = 0.0
        for k in dirrange(d, v)
            w = d.nbr[k]
            succ = weighted ? (ws.place[w] == -1 && pathequal(ws.distf[w], dv + dirweight(d, k)) && ws.distf[w] > dv) :
                              ws.dist[w] == ws.dist[v] + 1
            succ || continue
            c = sigma[v] / sigma[w] * (1 + delta[w])
            acc += c
            tie === nothing || (tie[k] += c)
        end
        delta[v] = acc
        bet === nothing || v == s || (bet[v] += acc)
    end
end

function reset!(ws::SweepSpace, cnt::Int)
    @inbounds for i in 1:cnt
        v = ws.order[i]
        ws.dist[v] = -1
        ws.distf[v] = Inf
        ws.sigma[v] = 0.0
        ws.delta[v] = 0.0
        ws.place[v] = 0
    end
end

# ---- 64 searches at once ----

"""
Breadth-first searches from 64 sources at once, each node holding a word whose
bits say which searches have reached it (Then et al. 2014). Ties are read once
for all 64. Gives each source's sum of distances, nodes reached, sum of
inverse distances and eccentricity.
"""
function msbfs(d::Dir, n::Int, sources::Vector{Int})
    total, harm, ecc = zeros(n), zeros(n), zeros(n)
    reached = zeros(Int, n)
    batches = [sources[i:min(i + 63, end)] for i in 1:64:length(sources)]
    C = clamp(length(batches) * 64 < PARALLEL_AT[] ÷ 8 ? 1 : length(batches), 1, length(batches))
    pool = workspace_pool(() -> BitSpace(n), max(C, 1))
    foreach_chunk(length(batches)) do b
        with_workspace(ws -> msbfs_batch!(ws, d, batches[b], total, reached, harm, ecc), pool)
    end
    SweepResult(total, reached, harm, ecc, Float64[], Float64[])
end

struct BitSpace
    seen::Vector{UInt64}
    visit::Vector{UInt64}
    next::Vector{UInt64}
    frontier::Vector{Int32}
    newfrontier::Vector{Int32}
    touched::Vector{Int32}
end
BitSpace(n::Int) = BitSpace(zeros(UInt64, n), zeros(UInt64, n), zeros(UInt64, n), Int32[], Int32[], Int32[])

function msbfs_batch!(ws::BitSpace, d::Dir, batch::Vector{Int}, total, reached, harm, ecc)
    seen, visit, next = ws.seen, ws.visit, ws.next
    frontier, newfrontier, touched = ws.frontier, ws.newfrontier, ws.touched
    empty!(frontier)
    cnt = zeros(Int, 64)
    tot = zeros(Int, 64)
    hsum = zeros(64)
    lev = zeros(Int, 64)
    rch = zeros(Int, 64)
    @inbounds begin
        for (b, s) in enumerate(batch)
            bit = UInt64(1) << (b - 1)
            visit[s] == 0 && push!(frontier, s)
            seen[s] |= bit
            visit[s] |= bit
        end
        allseen = Int32[]                       # every node touched, to clear the words afterwards
        append!(allseen, frontier)
        level = 0
        while !isempty(frontier)
            level += 1
            for v in frontier
                bits = visit[v]
                for k in dirrange(d, v)
                    w = d.nbr[k]
                    nb = bits & ~seen[w]
                    nb == 0 && continue
                    next[w] == 0 && push!(touched, w)
                    next[w] |= nb
                end
            end
            for v in frontier
                visit[v] = 0
            end
            empty!(newfrontier)
            for w in touched
                nb = next[w] & ~seen[w]
                next[w] = 0
                nb == 0 && continue
                seen[w] == 0 && push!(allseen, w)
                seen[w] |= nb
                visit[w] = nb
                push!(newfrontier, w)
                while nb != 0
                    cnt[trailing_zeros(nb)+1] += 1
                    nb &= nb - 1
                end
            end
            empty!(touched)
            for b in 1:length(batch)
                c = cnt[b]
                c == 0 && continue
                tot[b] += c * level
                rch[b] += c
                hsum[b] += c / level
                lev[b] = level
                cnt[b] = 0
            end
            frontier, newfrontier = newfrontier, frontier
        end
        for v in allseen
            seen[v] = 0
            visit[v] = 0
        end
        for (b, s) in enumerate(batch)
            total[s], reached[s], harm[s], ecc[s] = tot[b], rch[b], hsum[b], lev[b]
        end
    end
    nothing
end

# ---- the measures ----

"""
    betweenness(g; cost, normalise = false, sample, delta = 0.1, seed = 1)

How often each node lies on shortest paths between others: the sum over
pairs of the share of their shortest paths through it (Brandes 2001). Paths
follow direction. An undirected network counts each pair once, as igraph
does. Paths count steps unless `cost` gives each tie a length (a tie column,
or a function of the weight such as `inv`). `normalise = true` divides by the
number of pairs not including the node.

With `sample = r`, the values are estimated from `r` shortest paths between
random pairs (Riondato and Kornaropoulos 2016): the notes give the bound that
holds for every node at once with probability 1 − `delta`. The same `seed`
gives the same estimate on any number of threads.
"""
@measure betweenness (:cost, :normalise, :sample, :delta, :seed)

"""
    tiebetweenness(g; cost, normalise = false)

Betweenness of ties: the sum over pairs of the share of their shortest paths
that use the tie (Girvan and Newman 2002). For [`ties`](@ref).
"""
@measure tiebetweenness (:cost, :normalise)
level(::Measure{:tiebetweenness}) = :tie

"""
    closeness(g; mode = :out, cost, normalise = false)

The inverse of a node's total distance to the nodes it reaches (`mode =
:out`), to the nodes that reach it (`:in`), or either way (`:all`). Only the
nodes reached count, as in igraph since 0.10; in a network in pieces,
[`harmonic`](@ref) compares nodes better. `normalise = true` multiplies by
the number of nodes reached, giving the inverse of the mean distance. A node
that reaches none gets NaN.
"""
@measure closeness (:mode, :cost, :normalise)

"""
    harmonic(g; mode = :out, cost, normalise = false)

Harmonic centrality: the sum of inverse distances to every other node, an
unreached node adding 0 (Marchiori and Latora 2000). `normalise = true`
divides by n − 1.
"""
@measure harmonic (:mode, :cost, :normalise)

"""
    eccentricity(g; mode = :out, cost)

The longest distance from each node to a node it reaches.
"""
@measure eccentricity (:mode, :cost)

for K in (:betweenness, :tiebetweenness)
    @eval defaultname(m::Measure{$(QuoteNode(K))}) = $(QuoteNode(K))
end
for K in (:closeness, :harmonic, :eccentricity)
    @eval defaultname(m::Measure{$(QuoteNode(K))}) = moded($(QuoteNode(K)), m, :out)
end

function sweepkey(m::Measure{K}, g::Network) where {K}
    K in (:betweenness, :tiebetweenness, :closeness, :harmonic, :eccentricity) || return nothing
    K === :betweenness && opt(m, :sample, nothing) !== nothing && return nothing
    mode = K in (:betweenness, :tiebetweenness) ? :out : modeof(m, g, :out)
    SweepKey(mode, opt(m, :cost, nothing))
end

for K in (:betweenness, :tiebetweenness, :closeness, :harmonic, :eccentricity)
    @eval compute(m::Measure{$(QuoteNode(K))}, g::Network) = compute_sweep(m, g)
end

function compute_sweep(m::Measure, g::Network)
    key = sweepkey(m, g)
    key === nothing && return compute_sampled(m, g)
    only(run_sweep(g, key, Measure[m]))
end

function sweep_result(m::Measure{K}, g::Network, key::SweepKey, r::SweepResult, weighted::Bool) where {K}
    n = nnodes(g)
    notes = Note[]
    normalise = opt(m, :normalise, false)
    key.cost === nothing || push!(notes, note("cost", key.cost isa Symbol ? ":$(key.cost)" : string(key.cost), "paths-cost", "each tie's length; paths are shortest in total length"))
    if K === :betweenness
        v = copy(r.bet)
        g.directed || (v ./= 2)
        if normalise && g.modes !== nothing
            twomode_betweenness!(v, g)
            push!(notes, note("normalise", "by each mode's largest possible", "twomode-betweenness", "a two-mode network (Borgatti and Everett 1997)"))
        elseif normalise && n > 2
            v ./= g.directed ? (n - 1) * (n - 2) : (n - 1) * (n - 2) / 2
        end
        return scores(v, defaultname(m), notes, g)
    elseif K === :tiebetweenness
        entries = tie_entries(g)
        v = if g.directed
            r.tie[entries]
        else
            [(r.tie[k] + r.tie[findtie(g, g.outnbr[k], src)]) / 2 for (k, src) in zip(entries, entry_sources(g)[entries])]
        end
        normalise && n > 1 && (v ./= g.directed ? n * (n - 1) : n * (n - 1) / 2)
        return Scores(v, defaultname(m), notes, tie_labels(g))
    elseif K === :closeness
        v = if normalise && g.modes !== nothing
            push!(notes, note("normalise", "by each mode's shortest possible distances", "twomode-closeness", "a two-mode network (Borgatti and Everett 1997); times the share of other nodes reached, as NetworkX"))
            twomode_closeness(g, r.reached, r.total)
        else
            [r.reached[i] == 0 ? NaN : (normalise ? r.reached[i] : 1) / r.total[i] for i in 1:n]
        end
        unreached = count(i -> r.reached[i] < n - 1, 1:n)
        unreached > 0 && push!(notes, note("reach", "$(thousands(unreached)) of $(thousands(n))", "closeness-reached",
            "nodes that do not reach every other: distances summed over the nodes they reach"))
        return scores(v, defaultname(m), notes, g)
    elseif K === :harmonic
        v = normalise && n > 1 ? r.harmonic ./ (n - 1) : copy(r.harmonic)
        return scores(v, defaultname(m), notes, g)
    elseif K === :eccentricity
        v = weighted ? copy(r.ecc) : Int.(r.ecc)
        return scores(v, defaultname(m), notes, g)
    end
    error("no sweep result for $K")
end

# ---- sampled betweenness ----

function compute_sampled(m::Measure{:betweenness}, g::Network)
    r = Int(opt(m, :sample, 0))
    r > 0 || throw(TiesError("`sample` is a number of pairs, more than 0"))
    nnodes(g) >= 2 || throw(TiesError("sampled betweenness needs two nodes or more"))
    delta = Float64(opt(m, :delta, 0.1))
    seed = Int(opt(m, :seed, 1))
    costs = tie_costs(g, opt(m, :cost, nothing))
    n = nnodes(g)
    dout = path_direction(g, :out, costs)
    din = path_direction(g, :in, costs)
    counts = zeros(Int, n)
    C = clamp(cld(r, 256), 1, 64)
    ranges = evenranges(r, C)
    pool = workspace_pool(() -> SweepSpace(n), C)
    foreach_chunk(C) do c
        rng = Random.Xoshiro((seed % UInt64) * 0x9e3779b97f4a7c15 + UInt64(c))     # one stream per chunk, as many chunks on any number of threads
        local_counts = zeros(Int, n)
        with_workspace(pool) do ws
            for _ in ranges[c]
                s = rand(rng, 1:n)
                t = rand(rng, 1:n-1)
                t >= s && (t += 1)                 # a pair of two different nodes
                sample_path!(local_counts, ws, dout, din, s, t, rng, costs !== nothing)
            end
        end
        for v in 1:n
            local_counts[v] == 0 || atomic_add!(counts, v, local_counts[v])
        end
    end
    pairs = g.directed ? n * (n - 1) : n * (n - 1) / 2
    est = counts ./ r .* pairs
    normalise = opt(m, :normalise, false)
    normalise && n > 2 && (est ./= g.directed ? (n - 1) * (n - 2) : (n - 1) * (n - 2) / 2)
    vd = vertex_diameter_bound(g, dout)
    eps = sqrt(0.5 * (floor(log2(max(vd - 2, 1))) + 1 + log(1 / delta)) / r)
    scale = normalise ? (g.directed ? n * (n - 1) / ((n - 1) * (n - 2)) : (n * (n - 1) / 2) / ((n - 1) * (n - 2) / 2)) : pairs
    notes = Note[note("sample", "$(thousands(r)) pairs", "betweenness-sampled",
                      "estimated (Riondato and Kornaropoulos 2016); with probability $(1 - delta), every value is within $(sprintf_g(eps * scale)) of the exact one"),
                 note("seed", seed, "betweenness-seed", "the same seed gives the same estimate on any number of threads")]
    costs === nothing || push!(notes, note("cost", string(opt(m, :cost, nothing)), "paths-cost", "each tie's length"))
    scores(est, :betweenness, notes, g)
end

# One shortest path from s to t, drawn with each path equally likely; adds 1 to each node inside it.
function sample_path!(counts, ws::SweepSpace, dout::Dir, din::Dir, s::Int, t::Int, rng, weighted::Bool)
    cnt = weighted ? dijkstra_sigma!(ws, dout, s) : bfs_sigma!(ws, dout, s)
    reachedt = weighted ? isfinite(ws.distf[t]) : ws.dist[t] >= 0
    if reachedt
        v = t
        while true
            # a predecessor p of v, chosen with probability σ(p)/σ(v)
            target = rand(rng) * ws.sigma[v]
            acc = 0.0
            chosen = 0
            dv = weighted ? ws.distf[v] : Float64(ws.dist[v])
            for k in dirrange(din, v)
                p = din.nbr[k]
                isp = weighted ? (isfinite(ws.distf[p]) && pathequal(ws.distf[p] + dirweight(din, k), dv) && ws.distf[p] < dv) :
                                 ws.dist[p] >= 0 && ws.dist[p] == ws.dist[v] - 1
                isp || continue
                acc += ws.sigma[p]
                chosen = p
                acc >= target && break
            end
            (chosen == s || chosen == 0) && break
            counts[chosen] += 1
            v = chosen
        end
    end
    reset!(ws, cnt)
end

"""
An upper bound on the number of nodes in a shortest path. In an undirected
network, a path within a component is at most twice the eccentricity of any
of its nodes long, so one search per component bounds it; in a directed
network the bound is the number of nodes.
"""
function vertex_diameter_bound(g::Network, d::Dir)
    n = nnodes(g)
    (n <= 2 || g.directed) && return max(n, 1)
    p = compute(Measure{:components}(NamedTuple()), g)
    reps = zeros(Int, ngroups(p))                 # each component's first node, in one pass
    for v in n:-1:1
        reps[p[v]] = v
    end
    r = msbfs(d, n, reps)
    2 * Int(maximum(r.ecc[reps])) + 1
end

# ---- distances and paths ----

"""
    distance(g, a, b; mode = :out, cost)

The length of the shortest path from `a` to `b`: its number of steps, or its
total cost. `Inf` when `b` cannot be reached.
"""
function distance(g::Network, a, b; mode::Symbol = :out, cost = nothing)
    s, t = nodeid(g, a), nodeid(g, b)
    costs = tie_costs(g, cost)
    if costs === nothing
        lv = bfs_levels(g, s, checkmode(mode); target = t)
        return lv[t] < 0 ? Inf : Float64(lv[t])
    end
    ws = SweepSpace(nnodes(g))
    dijkstra_sigma!(ws, path_direction(g, checkmode(mode), costs), s)
    ws.distf[t]
end

"""
    path(g, a, b; mode = :out, cost)

The keys of the nodes on a shortest path from `a` to `b`, both ends included;
empty when there is none. Of several shortest paths, the one through the
earliest nodes.
"""
function path(g::Network, a, b; mode::Symbol = :out, cost = nothing)
    s, t = nodeid(g, a), nodeid(g, b)
    costs = tie_costs(g, cost)
    d = path_direction(g, checkmode(mode), costs)
    back = path_direction(g, mode === :out ? :in : mode === :in ? :out : :all, costs)
    ws = SweepSpace(nnodes(g))
    costs === nothing ? bfs_sigma!(ws, d, s) : dijkstra_sigma!(ws, d, s)
    dist(v) = costs === nothing ? (ws.dist[v] < 0 ? Inf : Float64(ws.dist[v])) : ws.distf[v]
    isfinite(dist(t)) || return similar(g.keys, 0)
    out = [t]
    v = t
    while v != s
        for k in dirrange(back, v)
            p = Int(back.nbr[k])
            c = costs === nothing ? 1.0 : dirweight(back, k)
            if isfinite(dist(p)) && pathequal(dist(p) + c, dist(v)) && dist(p) < dist(v)
                v = p
                break
            end
        end
        push!(out, v)
    end
    g.keys[reverse!(out)]
end

"The memory a dense result may take before a function stops and says so; 1 GiB by default."
const MEMORY_BUDGET = Ref(1 << 30)

function check_budget(bytes::Real, what::String, suggestion::String, budget)
    limit = budget === nothing ? MEMORY_BUDGET[] : budget
    bytes <= limit && return
    throw(TiesError("$what would take $(format_bytes(bytes)), more than the budget of $(format_bytes(limit)). " *
                    suggestion * " Pass `budget = …` in bytes, or set `Ties.MEMORY_BUDGET[]`, to allow it."))
end

format_bytes(b) = b >= 2^30 ? Printf.@sprintf("%.1f GiB", b / 2^30) : b >= 2^20 ? Printf.@sprintf("%.1f MiB", b / 2^20) : "$(round(Int, b)) bytes"

"""
    distances(g, sources = all; mode = :out, cost, budget)

The distances from each source to every node, as a matrix with a row per
source, in node order; `Inf` where a node cannot be reached. A matrix of all
pairs takes 8n² bytes, so the size is checked against a memory budget first
(`Ties.MEMORY_BUDGET[]`, 1 GiB by default).
"""
function distances(g::Network, sources = nothing; mode::Symbol = :out, cost = nothing, budget = nothing)
    n = nnodes(g)
    src = sources === nothing ? collect(1:n) : [nodeid(g, k) for k in sources]
    check_budget(8.0 * length(src) * n, "a matrix of $(thousands(length(src))) × $(thousands(n)) distances",
                 "Ask for fewer sources: `distances(g, keys)`.", budget)
    costs = tie_costs(g, cost)
    d = path_direction(g, checkmode(mode), costs)
    D = fill(Inf, length(src), n)
    C = max(1, min(length(src), nchunks(length(src) * (length(d.nbr) + n) ÷ max(n, 1))))
    ranges = evenranges(length(src), C)
    pool = workspace_pool(() -> SweepSpace(n), C)
    foreach_chunk(C) do c
        with_workspace(pool) do ws
            for i in ranges[c]
                s = src[i]
                cnt = costs === nothing ? bfs_sigma!(ws, d, s) : dijkstra_sigma!(ws, d, s)
                for j in 1:cnt
                    v = ws.order[j]
                    D[i, v] = costs === nothing ? ws.dist[v] : ws.distf[v]
                end
                reset!(ws, cnt)
            end
        end
    end
    D
end

"""
    reach(g, node; steps = Inf, mode = :out)

The keys of the nodes within `steps` of `node`, the node itself left out.
`steps` is any number: 2.5 reaches as far as 2 does.
"""
function reach(g::Network, node; steps = typemax(Int), mode::Symbol = :out)
    s = nodeid(g, node)
    steps isa Real && !isnan(steps) || throw(TiesError("`steps` is a number of steps, `Inf` for no limit; got $(repr(steps))"))
    lv = bfs_levels(g, s, checkmode(mode); maxlevel = steps >= typemax(Int) ? typemax(Int) : floor(Int, steps))
    g.keys[[v for v in 1:nnodes(g) if lv[v] > 0]]
end

"""
    diameter(g; mode = :out, cost)

The longest shortest path between two nodes that are joined at all, as
igraph's `diameter(unconnected = TRUE)`.
"""
function diameter(g::Network; mode::Symbol = :out, cost = nothing)
    r = all_sources(g, mode, cost)
    isempty(r.ecc) ? 0.0 : (cost === nothing ? Int(maximum(r.ecc)) : maximum(r.ecc))
end

"""
    meandistance(g; mode = :out, cost)

The mean length of the shortest paths between pairs of nodes joined at all.
"""
function meandistance(g::Network; mode::Symbol = :out, cost = nothing)
    r = all_sources(g, mode, cost)
    sum(r.total) / sum(r.reached)
end

function all_sources(g::Network, mode::Symbol, cost)
    costs = tie_costs(g, cost)
    d = path_direction(g, g.directed ? checkmode(mode) : :out, costs)
    n = nnodes(g)
    costs === nothing ? msbfs(d, n, collect(1:n)) : brandes(d, n, SweepWants(false, false, true, false, true), true)
end

# ---- direction-optimising search from one node ----

"""
Each node's number of steps from `s` (-1 if not reached), by breadth-first
search that switches to working from the unvisited nodes when the frontier
grows large and back when it shrinks (Beamer et al. 2012). Stops after the
level that reaches `target`, or after `maxlevel` levels.
"""
function bfs_levels(g::Network, s::Int, mode::Symbol; target::Int = 0, maxlevel::Int = typemax(Int))
    n = nnodes(g)
    fwd = path_direction(g, mode, nothing)
    bwd = path_direction(g, mode === :out ? :in : mode === :in ? :out : :all, nothing)
    m = length(fwd.nbr)
    level = fill(Int32(-1), n)
    level[s] = 0
    frontier = Int32[s]
    infront = falses(0)
    depth = 0
    unexplored = m
    big = threaded(m + n)
    while !isempty(frontier) && depth < maxlevel
        (target > 0 && level[target] >= 0) && break
        depth += 1
        fe = sum(Int(fwd.ptr[v+1] - fwd.ptr[v]) for v in frontier)
        unexplored -= fe
        if big && fe > unexplored ÷ 14
            frontier = bottom_up!(level, bwd, frontier, depth, n)
        else
            frontier = top_down!(level, fwd, frontier, depth, big)
        end
    end
    level
end

function top_down!(level::Vector{Int32}, d::Dir, frontier::Vector{Int32}, depth::Int, big::Bool)
    if !big || length(frontier) < 256
        next = Int32[]
        @inbounds for v in frontier, k in dirrange(d, v)
            w = d.nbr[k]
            if level[w] < 0
                level[w] = depth
                push!(next, w)
            end
        end
        return next
    end
    C = clamp(length(frontier) ÷ 128, 2, 64)
    ranges = evenranges(length(frontier), C)
    parts = [Int32[] for _ in 1:C]
    foreach_chunk(C) do c
        out = parts[c]
        @inbounds for i in ranges[c], k in dirrange(d, frontier[i])
            w = d.nbr[k]
            atomic_load(level, w) < 0 && atomic_cas!(level, Int(w), Int32(-1), Int32(depth)) && push!(out, w)
        end
    end
    reduce(vcat, parts)
end

function bottom_up!(level::Vector{Int32}, d::Dir, frontier::Vector{Int32}, depth::Int, n::Int)
    ranges = balanced(d.ptr, nchunks(length(d.nbr) + n))
    parts = [Int32[] for _ in ranges]
    foreach_chunk(length(ranges)) do c
        out = parts[c]
        @inbounds for w in ranges[c]
            level[w] >= 0 && continue
            for k in dirrange(d, w)
                if level[d.nbr[k]] == depth - 1
                    push!(out, w)
                    break
                end
            end
        end
    end
    next = reduce(vcat, parts)
    @inbounds for w in next
        level[w] = depth
    end
    next
end
