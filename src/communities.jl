# Communities: groups of nodes with more ties among them than chance gives.
#
# Leiden (the default), Louvain and label propagation work on a graph of their
# own that can be aggregated: one node per community, the ties between
# communities summed. Modularity and the constant Potts model are the two
# objectives. The methods visit nodes in a random order, fixed by `seed`; they
# run on one thread, so the answer never depends on the number of threads.
#
# Throughout, a graph is its adjacency matrix A. An undirected tie appears in
# A twice, A[i,j] and A[j,i], and an undirected self-tie counts twice on the
# diagonal, as in igraph's modularity. The gain from putting node i into
# community C is then (A[i,C] + A[C,i]) less the objective's penalty, in units
# of weight; for an undirected graph it is twice the textbook gain.

"""
A weighted graph for community detection. The neighbours of a node never
include itself: a node's self-weight, A[i,i], is kept apart. In an undirected
graph the ties in are the ties out.
"""
struct CGraph
    directed::Bool
    ptr::Vector{Int}
    nbr::Vector{Int32}
    w::Vector{Float64}
    iptr::Vector{Int}
    inbr::Vector{Int32}
    iw::Vector{Float64}
    self::Vector{Float64}
    kout::Vector{Float64}           # row sums of A, self-weight included
    kin::Vector{Float64}            # column sums
    size::Vector{Float64}           # nodes of the original graph each node stands for
    total::Float64                  # the sum of A
end
nv(c::CGraph) = length(c.ptr) - 1

function cgraph(g::Network, weighted::Bool)
    n = nnodes(g)
    wts = weighted ? g.outw : nothing
    wts !== nothing && any(x -> x < 0, wts) &&
        throw(TiesError("communities need weights of 0 or more; the network has negative weights (pass `weights = false` to ignore them)"))
    ptr = Vector{Int}(undef, n + 1)
    ptr[1] = 1
    nbr = Int32[]
    w = Float64[]
    sizehint!(nbr, length(g.outnbr))
    sizehint!(w, length(g.outnbr))
    self = zeros(n)
    @inbounds for v in 1:n
        for k in outrange(g, v)
            u = Int(g.outnbr[k])
            x = Float64(tieweight(wts, k))
            if u == v
                self[v] += g.directed ? x : 2x
            else
                push!(nbr, Int32(u))
                push!(w, x)
            end
        end
        ptr[v+1] = length(nbr) + 1
    end
    cgraph_from(g.directed, ptr, nbr, w, self, ones(n))
end

function cgraph_from(directed::Bool, ptr::Vector{Int}, nbr::Vector{Int32}, w::Vector{Float64}, self::Vector{Float64}, size::Vector{Float64})
    n = length(ptr) - 1
    iptr, inbr, iw = directed ? transpose_csr(ptr, nbr, w, n) : (ptr, nbr, w)
    kout = copy(self)
    kin = copy(self)
    @inbounds for v in 1:n, k in ptr[v]:ptr[v+1]-1
        kout[v] += w[k]
        kin[nbr[k]] += w[k]
    end
    total = 0.0
    for x in kout
        total += x
    end
    CGraph(directed, ptr, nbr, w, iptr, inbr, iw, self, kout, kin, size, total)
end

"The transpose of a weighted CSR graph, each node's ties in the order of their sources."
function transpose_csr(ptr::Vector{Int}, nbr::Vector{Int32}, w::Vector{Float64}, n::Int)
    cnt = zeros(Int, n + 1)
    @inbounds for u in nbr
        cnt[u+1] += 1
    end
    iptr = Vector{Int}(undef, n + 1)
    iptr[1] = 1
    @inbounds for v in 1:n
        iptr[v+1] = iptr[v] + cnt[v+1]
    end
    fill_at = iptr[1:n]
    inbr = Vector{Int32}(undef, length(nbr))
    iw = Vector{Float64}(undef, length(nbr))
    @inbounds for v in 1:n, k in ptr[v]:ptr[v+1]-1
        u = nbr[k]
        p = fill_at[u]
        inbr[p] = Int32(v)
        iw[p] = w[k]
        fill_at[u] = p + 1
    end
    iptr, inbr, iw
end

# ---- the objectives ----

"""
What the objective expects between a node (or group) with row sum `ko`, column
sum `ki` and size `s`, and a community with totals `Ko`, `Ki` and `S`, both
ways: under modularity what chance gives, under the constant Potts model the
resolution for each pair of nodes.
"""
@inline penalty(cpm::Bool, γ::Float64, total::Float64, ko, ki, s, Ko, Ki, S) =
    cpm ? 2γ * s * S : γ * (ko * Ki + ki * Ko) / total

"Modularity of `labels` (1 to K) on `c`, with resolution γ, as igraph computes it."
function modularity_of(c::CGraph, labels::AbstractVector{<:Integer}, γ::Float64)
    c.total > 0 || return NaN
    K = maximum(labels; init = 0)
    inside = zeros(K)
    Ko = zeros(K)
    Ki = zeros(K)
    @inbounds for v in 1:nv(c)
        l = labels[v]
        Ko[l] += c.kout[v]
        Ki[l] += c.kin[v]
        inside[l] += c.self[v]
        for k in c.ptr[v]:c.ptr[v+1]-1
            labels[c.nbr[k]] == l && (inside[l] += c.w[k])
        end
    end
    q = 0.0
    for l in 1:K
        q += inside[l] - γ * Ko[l] * Ki[l] / c.total
    end
    q / c.total
end

"""
    modularity(g, groups; resolution = 1, weights = true)

Newman's modularity of a division of the nodes into groups: the share of the
ties that fall within groups, less the share expected if ties were placed at
random with each node keeping its degree. `groups` is a [`Partition`](@ref), a
node attribute's name or a vector in node order. A directed network uses the
directed form (Leicht and Newman 2008), in which a tie from i to j is expected
in proportion to i's degree out times j's degree in. A `resolution` above 1
favours smaller groups. Weights count unless `weights = false`.
"""
function modularity(g::Network, groups; resolution::Real = 1, weights::Bool = true)
    codes = group_codes(g, groups isa Symbol ? groups : collect(groups))
    modularity_of(cgraph(g, weights && isweighted(g)), codes, Float64(resolution))
end

# ---- moving nodes ----

"The state of a partition of a `CGraph`: each node's community and each community's totals."
struct Communities
    comm::Vector{Int}
    Kout::Vector{Float64}
    Kin::Vector{Float64}
    S::Vector{Float64}
    count::Vector{Int}
    free::Vector{Int}           # labels of empty communities
end

function Communities(c::CGraph, comm::Vector{Int})
    n = nv(c)
    Kout = zeros(n)
    Kin = zeros(n)
    S = zeros(n)
    count = zeros(Int, n)
    @inbounds for v in 1:n
        l = comm[v]
        Kout[l] += c.kout[v]
        Kin[l] += c.kin[v]
        S[l] += c.size[v]
        count[l] += 1
    end
    free = Int[l for l in n:-1:1 if count[l] == 0]
    Communities(comm, Kout, Kin, S, count, free)
end

"Links of one node to each community, gathered without clearing an array of n each time."
struct Gather
    acc::Vector{Float64}
    seen::Vector{Bool}
    touched::Vector{Int}
end
Gather(n::Int) = Gather(zeros(n), falses(n), Int[])

@inline function add!(ga::Gather, l::Integer, x::Float64)
    @inbounds if !ga.seen[l]
        ga.seen[l] = true
        push!(ga.touched, l)
    end
    @inbounds ga.acc[l] += x
end

function clear!(ga::Gather)
    @inbounds for l in ga.touched
        ga.acc[l] = 0.0
        ga.seen[l] = false
    end
    empty!(ga.touched)
end

"A[i,C] + A[C,i] for each community C next to i, by the labels in `lab`."
function gather_links!(ga::Gather, c::CGraph, i::Int, lab::Vector{Int})
    if c.directed
        @inbounds for k in c.ptr[i]:c.ptr[i+1]-1
            add!(ga, lab[c.nbr[k]], c.w[k])
        end
        @inbounds for k in c.iptr[i]:c.iptr[i+1]-1
            add!(ga, lab[c.inbr[k]], c.iw[k])
        end
    else
        @inbounds for k in c.ptr[i]:c.ptr[i+1]-1
            add!(ga, lab[c.nbr[k]], 2 * c.w[k])
        end
    end
    ga
end

"""
Moves node i to the community that gains the objective most, an empty one
included; it stays where it is unless another is better by more than
rounding. Whether it moved.
"""
function move_node!(st::Communities, c::CGraph, i::Int, γ::Float64, cpm::Bool, ga::Gather)
    gather_links!(ga, c, i, st.comm)
    own = st.comm[i]
    ko, ki, s = c.kout[i], c.kin[i], c.size[i]
    @inbounds begin
        st.Kout[own] -= ko
        st.Kin[own] -= ki
        st.S[own] -= s
        st.count[own] -= 1
    end
    tol = 1e-12 * (ko + ki + s)
    best = own
    bestgain = @inbounds ga.acc[own] - penalty(cpm, γ, c.total, ko, ki, s, st.Kout[own], st.Kin[own], st.S[own])
    @inbounds for l in ga.touched
        l == own && continue
        gl = ga.acc[l] - penalty(cpm, γ, c.total, ko, ki, s, st.Kout[l], st.Kin[l], st.S[l])
        if gl > bestgain + tol
            best, bestgain = l, gl
        end
    end
    # an empty community gains nothing and costs nothing
    if @inbounds(st.count[own]) > 0 && 0.0 > bestgain + tol
        best = pop!(st.free)
    end
    clear!(ga)
    @inbounds begin
        st.count[own] == 0 && best != own && push!(st.free, own)
        st.comm[i] = best
        st.Kout[best] += ko
        st.Kin[best] += ki
        st.S[best] += s
        st.count[best] += 1
    end
    best != own
end

"Louvain's local moving: sweeps over the nodes in one random order until a sweep moves none."
function sweep_moves!(st::Communities, c::CGraph, γ::Float64, cpm::Bool, rng, ga::Gather)
    order = Random.randperm(rng, nv(c))
    moved_any = false
    while true
        moved = false
        for i in order
            move_node!(st, c, i, γ, cpm, ga) && (moved = true)
        end
        moved || break
        moved_any = true
    end
    moved_any
end

"""
Leiden's fast local moving: a queue of nodes in random order; when a node
moves, its neighbours outside its new community join the queue.
"""
function queue_moves!(st::Communities, c::CGraph, γ::Float64, cpm::Bool, rng, ga::Gather)
    n = nv(c)
    queue = Random.randperm(rng, n)
    inqueue = trues(n)
    head = 1
    len = n
    moved_any = false
    while len > 0
        i = queue[head]
        head = head == n ? 1 : head + 1
        len -= 1
        inqueue[i] = false
        move_node!(st, c, i, γ, cpm, ga) || continue
        moved_any = true
        new = st.comm[i]
        for (p, nb) in ((c.ptr, c.nbr), (c.iptr, c.inbr))
            @inbounds for k in p[i]:p[i+1]-1
                j = Int(nb[k])
                if !inqueue[j] && st.comm[j] != new
                    inqueue[j] = true
                    tail = head + len
                    tail > n && (tail -= n)
                    queue[tail] = j
                    len += 1
                end
            end
            c.directed || break
        end
    end
    moved_any
end

"""
Leiden's refinement (Traag, Waltman and van Eck 2019, algorithm A.2). Within
each community, nodes start alone; a node still alone and well connected to
the rest of its community joins a well-connected group of the same community
that it does not make worse, chosen at random with odds exp(gain / θ). The
groups are always connected, which is what Louvain fails to guarantee.
"""
function refine(c::CGraph, st::Communities, γ::Float64, cpm::Bool, θ::Float64, rng, ga::Gather)
    n = nv(c)
    comm = st.comm
    ref = collect(1:n)
    rKout = copy(c.kout)
    rKin = copy(c.kin)
    rS = copy(c.size)
    rcount = ones(Int, n)
    # links between each group and the rest of its community, both ways
    ext = zeros(n)
    @inbounds for v in 1:n
        cv = comm[v]
        for k in c.ptr[v]:c.ptr[v+1]-1
            comm[c.nbr[k]] == cv && (ext[v] += c.w[k])
        end
        for k in c.iptr[v]:c.iptr[v+1]-1
            comm[c.inbr[k]] == cv && (ext[v] += c.iw[k])
        end
    end
    scale = cpm ? (c.directed ? 1.0 : 0.5) : 1 / c.total       # gains in the objective's own units, for θ
    cand = Int[]
    gains = Float64[]
    @inbounds for v in Random.randperm(rng, n)
        rcount[ref[v]] == 1 || continue                  # v has been joined or has moved
        C = comm[v]
        ko, ki, s = c.kout[v], c.kin[v], c.size[v]
        ext[v] >= penalty(cpm, γ, c.total, ko, ki, s, st.Kout[C] - ko, st.Kin[C] - ki, st.S[C] - s) || continue
        # links from v to the groups of its community
        if c.directed
            for k in c.ptr[v]:c.ptr[v+1]-1
                u = c.nbr[k]
                comm[u] == C && add!(ga, ref[u], c.w[k])
            end
            for k in c.iptr[v]:c.iptr[v+1]-1
                u = c.inbr[k]
                comm[u] == C && add!(ga, ref[u], c.iw[k])
            end
        else
            for k in c.ptr[v]:c.ptr[v+1]-1
                u = c.nbr[k]
                comm[u] == C && add!(ga, ref[u], 2 * c.w[k])
            end
        end
        own = ref[v]
        empty!(cand)
        empty!(gains)
        push!(cand, own)
        push!(gains, 0.0)
        for R in ga.touched
            R == own && continue
            well = ext[R] >= penalty(cpm, γ, c.total, rKout[R], rKin[R], rS[R], st.Kout[C] - rKout[R], st.Kin[C] - rKin[R], st.S[C] - rS[R])
            well || continue
            gR = ga.acc[R] - penalty(cpm, γ, c.total, ko, ki, s, rKout[R], rKin[R], rS[R])
            gR >= 0 || continue
            push!(cand, R)
            push!(gains, gR * scale)
        end
        chosen = own
        if length(cand) > 1
            top = maximum(gains)
            total = 0.0
            for j in eachindex(gains)
                gains[j] = exp((gains[j] - top) / θ)
                total += gains[j]
            end
            r = rand(rng) * total
            chosen = cand[end]
            acc = 0.0
            for j in eachindex(gains)
                acc += gains[j]
                if r < acc
                    chosen = cand[j]
                    break
                end
            end
        end
        if chosen != own
            ext[chosen] = ext[chosen] + ext[own] - 2 * ga.acc[chosen]
            rKout[chosen] += ko
            rKin[chosen] += ki
            rS[chosen] += s
            rcount[chosen] += 1
            rcount[own] = 0
            ref[v] = chosen
        end
        clear!(ga)
    end
    ref
end

"Labels renumbered 1 to K in order of first node, and K."
function relabel(labels::Vector{Int})
    newid = zeros(Int, max(length(labels), maximum(labels; init = 0)))
    out = similar(labels)
    K = 0
    @inbounds for (v, l) in enumerate(labels)
        if newid[l] == 0
            K += 1
            newid[l] = K
        end
        out[v] = newid[l]
    end
    out, K
end

"One node per group of `labels` (1 to K), ties between groups summed, ties within them on the diagonal."
function aggregate(c::CGraph, labels::Vector{Int}, K::Int)
    n = nv(c)
    # members of each group, by a counting sort
    start = zeros(Int, K + 1)
    @inbounds for l in labels
        start[l+1] += 1
    end
    start[1] = 1
    for l in 1:K
        start[l+1] += start[l]
    end
    members = Vector{Int}(undef, n)
    at = start[1:K]
    @inbounds for v in 1:n
        l = labels[v]
        members[at[l]] = v
        at[l] += 1
    end
    self = zeros(K)
    size = zeros(K)
    ptr = Vector{Int}(undef, K + 1)
    ptr[1] = 1
    nbr = Int32[]
    w = Float64[]
    ga = Gather(K)
    @inbounds for a in 1:K
        for p in start[a]:start[a+1]-1
            v = members[p]
            self[a] += c.self[v]
            size[a] += c.size[v]
            for k in c.ptr[v]:c.ptr[v+1]-1
                b = labels[c.nbr[k]]
                b == a ? (self[a] += c.w[k]) : add!(ga, b, c.w[k])
            end
        end
        for b in ga.touched
            push!(nbr, Int32(b))
            push!(w, ga.acc[b])
        end
        clear!(ga)
        ptr[a+1] = length(nbr) + 1
    end
    cgraph_from(c.directed, ptr, nbr, w, self, size)
end

"""
The objective Leiden and Louvain raise, as a share of the graph's total
weight: modularity with resolution γ, or, for the constant Potts model, the
ties within groups less γ for every pair of a group's nodes. `labels` run from
1 to K.
"""
function objective_of(c::CGraph, labels::AbstractVector{<:Integer}, γ::Float64, cpm::Bool)
    cpm || return modularity_of(c, labels, γ)
    c.total > 0 || return NaN
    K = maximum(labels; init = 0)
    inside = zeros(K)
    S = zeros(K)
    @inbounds for v in 1:nv(c)
        l = labels[v]
        S[l] += c.size[v]
        inside[l] += c.self[v]
        for k in c.ptr[v]:c.ptr[v+1]-1
            labels[c.nbr[k]] == l && (inside[l] += c.w[k])
        end
    end
    q = 0.0
    for l in 1:K
        q += inside[l] - γ * S[l]^2
    end
    q / c.total
end

"""
Passes of Leiden (or Louvain) on `membership` until one moves no node; or,
from the second pass on, one raises the objective by no more than `tol` (0 for
never); or `maxpasses` have run (0 for the cap, `PASS_CAP`). Two passes at
least, as igraph runs: the first works from single nodes and its gain says
little about the next. Returns the passes run and how they ended, for the note.
"""
function improve!(membership::Vector{Int}, c::CGraph, γ::Float64, cpm::Bool, θ::Float64, refined::Bool, rng, maxpasses::Int, tol::Float64)
    cap = maxpasses == 0 ? PASS_CAP[] : maxpasses
    before = objective_of(c, membership, γ, cpm)
    passes = 0
    while true
        passes += 1
        leiden_pass!(membership, c, γ, cpm, θ, refined, rng) || return passes, "until a pass moved no node"
        after = objective_of(c, relabel(membership)[1], γ, cpm)
        gain = after - before
        before = after
        if tol > 0 && passes >= 2 && gain <= tol
            return passes, "until a pass raised the objective by no more than tol = $(sprintf_g(tol)): the last raised it by $(sprintf_g(gain))"
        end
        passes >= cap || continue
        maxpasses == 0 || return passes, "iterations = $maxpasses"
        return passes, "stopped at the cap of $cap passes, the last of which still " *
                       (tol > 0 ? "raised the objective by more than tol = $(sprintf_g(tol))" : "moved nodes")
    end
end

"""
One pass of Leiden (or of Louvain, with `refined = false`) from the partition
`membership` of the original graph, which it updates. Whether any node moved.
"""
function leiden_pass!(membership::Vector{Int}, c0::CGraph, γ::Float64, cpm::Bool, θ::Float64, refined::Bool, rng)
    c = c0
    node_of = collect(1:nv(c0))                 # each original node's node in the current graph
    comm, _ = relabel(membership)
    moved_any = false
    while true
        st = Communities(c, comm)
        ga = Gather(nv(c))
        moved = refined ? queue_moves!(st, c, γ, cpm, rng, ga) : sweep_moves!(st, c, γ, cpm, rng, ga)
        moved_any |= moved
        comm, K = relabel(st.comm)
        K == nv(c) && break                       # every community a single node: nothing to aggregate
        !moved && !refined && break               # Louvain stops at the first level where nothing moves
        groups, Kr = if refined
            relabel(refine(c, Communities(c, comm), γ, cpm, θ, rng, ga))
        else
            comm, K
        end
        # a refinement that merged nothing would aggregate to the same graph; use the communities instead
        if Kr == nv(c)
            groups, Kr = comm, K
        end
        # each group lies within one community, which the aggregate graph starts from
        newcomm = zeros(Int, Kr)
        for v in 1:nv(c)
            newcomm[groups[v]] = comm[v]
        end
        c = aggregate(c, groups, Kr)
        for i in eachindex(node_of)
            node_of[i] = groups[node_of[i]]
        end
        comm = newcomm
    end
    for i in eachindex(membership)
        membership[i] = comm[node_of[i]]
    end
    moved_any
end

"Label propagation (Raghavan, Albert and Kumara 2007), each node keeping its label while it is among the most common."
function label_propagation(c::CGraph, rng, maxrounds::Int)
    n = nv(c)
    lab = collect(1:n)
    ga = Gather(n)
    best = Int[]
    rounds = 0
    converged = false
    while rounds < maxrounds
        rounds += 1
        changed = false
        for i in Random.randperm(rng, n)
            gather_links!(ga, c, i, lab)
            if !isempty(ga.touched)
                top = maximum(l -> ga.acc[l], ga.touched)
                tol = 1e-12 * top
                if !(ga.seen[lab[i]] && ga.acc[lab[i]] >= top - tol)
                    empty!(best)
                    for l in ga.touched
                        ga.acc[l] >= top - tol && push!(best, l)
                    end
                    lab[i] = best[rand(rng, 1:length(best))]
                    changed = true
                end
            end
            clear!(ga)
        end
        if !changed
            converged = true
            break
        end
    end
    lab, rounds, converged
end

# ---- the measure ----

"""
    communities(g; method = :leiden, objective = :modularity, resolution = 1, seed = 1, weights = true, tol = 0.001)

Groups of nodes tied more among themselves than to others, as a
[`Partition`](@ref). Every method visits nodes in a random order that `seed`
fixes, so a call gives the same groups twice and on any number of threads.

- `method = :leiden` (Traag, Waltman and van Eck 2019): moves nodes between
  groups while the objective improves, refines each group into well-connected
  parts, merges them into single nodes, and repeats, pass after pass, while a
  pass still gains. Every group is connected.
- `:louvain` (Blondel et al. 2008): the same without the refinement. A group
  can come out in pieces.
- `:labels`: label propagation (Raghavan, Albert and Kumara 2007). Fast, with no
  objective; each node ends with the label most common among its neighbours.
- `:infomap` (Rosvall and Bergstrom 2008): the modules that describe a random
  walk most briefly, by the map equation; `iterations` trials (10), the
  shortest kept. Flow follows the ties of an undirected network by degree; a
  directed network's walker jumps to a random node with probability
  `teleport` (0.15), and `teleport = 0.15` on an undirected network gives
  igraph's flow, which teleports on every network.
- `:girvannewman` (Girvan and Newman 2002): remove the tie of highest
  betweenness until the network falls apart, and keep the division of highest
  modularity. Slow, O(m²n): for networks of a few hundred nodes.

`objective = :modularity` (the default) or `:cpm`, the constant Potts model,
under which a group's ties must exceed `resolution` times its pairs of nodes;
`:cpm` needs a `resolution`, such as the network's density. Under modularity,
a resolution above 1 gives smaller groups. A directed network uses directed
modularity. `randomness` is the refinement's θ (0.01).

Leiden and Louvain repeat their pass over the network. By default they stop
when a pass moves no node or, from the second pass on, raises the objective by
no more than `tol` (0.001 of the network's total weight, a modularity of
0.001), and in any case after 100 passes; the notes say which. On a network
with weak groups a pass can go on finding gains in the fourth decimal for a
hundred passes. `tol = 0` goes on until a pass moves no node. `iterations`
sets the number of passes instead, fewer if one moves no node.
"""
@measure communities (:method, :objective, :resolution, :seed, :weights, :iterations, :randomness, :teleport, :tol)

"The passes after which Leiden and Louvain stop whatever the last one gained; the tests lower it."
const PASS_CAP = Ref(100)

defaultname(::Measure{:communities}) = :community

function compute(m::Measure{:communities}, g::Network)
    method = opt(m, :method, :leiden)
    method in (:leiden, :louvain, :labels, :infomap, :girvannewman) ||
        throw(TiesError("`method` is :leiden, :louvain, :labels, :infomap or :girvannewman; got $(repr(method))" * suggest(method, (:leiden, :louvain, :labels, :infomap, :girvannewman))))
    method === :infomap && return infomap_partition(m, g)
    method === :girvannewman && return girvan_newman_partition(m, g)
    objective = opt(m, :objective, :modularity)
    objective in (:modularity, :cpm) || throw(TiesError("`objective` is :modularity or :cpm; got $(repr(objective))"))
    cpm = objective === :cpm
    cpm && !haskey(m.opts, :resolution) &&
        throw(TiesError("`objective = :cpm` needs a `resolution`: the density a group's ties must exceed, such as the network's, $(Printf.@sprintf("%.4g", density(g)))"))
    γ = Float64(opt(m, :resolution, 1.0))
    γ >= 0 || throw(TiesError("`resolution` is 0 or more; got $γ"))
    seed = opt(m, :seed, 1)
    θ = Float64(opt(m, :randomness, 0.01))
    θ > 0 || throw(TiesError("`randomness` is above 0; got $θ"))
    weighted = opt(m, :weights, true) && isweighted(g)
    maxpasses = Int(opt(m, :iterations, 0))
    maxpasses >= 0 || throw(TiesError("`iterations` is 0 (until a pass gains too little) or more; got $maxpasses"))
    # with a number of passes asked for, no pass is cut short for gaining little unless `tol` is given too
    tol = Float64(opt(m, :tol, maxpasses == 0 ? 1e-3 : 0.0))
    tol >= 0 || throw(TiesError("`tol` is 0 (until a pass moves no node) or more; got $tol"))
    c = cgraph(g, weighted)
    n = nv(c)
    rng = Random.Xoshiro(seed)
    notes = Note[]
    if method === :labels
        lab, rounds, converged = label_propagation(c, rng, maxpasses == 0 ? 1000 : maxpasses)
        push!(notes, note("rounds", rounds, "labels-rounds", converged ? "until no label changed" : "stopped at the cap before every label settled"))
        g.directed && push!(notes, note("direction", "ignored", "labels-direction", "labels spread along ties both ways"))
        membership = lab
    else
        membership = collect(1:n)
        passes, ended = improve!(membership, c, γ, cpm, θ, method === :leiden, rng, maxpasses, tol)
        push!(notes, note("passes", passes, "communities-passes", ended))
        push!(notes, note("objective", cpm ? "constant Potts model, resolution $(γ)" : γ == 1 ? "modularity" : "modularity, resolution $(γ)", "communities-objective",
                          g.directed && !cpm ? "directed modularity (Leicht and Newman 2008)" : ""))
    end
    groups, sz = renumber(membership, max(n, 1))
    push!(notes, note("modularity", Printf.@sprintf("%.6f", modularity_of(c, groups, 1.0)), "communities-modularity", "of the groups found, at resolution 1"))
    weighted || !isweighted(g) || push!(notes, note("weights", "ignored", "communities-weights", "weights = false"))
    push!(notes, note("seed", seed, "communities-seed", "fixes the order in which nodes are visited"))
    Partition(groups, sz, defaultname(m), notes, g.keys)
end

# ---- comparing partitions ----

"""
    compare(p, q; index = :nmi)

How alike two partitions of the same nodes are. `p` and `q` are
[`Partition`](@ref)s or vectors of group labels in the same node order.

- `:nmi`: normalised mutual information, 2I(p, q) / (H(p) + H(q)) (Danon et
  al. 2005): 1 for the same partition, 0 for independent ones.
- `:vi`: variation of information, H(p) + H(q) − 2I(p, q), in nats (Meilă 2003):
  0 for the same partition.
- `:rand`: the share of pairs of nodes that the two put together or apart alike.
- `:adjustedrand`: the Rand index corrected for chance (Hubert and Arabie 1985).
- `:splitjoin`: van Dongen's split-join distance, the nodes that must move to
  turn each partition into the other, summed both ways.
"""
function compare(p::AbstractVector, q::AbstractVector; index::Symbol = :nmi)
    length(p) == length(q) || throw(TiesError("the partitions have $(length(p)) and $(length(q)) nodes"))
    index in (:nmi, :vi, :rand, :adjustedrand, :splitjoin) ||
        throw(TiesError("`index` is :nmi, :vi, :rand, :adjustedrand or :splitjoin; got $(repr(index))" * suggest(index, (:nmi, :vi, :rand, :adjustedrand, :splitjoin))))
    any(ismissing, p) || any(ismissing, q) ? throw(TiesError("the partitions have missing values")) : nothing
    a, _ = relabel(codes_of(p))
    b, _ = relabel(codes_of(q))
    n = length(a)
    n == 0 && return NaN
    table = Dict{Tuple{Int,Int},Int}()
    for i in 1:n
        k = (a[i], b[i])
        table[k] = get(table, k, 0) + 1
    end
    ra = counts_of(a)
    rb = counts_of(b)
    if index === :nmi || index === :vi
        ha = entropy_counts(ra, n)
        hb = entropy_counts(rb, n)
        mi = 0.0
        for ((i, j), nij) in sort!(collect(table))
            mi += nij / n * log(nij * n / (ra[i] * rb[j]))
        end
        index === :vi && return max(ha + hb - 2mi, 0.0)
        return ha + hb == 0 ? 1.0 : 2mi / (ha + hb)
    elseif index === :splitjoin
        besta = zeros(Int, length(ra))
        bestb = zeros(Int, length(rb))
        for ((i, j), nij) in table
            besta[i] = max(besta[i], nij)
            bestb[j] = max(bestb[j], nij)
        end
        return (n - sum(besta)) + (n - sum(bestb))
    end
    npairs(x) = x * (x - 1) / 2
    sij = sum(npairs(Float64(v)) for v in values(table))
    sa = sum(npairs(Float64(v)) for v in ra)
    sb = sum(npairs(Float64(v)) for v in rb)
    np = npairs(Float64(n))
    np == 0 && return 1.0
    index === :rand && return 1 + (2sij - sa - sb) / np
    expected = sa * sb / np
    top = (sa + sb) / 2 - expected
    top == 0 ? 1.0 : (sij - expected) / top
end

codes_of(p::Partition) = parent(p)
function codes_of(p::AbstractVector)
    d = Dict{Any,Int}()
    Int[get!(d, v, length(d) + 1) for v in p]
end

function counts_of(a::Vector{Int})
    out = zeros(Int, maximum(a; init = 0))
    for x in a
        out[x] += 1
    end
    out
end

function entropy_counts(r::Vector{Int}, n::Int)
    h = 0.0
    for x in r
        x > 0 && (h -= x / n * log(x / n))
    end
    h
end
