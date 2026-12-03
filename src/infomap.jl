# Infomap (Rosvall and Bergstrom 2008) and Girvan and Newman's (2002)
# division by removing the ties of highest betweenness.

# ---- the map equation ----

plogp(x::Float64) = x > 0 ? x * log2(x) : 0.0

"""
Flow for the map equation. Without teleportation (τ = 0, undirected networks
by default) a tie carries its weight over twice the total weight each way and
a node's flow is its share of twice the total, as in Rosvall and Bergstrom's
Infomap. With teleportation τ, flow is PageRank's with damping 1 − τ, and a
module's exit flow counts the walker's jumps out of it as well as its steps,
the recorded teleportation of Rosvall and Bergstrom (2008) that igraph uses
for every network. Self-ties carry flow that never leaves its node.
"""
struct FGraph
    ptr::Vector{Int}
    nbr::Vector{Int32}
    f::Vector{Float64}           # flow along each tie out
    iptr::Vector{Int}
    inbr::Vector{Int32}
    fin::Vector{Float64}         # flow along each tie in; the ties out when the flow is symmetric
    p::Vector{Float64}           # each node's flow
    d::Vector{Float64}           # flow of nodes with no ties out, which only jumps
    size::Vector{Float64}        # the share of the original nodes each node stands for
    out::Vector{Float64}         # flow from each node along ties to others
    τ::Float64
    symmetric::Bool
end
nv(c::FGraph) = length(c.ptr) - 1

function fgraph(g::Network, weighted::Bool; τ::Float64 = 0.0)
    c = cgraph(g, weighted)
    n = nv(c)
    if τ == 0
        g.directed && throw(TiesError("Infomap on a directed network needs teleportation, `teleport` above 0"))
        total = c.total - sum(c.self)
        f = c.w ./ total
        p = zeros(n)
        @inbounds for v in 1:n, k in c.ptr[v]:c.ptr[v+1]-1
            p[v] += f[k]
        end
        return FGraph(c.ptr, c.nbr, f, c.ptr, c.nbr, f, p, zeros(n), fill(1 / n, n), copy(p), 0.0, true)
    end
    # PageRank with damping 1 − τ; a node with no ties out (not even to itself) jumps
    selfw = g.directed ? c.self : c.self ./ 2          # an undirected self-tie counts twice in A
    sout = copy(selfw)
    for v in 1:n, k in c.ptr[v]:c.ptr[v+1]-1
        sout[v] += c.w[k]
    end
    dangling = sout .== 0
    x = fill(1 / n, n)
    y = similar(x)
    β = 1 - τ
    for _ in 1:10_000
        jump = τ
        for v in 1:n
            dangling[v] && (jump += β * x[v])
        end
        fill!(y, jump / n)
        @inbounds for v in 1:n
            dangling[v] && continue
            y[v] += β * x[v] * selfw[v] / sout[v]
            for k in c.ptr[v]:c.ptr[v+1]-1
                y[c.nbr[k]] += β * x[v] * c.w[k] / sout[v]
            end
        end
        change = sum(abs.(y .- x))
        x, y = y, x
        change < 1e-15 && break
    end
    f = similar(c.w)
    @inbounds for v in 1:n, k in c.ptr[v]:c.ptr[v+1]-1
        f[k] = β * x[v] * c.w[k] / sout[v]
    end
    iptr, inbr, fin = transpose_csr(c.ptr, c.nbr, f, n)         # flow is not symmetric, even on an undirected network
    out = zeros(n)
    d = zeros(n)
    @inbounds for v in 1:n
        dangling[v] && (d[v] = x[v])
        for k in c.ptr[v]:c.ptr[v+1]-1
            out[v] += f[k]
        end
    end
    FGraph(c.ptr, c.nbr, f, iptr, inbr, fin, x, d, fill(1 / n, n), out, τ, false)
end

"A module's exit flow: its jumps out, if the flow teleports, and its flow along ties out of it."
@inline module_exit(fg::FGraph, P, D, S, L) = fg.τ == 0 ? L : (fg.τ * P + (1 - fg.τ) * D) * (1 - S) + L

"The two-level map equation's codelength, in bits, of the modules `labels` (1 to K) of the original flow."
function codelength(fg::FGraph, labels::AbstractVector{<:Integer})
    K = maximum(labels; init = 0)
    L = zeros(K)
    P = zeros(K)
    D = zeros(K)
    S = zeros(K)
    @inbounds for v in 1:nv(fg)
        l = labels[v]
        P[l] += fg.p[v]
        D[l] += fg.d[v]
        S[l] += fg.size[v]
        for k in fg.ptr[v]:fg.ptr[v+1]-1
            labels[fg.nbr[k]] != l && (L[l] += fg.f[k])
        end
    end
    Q = [module_exit(fg, P[m], D[m], S[m], L[m]) for m in 1:K]
    nodeterm = 0.0
    for x in fg.p
        nodeterm += plogp(x)
    end
    map_terms(Q, P) - nodeterm
end

function map_terms(Q::Vector{Float64}, P::Vector{Float64})
    sq = 0.0
    tot = 0.0
    sqp = 0.0
    for m in eachindex(Q)
        tot += Q[m]
        sq += plogp(Q[m])
        sqp += plogp(Q[m] + P[m])
    end
    plogp(tot) - 2sq + sqp
end

"Modules of an `FGraph` being optimised: their flows and exits, and the codelength's running sums."
mutable struct MapState
    comm::Vector{Int}
    P::Vector{Float64}
    D::Vector{Float64}
    S::Vector{Float64}
    L::Vector{Float64}           # flow along ties out of the module
    Q::Vector{Float64}           # exit flow
    count::Vector{Int}
    free::Vector{Int}
    tot::Float64                 # Σ Q
    sq::Float64                  # Σ plogp(Q)
    sqp::Float64                 # Σ plogp(Q + P)
end

function MapState(fg::FGraph, comm::Vector{Int})
    n = nv(fg)
    P, D, S, L, Q = zeros(n), zeros(n), zeros(n), zeros(n), zeros(n)
    cnt = zeros(Int, n)
    @inbounds for v in 1:n
        l = comm[v]
        P[l] += fg.p[v]
        D[l] += fg.d[v]
        S[l] += fg.size[v]
        cnt[l] += 1
        for k in fg.ptr[v]:fg.ptr[v+1]-1
            comm[fg.nbr[k]] != l && (L[l] += fg.f[k])
        end
    end
    st = MapState(comm, P, D, S, L, Q, cnt, Int[l for l in n:-1:1 if cnt[l] == 0], 0.0, 0.0, 0.0)
    for m in 1:n
        cnt[m] == 0 && continue
        Q[m] = module_exit(fg, P[m], D[m], S[m], L[m])
        st.tot += Q[m]
        st.sq += plogp(Q[m])
        st.sqp += plogp(Q[m] + P[m])
    end
    st
end

current_length(st::MapState) = plogp(st.tot) - 2st.sq + st.sqp

"""
Moves node v to the module, an empty one included, that shortens the
codelength most. `gout` and `gin` gather v's flow to and from each module.
Whether it moved.
"""
function map_move!(st::MapState, fg::FGraph, v::Int, gout::Gather, gin::Gather, cands::Vector{Int}, rng)
    own = st.comm[v]
    @inbounds for k in fg.ptr[v]:fg.ptr[v+1]-1
        add!(gout, st.comm[fg.nbr[k]], fg.f[k])
    end
    if !fg.symmetric
        @inbounds for k in fg.iptr[v]:fg.iptr[v+1]-1
            add!(gin, st.comm[fg.inbr[k]], fg.fin[k])
        end
    end
    flow_to(m) = gout.seen[m] ? gout.acc[m] : 0.0
    flow_from(m) = fg.symmetric ? flow_to(m) : (gin.seen[m] ? gin.acc[m] : 0.0)
    pv, dv, sv, ov = fg.p[v], fg.d[v], fg.size[v], fg.out[v]
    Qi = st.Q[own]
    Pi2, Di2, Si2 = st.P[own] - pv, st.D[own] - dv, st.S[own] - sv
    Li2 = st.L[own] - ov + flow_to(own) + flow_from(own)
    Qi2 = st.count[own] == 1 ? 0.0 : module_exit(fg, Pi2, Di2, Si2, Li2)
    base = st.tot - Qi + Qi2
    sq_base = st.sq - plogp(Qi) + plogp(Qi2)
    sqp_base = st.sqp - plogp(Qi + st.P[own]) + plogp(Qi2 + Pi2)
    now = current_length(st)
    empty!(cands)
    append!(cands, gout.touched)
    fg.symmetric || append!(cands, gin.touched)
    st.count[own] > 1 && !isempty(st.free) && push!(cands, st.free[end])      # an empty module, with no flow to it
    best, bestΔ, bestQ = own, -1e-12, 0.0
    # candidates in random order, so that equal moves do not always favour the first module seen
    for idx in Random.randperm(rng, length(cands))
        j = cands[idx]
        j == own && continue
        Qj = st.Q[j]
        Pj2 = st.P[j] + pv
        Qj2 = module_exit(fg, Pj2, st.D[j] + dv, st.S[j] + sv, st.L[j] + ov - flow_to(j) - flow_from(j))
        Δ = plogp(base - Qj + Qj2) - 2 * (sq_base - plogp(Qj) + plogp(Qj2)) + (sqp_base - plogp(Qj + st.P[j]) + plogp(Qj2 + Pj2)) - now
        if Δ < bestΔ
            best, bestΔ, bestQ = j, Δ, Qj2
        end
    end
    if best != own
        Qj = st.Q[best]
        Lj2 = st.L[best] + ov - flow_to(best) - flow_from(best)
        st.tot += (Qi2 - Qi) + (bestQ - Qj)
        st.sq += plogp(Qi2) - plogp(Qi) + plogp(bestQ) - plogp(Qj)
        st.sqp += plogp(Qi2 + Pi2) - plogp(Qi + st.P[own]) + plogp(bestQ + st.P[best] + pv) - plogp(Qj + st.P[best])
        st.P[own], st.D[own], st.S[own], st.L[own], st.Q[own] = Pi2, Di2, Si2, Li2, Qi2
        st.P[best] += pv
        st.D[best] += dv
        st.S[best] += sv
        st.L[best] = Lj2
        st.Q[best] = bestQ
        st.count[own] -= 1
        st.count[best] == 0 && pop!(st.free)
        st.count[best] += 1
        if st.count[own] == 0
            push!(st.free, own)
            st.P[own] = st.D[own] = st.S[own] = st.L[own] = st.Q[own] = 0.0
        end
        st.comm[v] = best
    end
    clear!(gout)
    clear!(gin)
    best != own
end

"One node per module of `labels` (1 to K), flows between modules summed."
function aggregate(fg::FGraph, labels::Vector{Int}, K::Int)
    n = nv(fg)
    members = [Int[] for _ in 1:K]
    for v in 1:n
        push!(members[labels[v]], v)
    end
    p, d, sz = zeros(K), zeros(K), zeros(K)
    ptr = Vector{Int}(undef, K + 1)
    ptr[1] = 1
    nbr = Int32[]
    f = Float64[]
    ga = Gather(K)
    for a in 1:K
        for v in members[a]
            p[a] += fg.p[v]
            d[a] += fg.d[v]
            sz[a] += fg.size[v]
            for k in fg.ptr[v]:fg.ptr[v+1]-1
                b = labels[fg.nbr[k]]
                b != a && add!(ga, b, fg.f[k])
            end
        end
        for b in ga.touched
            push!(nbr, Int32(b))
            push!(f, ga.acc[b])
        end
        clear!(ga)
        ptr[a+1] = length(nbr) + 1
    end
    out = zeros(K)
    for a in 1:K, k in ptr[a]:ptr[a+1]-1
        out[a] += f[k]
    end
    iptr, inbr, fin = fg.symmetric ? (ptr, nbr, f) : transpose_csr(ptr, nbr, f, K)
    FGraph(ptr, nbr, f, iptr, inbr, fin, p, d, sz, out, fg.τ, fg.symmetric)
end

"""
Infomap's core: from the modules `init` of the nodes of `fg`, move single
nodes while the codelength falls, merge each module into a node, and repeat
until a level moves nothing. The modules of the nodes of `fg`.
"""
function map_core(fg::FGraph, init::Vector{Int}, rng)
    labels, _ = relabel(init)
    node_of = collect(1:nv(fg))
    c = fg
    cands = Int[]
    level = 0
    while true
        level += 1
        st = MapState(c, labels)
        gout, gin = Gather(nv(c)), Gather(nv(c))
        moved_any = false
        for _ in 1:100
            before = current_length(st)
            moved = false
            for v in Random.randperm(rng, nv(c))
                map_move!(st, c, v, gout, gin, cands, rng) && (moved = true)
            end
            moved_any |= moved
            (moved && before - current_length(st) > 1e-10) || break
        end
        labels, K = relabel(st.comm)
        K == nv(c) && break
        # from given modules, the first level merges them even if no node moved
        !moved_any && level > 1 && break
        c = aggregate(c, labels, K)
        for i in eachindex(node_of)
            node_of[i] = labels[node_of[i]]
        end
        labels = collect(1:K)
    end
    out = similar(node_of)
    for i in eachindex(node_of)
        out[i] = labels[node_of[i]]
    end
    out
end

"The flow of a module of `fg` alone, scaled to sum to one, for splitting it."
function subflow(fg::FGraph, members::Vector{Int}, local_id::Vector{Int})
    ptr = Int[1]
    nbr = Int32[]
    f = Float64[]
    for v in members
        for k in fg.ptr[v]:fg.ptr[v+1]-1
            u = Int(fg.nbr[k])
            local_id[u] > 0 || continue
            push!(nbr, Int32(local_id[u]))
            push!(f, fg.f[k])
        end
        push!(ptr, length(nbr) + 1)
    end
    m = length(members)
    P = sum(fg.p[members])
    p = P > 0 ? fg.p[members] ./ P : fill(1 / m, m)
    s = P > 0 ? P : 1.0
    f ./= s
    d = fg.d[members] ./ s
    sz = fg.size[members] ./ sum(fg.size[members])
    out = zeros(m)
    for a in 1:m, k in ptr[a]:ptr[a+1]-1
        out[a] += f[k]
    end
    iptr, inbr, fin = fg.symmetric ? (ptr, nbr, f) : transpose_csr(ptr, nbr, f, m)
    FGraph(ptr, nbr, f, iptr, inbr, fin, p, d, sz, out, fg.τ, fg.symmetric)
end

"""
One trial of Infomap: the core from single nodes, then turns of fine tuning
(single nodes move again from the modules found) and coarse tuning (each
module split into submodules, which then move as units) while the
codelength falls.
"""
function infomap_trial(fg::FGraph, rng)
    n = nv(fg)
    labels = map_core(fg, collect(1:n), rng)
    L = codelength(fg, labels)
    turn = 0
    while true
        turn += 1
        trial = if isodd(turn)
            map_core(fg, labels, rng)
        else
            # coarse tuning: submodules, each starting in its module
            K = maximum(labels)
            members = [Int[] for _ in 1:K]
            for v in 1:n
                push!(members[labels[v]], v)
            end
            sub = zeros(Int, n)
            local_id = zeros(Int, n)
            next = 0
            for ms in members
                for (a, v) in enumerate(ms)
                    local_id[v] = a
                end
                parts = length(ms) > 1 ? map_core(subflow(fg, ms, local_id), collect(1:length(ms)), rng) : [1]
                for (a, v) in enumerate(ms)
                    sub[v] = next + parts[a]
                    local_id[v] = 0
                end
                next += maximum(parts)
            end
            parent = zeros(Int, next)
            for v in 1:n
                parent[sub[v]] = labels[v]
            end
            coarse = map_core(aggregate(fg, sub, next), parent, rng)
            [coarse[sub[v]] for v in 1:n]
        end
        L2 = codelength(fg, trial)
        if L - L2 > 1e-10
            labels, L = trial, L2
        elseif iseven(turn)
            break
        end
        turn > 200 && break
    end
    labels, L
end

function infomap_partition(m::Measure, g::Network)
    weighted = opt(m, :weights, true) && isweighted(g)
    trials = Int(opt(m, :iterations, 10))
    trials >= 1 || throw(TiesError("`iterations`, the trials of Infomap, is 1 or more; got $trials"))
    τ = Float64(opt(m, :teleport, g.directed ? 0.15 : 0.0))
    0 <= τ < 1 || throw(TiesError("`teleport` is at least 0 and below 1; got $τ"))
    seed = opt(m, :seed, 1)
    rng = Random.Xoshiro(seed)
    fg = fgraph(g, weighted; τ)
    n = nv(fg)
    best = collect(1:n)
    bestL = Inf
    if sum(fg.p) > 0
        for _ in 1:trials
            labels, L = infomap_trial(fg, rng)
            if L < bestL - 1e-10
                best, bestL = labels, L
            end
        end
    end
    one = codelength(fg, ones(Int, n))
    groups, sz = renumber(best, max(n, 1))
    notes = Note[note("codelength", Printf.@sprintf("%.6f bits", isfinite(bestL) ? bestL : one), "infomap-codelength", Printf.@sprintf("against %.6f for one module", one)),
                 note("flow", τ == 0 ? "by degree" : "PageRank, teleportation $τ", "infomap-flow",
                      τ == 0 ? "an undirected network's flow, without teleportation" : "jumps out of a module count in its exit flow, as in igraph"),
                 note("trials", trials, "infomap-trials", "the shortest kept"),
                 note("seed", seed, "communities-seed", "fixes the order in which nodes are visited")]
    τ == 0 && g.loops > 0 && push!(notes, note("self-ties", "left out", "infomap-loops", "flow moves between nodes only"))
    weighted || !isweighted(g) || push!(notes, note("weights", "ignored", "communities-weights", "weights = false"))
    Partition(groups, sz, :community, notes, g.keys)
end

# ---- Girvan and Newman ----

"""
Girvan and Newman's divisive method: remove the tie of highest betweenness
(in steps), recompute betweenness within its component, and repeat; of the
divisions met along the way, keep the one of highest modularity.
"""
function girvan_newman_partition(m::Measure, g::Network)
    weighted = opt(m, :weights, true) && isweighted(g)
    ptr, nbr = simple_view(g)
    n = length(ptr) - 1
    # ties as pairs, and each adjacency entry's tie
    tie = zeros(Int, length(nbr))
    ends = Tuple{Int,Int}[]
    for v in 1:n, k in ptr[v]:ptr[v+1]-1
        u = Int(nbr[k])
        if u > v
            push!(ends, (v, u))
            tie[k] = length(ends)
        end
    end
    for v in 1:n, k in ptr[v]:ptr[v+1]-1
        u = Int(nbr[k])
        if u < v
            # the entry from the other end: the tie found from u
            r = ptr[u]:ptr[u+1]-1
            j = searchsortedfirst(view(nbr, r), Id(v))
            tie[k] = tie[first(r)+j-1]
        end
    end
    E = length(ends)
    alive = trues(E)
    c = cgraph(g, weighted)
    comp = weak_component_labels(ptr, nbr, tie, alive, n)
    best = copy(comp)
    bestQ = modularity_of(c, relabel(comp)[1], 1.0)
    eb = zeros(E)
    edge_betweenness!(eb, ptr, nbr, tie, alive, collect(1:n), n)
    removed = 0
    while removed < E
        # the tie of highest betweenness; among equals, the first
        e, top = 0, -Inf
        for t in 1:E
            alive[t] || continue
            if eb[t] > top * (1 + 1e-12) + 1e-300
                e, top = t, eb[t]
            end
        end
        e == 0 && break
        alive[e] = false
        removed += 1
        a, b = ends[e]
        old = comp[a]
        members = findall(==(old), comp)
        comp = weak_component_labels(ptr, nbr, tie, alive, n)
        if comp[a] != comp[b]
            q = modularity_of(c, relabel(comp)[1], 1.0)
            if q > bestQ + 1e-12
                best, bestQ = copy(comp), q
            end
        end
        # betweenness changes only in the component the tie left
        for t in 1:E
            alive[t] && comp[ends[t][1]] in (comp[a], comp[b]) && (eb[t] = 0.0)
        end
        edge_betweenness!(eb, ptr, nbr, tie, alive, members, n)
    end
    groups, sz = renumber(relabel(best)[1], max(n, 1))
    notes = Note[note("modularity", Printf.@sprintf("%.6f", bestQ), "girvannewman-modularity", "the highest of the divisions met"),
                 note("paths", "steps", "girvannewman-paths", "betweenness counts shortest paths in steps")]
    g.directed && push!(notes, note("direction", "ignored", "girvannewman-direction", "ties read as undirected"))
    Partition(groups, sz, :community, notes, g.keys)
end

function weak_component_labels(ptr, nbr, tie, alive, n)
    lab = zeros(Int, n)
    stack = Int[]
    k = 0
    for s in 1:n
        lab[s] == 0 || continue
        k += 1
        lab[s] = k
        push!(stack, s)
        while !isempty(stack)
            v = pop!(stack)
            for j in ptr[v]:ptr[v+1]-1
                alive[tie[j]] || continue
                u = Int(nbr[j])
                if lab[u] == 0
                    lab[u] = k
                    push!(stack, u)
                end
            end
        end
    end
    lab
end

"Brandes's betweenness of the live ties, from the sources given, added to `eb` (each pair counted from both ends, halved)."
function edge_betweenness!(eb, ptr, nbr, tie, alive, sources, n)
    σ = zeros(n)
    δ = zeros(n)
    dist = fill(-1, n)
    order = Int[]
    queue = Int[]
    for s in sources
        empty!(order)
        empty!(queue)
        σ[s] = 1.0
        dist[s] = 0
        push!(queue, s)
        head = 1
        while head <= length(queue)
            v = queue[head]
            head += 1
            push!(order, v)
            for j in ptr[v]:ptr[v+1]-1
                alive[tie[j]] || continue
                u = Int(nbr[j])
                if dist[u] < 0
                    dist[u] = dist[v] + 1
                    push!(queue, u)
                end
                dist[u] == dist[v] + 1 && (σ[u] += σ[v])
            end
        end
        for v in Iterators.reverse(order)
            for j in ptr[v]:ptr[v+1]-1
                alive[tie[j]] || continue
                u = Int(nbr[j])
                if dist[u] == dist[v] - 1
                    x = σ[u] / σ[v] * (1 + δ[v])
                    eb[tie[j]] += x / 2
                    δ[u] += x
                end
            end
        end
        for v in order
            σ[v] = 0.0
            δ[v] = 0.0
            dist[v] = -1
        end
    end
    eb
end
