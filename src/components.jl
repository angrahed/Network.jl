# Components: weak by union–find, strong by Tarjan's algorithm.

"""
    components(g; mode = :weak)

The network's components as a [`Partition`](@ref): groups of nodes joined by
paths, ignoring direction (`mode = :weak`) or following it (`:strong`, in
which each node reaches every other of its group). Groups are numbered in
order of their first node. An undirected network's components are weak.
"""
@measure components (:mode,)

defaultname(m::Measure{:components}) = opt(m, :mode, :weak) === :strong ? :strong_component : :component

function compute(m::Measure{:components}, g::Network)
    mode = opt(m, :mode, :weak)
    mode in (:weak, :strong) || throw(TiesError("`mode` is :weak or :strong for components; got $(repr(mode))"))
    n = nnodes(g)
    labels = mode === :strong && g.directed ? strong_labels(g) : weak_labels(g)
    groups, sz = renumber(labels, max(n, 1))
    notes = Note[]
    mode === :strong && !g.directed && push!(notes, note("mode", ":weak", "components-undirected", "an undirected network's strong components are its weak ones"))
    Partition(groups, sz, defaultname(m), notes, g.keys)
end

"""
Each node's root under union–find, which is the smallest node of its
component: a union always links the larger root under the smaller, so the
roots do not depend on the order in which threads arrive.
"""
function weak_labels(g::Network)
    n = nnodes(g)
    parent = Id[Id(v) for v in 1:n]
    d = direction(g, :out; weighted = false)
    if threaded(length(d.nbr) + n)
        foreach_range(node_chunks(d)) do r
            @inbounds for v in r, k in dirrange(d, v)
                atomic_union!(parent, Id(v), d.nbr[k])
            end
        end
    else
        @inbounds for v in 1:n, k in dirrange(d, v)
            serial_union!(parent, Id(v), d.nbr[k])
        end
    end
    labels = Vector{Int}(undef, n)
    @inbounds for v in 1:n
        labels[v] = Int(serial_find!(parent, Id(v)))
    end
    labels
end

@inline function serial_find!(parent::Vector{Id}, x::Id)
    @inbounds while true
        p = parent[x]
        p == x && return x
        gp = parent[p]
        parent[x] = gp
        x = gp
    end
end

@inline function serial_union!(parent::Vector{Id}, a::Id, b::Id)
    ra, rb = serial_find!(parent, a), serial_find!(parent, b)
    ra == rb && return
    ra < rb ? (@inbounds parent[rb] = ra) : (@inbounds parent[ra] = rb)
    nothing
end

@inline function atomic_find!(parent::Vector{Id}, x::Id)
    while true
        p = atomic_load(parent, x)
        p == x && return x
        gp = atomic_load(parent, p)
        gp == p && return p
        atomic_cas!(parent, x, p, gp)            # path halving; harmless if another thread got there first
        x = gp
    end
end

function atomic_union!(parent::Vector{Id}, a::Id, b::Id)
    while true
        ra, rb = atomic_find!(parent, a), atomic_find!(parent, b)
        ra == rb && return
        hi, lo = ra > rb ? (ra, rb) : (rb, ra)
        atomic_cas!(parent, hi, hi, lo) && return     # link the larger root under the smaller; retry if it moved
    end
end

"Tarjan's strongly connected components, without recursion."
function strong_labels(g::Network)
    n = nnodes(g)
    index = zeros(Int, n)
    low = zeros(Int, n)
    onstack = falses(n)
    stack = Int[]
    labels = zeros(Int, n)
    callstack = Tuple{Int,Int}[]       # (node, next tie to look at)
    counter = 0
    comp = 0
    @inbounds for s in 1:n
        index[s] == 0 || continue
        counter += 1
        index[s] = low[s] = counter
        push!(stack, s); onstack[s] = true
        push!(callstack, (s, g.outptr[s]))
        while !isempty(callstack)
            v, k = callstack[end]
            if k < g.outptr[v+1]
                callstack[end] = (v, k + 1)
                w = Int(g.outnbr[k])
                if index[w] == 0
                    counter += 1
                    index[w] = low[w] = counter
                    push!(stack, w); onstack[w] = true
                    push!(callstack, (w, g.outptr[w]))
                elseif onstack[w]
                    low[v] = min(low[v], index[w])
                end
            else
                pop!(callstack)
                if low[v] == index[v]
                    comp += 1
                    while true
                        w = pop!(stack)
                        onstack[w] = false
                        labels[w] = comp
                        w == v && break
                    end
                end
                isempty(callstack) || (u = callstack[end][1]; low[u] = min(low[u], low[v]))
            end
        end
    end
    labels
end

# ---- cores ----

"""
    coreness(g; mode = :all)

Each node's core number: the largest k such that the node belongs to a
subnetwork in which every node has degree k or more (Seidman 1983). In a
directed network the degree is of ties in, out or both (`:all`, the default,
as igraph). Self-ties are left out. A large network is peeled on threads, a
level at a time (Kabir and Madduri 2017); a small one by Batagelj and
Zaversnik's (2003) sequential peeling. Core numbers are fixed by the network,
so both give the same answer.
"""
@measure coreness (:mode,)

function compute(m::Measure{:coreness}, g::Network)
    n = nnodes(g)
    mode = modeof(m, g, :all)
    out, inn = direction(g, :out; weighted = false), direction(g, :in; weighted = false)
    # the ties counted in the degree, and those whose other end loses a unit when a node goes
    counted = mode === :all ? (out, inn) : mode === :out ? (out,) : (inn,)
    lists = mode === :all ? (out, inn) : mode === :out ? (inn,) : (out,)
    deg = zeros(Int32, n)
    foreach_range(node_chunks(out)) do r
        count_degrees!(deg, counted, r)
    end
    core = threaded(length(g.outnbr) + n) ? peel_levels!(deg, lists, n) : peel_sequential!(deg, lists, n)
    scores(core, moded(:coreness, m, :all), Note[], g)
end

function count_degrees!(deg::Vector{Int32}, counted, r::UnitRange{Int})
    @inbounds for v in r
        c = Int32(0)
        for d in counted, k in dirrange(d, v)
            d.nbr[k] == v || (c += Int32(1))
        end
        deg[v] = c
    end
end

"Batagelj and Zaversnik's peeling: nodes in buckets by degree, removed one at a time from the lowest. O(m)."
function peel_sequential!(deg32::Vector{Int32}, lists, n::Int)
    deg = Int.(deg32)
    md = maximum(deg; init = 0)
    bin = zeros(Int, md + 2)
    for v in 1:n
        bin[deg[v]+1] += 1
    end
    start = 1
    for d in 0:md
        num = bin[d+1]
        bin[d+1] = start
        start += num
    end
    pos = Vector{Int}(undef, n)
    vert = Vector{Int}(undef, n)
    @inbounds for v in 1:n
        pos[v] = bin[deg[v]+1]
        vert[pos[v]] = v
        bin[deg[v]+1] += 1
    end
    for d in md:-1:1
        bin[d+1] = bin[d]
    end
    bin[1] = 1
    @inbounds for i in 1:n
        v = vert[i]
        for d in lists, k in dirrange(d, v)
            u = Int(d.nbr[k])
            u == v && continue
            if deg[u] > deg[v]
                du, pu = deg[u], pos[u]
                pw = bin[du+1]
                w = vert[pw]
                if u != w
                    pos[u], vert[pu] = pw, w
                    pos[w], vert[pw] = pu, u
                end
                bin[du+1] += 1
                deg[u] -= 1
            end
        end
    end
    deg
end

"""
Peeling a level at a time, on threads (Kabir and Madduri 2017). At level k a
scan of the nodes still in finds those whose degree is k; removing them lowers
their neighbours' degrees by atomic subtraction, and a neighbour whose degree
falls to k joins the next round of the same level. Exactly one subtraction
sees a degree go from k + 1 to k, so each node joins once. A level with no
node is skipped by jumping to the smallest degree still in. The order in
which threads arrive changes which round a node is removed in, never its
level, so the core numbers do not depend on the threads.
"""
function peel_levels!(deg::Vector{Int32}, lists, n::Int)
    core = zeros(Int, n)
    done = zeros(Bool, n)
    remaining = collect(Int32(1):Int32(n))
    level = Int32(0)
    removed = 0
    while removed < n
        frontier, remaining, lowest = scan_level(remaining, deg, done, level)
        if isempty(frontier)
            level = lowest
            continue
        end
        while !isempty(frontier)
            for v in frontier
                @inbounds done[v] = true
                @inbounds core[v] = level
            end
            removed += length(frontier)
            frontier = peel_round(frontier, deg, lists, level)
        end
        level += Int32(1)
    end
    core
end

"The nodes still in whose degree is at most `level`, the rest, and the smallest degree among the rest."
function scan_level(remaining::Vector{Int32}, deg::Vector{Int32}, done::Vector{Bool}, level::Int32)
    len = length(remaining)
    ranges = evenranges(len, len < PARALLEL_AT[] ? 1 : nchunks(len))
    C = length(ranges)
    fronts = [Int32[] for _ in 1:C]
    keeps = [Int32[] for _ in 1:C]
    lows = fill(typemax(Int32), C)
    foreach_chunk(C) do c
        lows[c] = scan_chunk!(fronts[c], keeps[c], remaining, ranges[c], deg, done, level)
    end
    reduce(vcat, fronts), reduce(vcat, keeps), minimum(lows)
end

function scan_chunk!(front::Vector{Int32}, keep::Vector{Int32}, remaining, r::UnitRange{Int}, deg, done, level::Int32)
    low = typemax(Int32)
    @inbounds for i in r
        v = remaining[i]
        done[v] && continue
        d = deg[v]
        if d <= level
            push!(front, v)
        else
            push!(keep, v)
            low = min(low, d)
        end
    end
    low
end

"Removes the nodes of `frontier`; returns the neighbours whose degree fell to `level`."
function peel_round(frontier::Vector{Int32}, deg::Vector{Int32}, lists, level::Int32)
    len = length(frontier)
    C = clamp(len ÷ 512, 1, 64)
    ranges = evenranges(len, C)
    nexts = [Int32[] for _ in 1:C]
    foreach_chunk(C) do c
        peel_chunk!(nexts[c], frontier, ranges[c], deg, lists, level)
    end
    C == 1 ? nexts[1] : reduce(vcat, nexts)
end

function peel_chunk!(next::Vector{Int32}, frontier::Vector{Int32}, r::UnitRange{Int}, deg::Vector{Int32}, lists, level::Int32)
    @inbounds for i in r
        v = frontier[i]
        for d in lists, k in dirrange(d, v)
            u = d.nbr[k]
            u == v && continue
            atomic_load(deg, u) > level || continue
            old = atomic_fetch_add!(deg, u, Int32(-1))
            if old == level + Int32(1)
                push!(next, u)                      # its degree just reached the level: it goes next
            elseif old <= level
                atomic_add!(deg, u, Int32(1))       # another thread got there first; put the unit back
            end
        end
    end
end

defaultname(m::Measure{:coreness}) = moded(:coreness, m, :all)

# ---- cut points and bridges ----

"""
Articulation points and bridges of the network read as undirected, by one
depth-first search that tracks the earliest node each subtree reaches back to
(Hopcroft and Tarjan 1973), without recursion.
"""
function cut_structure(ptr::Vector{Int}, nbr::Vector{Id})
    n = length(ptr) - 1
    disc = zeros(Int, n)
    low = zeros(Int, n)
    par = zeros(Int, n)
    iscut = falses(n)
    pairs = Tuple{Int,Int}[]
    stack = Tuple{Int,Int}[]
    t = 0
    @inbounds for s in 1:n
        disc[s] == 0 || continue
        t += 1
        disc[s] = low[s] = t
        children = 0
        push!(stack, (s, ptr[s]))
        while !isempty(stack)
            v, k = stack[end]
            if k < ptr[v+1]
                stack[end] = (v, k + 1)
                w = Int(nbr[k])
                if disc[w] == 0
                    par[w] = v
                    t += 1
                    disc[w] = low[w] = t
                    push!(stack, (w, ptr[w]))
                    v == s && (children += 1)
                elseif w != par[v]
                    low[v] = min(low[v], disc[w])
                end
            else
                pop!(stack)
                p = par[v]
                if p != 0
                    low[p] = min(low[p], low[v])
                    low[v] >= disc[p] && p != s && (iscut[p] = true)
                    low[v] > disc[p] && push!(pairs, minmax(p, v))
                end
            end
        end
        children > 1 && (iscut[s] = true)
    end
    iscut, pairs
end

"""
    cutpoints(g)

The keys of the nodes whose removal would split their component, direction
ignored.
"""
function cutpoints(g::Network)
    iscut, _ = cut_structure(simple_view(g)...)
    g.keys[iscut]
end

"""
    bridges(g)

The ties whose removal would split their component, direction ignored, as
pairs of keys in the order of `ties(g)`. A pair tied both ways stays joined
when one of its ties goes, so neither tie is a bridge.
"""
function bridges(g::Network)
    _, pairs = cut_structure(simple_view(g)...)
    set = Set(pairs)
    entries = tie_entries(g)
    src = entry_sources(g)
    out = Pair{eltype(g.keys),eltype(g.keys)}[]
    for k in entries
        u, v = Int(src[k]), Int(g.outnbr[k])
        minmax(u, v) in set || continue
        g.directed && findtie(g, v, u) != 0 && continue
        push!(out, g.keys[u] => g.keys[v])
    end
    out
end
