# Layouts: positions for drawing, and orders for matrices.
#
# Every method is deterministic: those that start from random positions take
# `seed`. Positions are in the units of a step between neighbours where the
# method has a natural unit (stress, sparse stress, force); the chart layer
# draws them with equal units on both axes.

const LAYOUTS = (:auto, :stress, :sparsestress, :force, :circle, :arc, :concentric, :twomode, :tree, :radial, :layered,
                 :given, :groups, :backbone)

"""
    layout(g; method = :auto, seed = 1, ...)

Positions for drawing the network: a table of each node's key, `x` and `y`.

- `:stress` places nodes so that their distances on the page match their
  distances in the network, by stress majorisation (Gansner, Koren and North
  2004), started from classical scaling, with no random numbers. For up to
  2,000 nodes. Pieces of a network are laid out apart and set side by side,
  largest first, with the nodes that have no ties in a row beneath.
- `:sparsestress`: stress against a sample of pivot nodes (Ortmann, Klimenta
  and Brandes 2017), started from pivot MDS (Brandes and Pich 2007): stress's
  picture for networks of hundreds of thousands of nodes. `pivots` (50).
  Nodes with the same neighbours, which the pivots cannot tell apart, end on
  one point and are fanned about it (see below).
- `:force`: Fruchterman and Reingold's springs, with the repulsion between
  distant nodes approximated by a Barnes–Hut tree; from random positions
  (`seed`), for `iterations` rounds (300). Pieces are laid out apart and set
  side by side, as for `:stress`.
- `:circle` and `:arc`: nodes on a circle, or along a line, in the order of
  [`seriate`](@ref) (`order`, `:communities` by default), so that ties are short.
- `:concentric`: rings about the node `center`, one for each step away; or,
  with `by` (a measure or a vector), rings of `rings` (5) bands of its values,
  the highest in the middle.
- `:twomode`: a two-mode network in two columns, each ordered by the mean
  position of its partners, which cuts crossings (Sugiyama et al. 1981).
- `:tree` and `:radial`: a tree from `root` (by default the middle of a
  longest shortest path, which is a tree's centre, or, in a directed network,
  the first node with no ties in), leaves in order and each
  parent over the middle of its children; `:radial` puts the levels on
  circles. A network that is not a tree is drawn by its tree of shortest
  paths from the root. Several trees are drawn side by side; `:radial` hangs
  them from a centre that no node holds, their roots on the first circle.
- `:layered`: a directed network in layers, ties pointing down (Sugiyama et
  al. 1981): cycles broken, nodes layered by the longest path to them, the
  order in each layer chosen by barycentres to cut crossings.
- `:given`: coordinates from node attributes, `x = :lon, y = :lat`, or vectors.
- `:groups`: each of [`communities`](@ref) laid out on its own, by stress, and
  the groups packed in rows, largest first.
- `:backbone`: for hairballs (after Nocaj, Ortmann and Brandes 2015): stress
  on a sparser network of the ties most embedded in triangles, with a
  maximum spanning forest to keep it whole; every node keeps its place.
- `:auto` chooses by rule: `:twomode` for a two-mode network, `:tree` for a
  tree, `:stress` up to 2,000 nodes, `:sparsestress` beyond.

Direction is ignored except by `:layered` and `:tree`. Whatever the method,
nodes that would share a point exactly are set on a small circle about it, a
quarter of a step across; only coordinates that are `:given` stay as they are.
"""
function layout(g::Network; method::Symbol = :auto, kw...)
    X, _ = layout_positions(g, method; kw...)
    materialise(g, Pair{Symbol,AbstractVector}[g.key => copy(g.keys), :x => X[:, 1], :y => X[:, 2]])
end

"The rule `:auto` follows, and why."
function auto_layout(g::Network)
    n = nnodes(g)
    g.modes !== nothing && return :twomode, "a two-mode network: one column for each mode"
    ptr, _ = simple_view(g)
    m = (ptr[end] - 1) ÷ 2
    if n > 1 && m == n - 1 && length(sizes(components(g))) == 1
        return :tree, "a tree: leaves in order, parents over their children"
    end
    n <= 2000 && return :stress, "up to 2,000 nodes: stress majorisation, distances on the page matching steps in the network"
    :sparsestress, "more than 2,000 nodes: sparse stress against pivots"
end

"Positions as an n × 2 matrix, and the notes on the method chosen."
function layout_positions(g::Network, method::Symbol; seed = 1, iterations::Union{Nothing,Int} = nothing, tol::Float64 = 1e-6,
                          pivots::Int = 50, order = :communities, center = nothing, by = nothing, rings::Int = 5,
                          root = nothing, x = nothing, y = nothing)
    method in LAYOUTS || throw(TiesError("`method` is one of $(join(repr.(LAYOUTS), ", ")); got $(repr(method))" * suggest(method, LAYOUTS)))
    notes = Note[]
    if method === :auto
        method, why = auto_layout(g)
        push!(notes, note("layout", ":$method", "layout-auto", why))
    end
    n = nnodes(g)
    tally = Rounds(0, 0)
    X = if n == 0
        zeros(0, 2)
    elseif method in PIECEWISE
        method === :stress && n > 2000 &&
            throw(TiesError("the stress layout is for networks of up to 2,000 nodes; this one has $(thousands(n)): use `method = :sparsestress`"))
        ptr, nbr = simple_view(g)
        piecewise(ptr, nbr, method, something(iterations, piece_rounds(method)), tol, pivots, Random.Xoshiro(seed), tally)
    elseif method === :circle || method === :arc
        rank = parent(seriate(g; by = order, seed))
        θ = [2π * (rank[v] - 1) / n for v in 1:n]
        method === :circle ? hcat(n / 2π .* cos.(θ), n / 2π .* sin.(θ)) : hcat(Float64.(rank .- 1), zeros(n))
    elseif method === :concentric
        concentric_layout(g, center, by, rings)
    elseif method === :twomode
        twomode_layout(g)
    elseif method === :tree || method === :radial
        tree_layout(g, root, method === :radial)
    elseif method === :layered
        layered_layout(g)
    elseif method === :given
        given_layout(g, x, y)
    elseif method === :groups
        groups_layout(g, seed, tally)
    else
        backbone_layout(g, something(iterations, 500), tol, seed, tally)
    end
    # written from what happened: stress and sparse stress stop when a round changes little, or when their rounds run out
    tally.unsettled > 0 && push!(notes, note("rounds", "ran out", "layout-rounds",
        "the positions of $(thousands(tally.unsettled)) of $(thousands(tally.pieces)) pieces were still moving when the rounds ran out: more `iterations` would lower the stress"))
    # Two nodes on one point read as one. No method means to put them there, but a method can (sparse
    # stress cannot tell nodes with the same neighbours apart), so every layout ends by fanning such
    # nodes out. Coordinates that were given stay as given.
    method === :given || fan_coincident!(X, 0.25)
    X, notes
end

# ---- one piece at a time: stress, sparse stress and force ----

"The layouts that place one connected piece at a time, and their rounds when none are asked for."
const PIECEWISE = (:stress, :sparsestress, :force)
piece_rounds(method::Symbol) = method === :stress ? 500 : method === :sparsestress ? 200 : 300

"The pieces that stress or sparse stress placed, and those whose rounds ran out before the positions settled."
mutable struct Rounds
    pieces::Int
    unsettled::Int
end
tally!(t::Rounds, settled::Bool) = (t.pieces += 1; settled || (t.unsettled += 1); nothing)

"""
The driver of the layouts that need a connected network. Each piece of the
lists `ptr`, `nbr` (a simple undirected view, or a part of one) is laid out by
`method` from its own lists, and `pieces` sets the pieces side by side. `rng`
is the layout's one random stream, drawn on piece by piece in their order, so
a seed gives one picture. `tally` counts the pieces whose rounds ran out.
"""
function piecewise(ptr::Vector{Int}, nbr::Vector{<:Integer}, method::Symbol, iterations::Int, tol::Float64, pivots::Int, rng, tally::Rounds = Rounds(0, 0))
    pieces(ptr, nbr) do lp, ln
        if method === :stress
            stress_positions(step_distances(lp, ln), iterations, tol, tally)
        elseif method === :sparsestress
            sparse_stress_positions(lp, ln, min(pivots, length(lp) - 1), iterations, tally)
        else
            force_positions(lp, ln, iterations, rng)
        end
    end
end

"""
Each connected piece of the lists laid out by `place(lp, ln)`, which is given
the piece's own lists, its nodes numbered from 1 in their order. The pieces
are set side by side, largest first, a step apart, with the nodes that have no
ties in a row beneath.
"""
function pieces(place, ptr::Vector{Int}, nbr::Vector{<:Integer})
    n = length(ptr) - 1
    start, members = piece_members(ptr, nbr)
    bysize = sortperm(diff(start); rev = true, alg = MergeSort)
    X = zeros(n, 2)
    local_id = zeros(Int, n)
    x0 = 0.0
    bottom = 0.0
    isolates = Int[]
    for c in bysize
        idx = members[start[c]:start[c+1]-1]
        if length(idx) == 1
            push!(isolates, only(idx))
            continue
        end
        lp, ln = induced_lists(ptr, nbr, idx, local_id)
        P = place(lp, ln)
        P[:, 1] .+= x0 - minimum(view(P, :, 1))
        X[idx, :] .= P
        x0 = maximum(view(P, :, 1)) + 1
        bottom = min(bottom, minimum(view(P, :, 2)))
    end
    for (i, v) in enumerate(isolates)
        X[v, 1] = i - 1
        X[v, 2] = bottom - (x0 == 0 ? 0.0 : 1.0)
    end
    X
end

"""
The connected pieces of symmetric lists, numbered in the order of their first
node: `members[start[c]:start[c+1]-1]` holds piece c's nodes, ascending. One
search from each piece's first node.
"""
function piece_members(ptr::Vector{Int}, nbr::Vector{<:Integer})
    n = length(ptr) - 1
    label = zeros(Int, n)
    queue = Int[]
    K = 0
    @inbounds for s in 1:n
        label[s] == 0 || continue
        K += 1
        label[s] = K
        empty!(queue)
        push!(queue, s)
        head = 1
        while head <= length(queue)
            v = queue[head]
            head += 1
            for q in ptr[v]:ptr[v+1]-1
                u = Int(nbr[q])
                if label[u] == 0
                    label[u] = K
                    push!(queue, u)
                end
            end
        end
    end
    grouped(label, K)
end

"Nodes grouped by label, 1 to K, with a counting sort: `members[start[l]:start[l+1]-1]` holds label l's nodes, ascending."
function grouped(label::AbstractVector{<:Integer}, K::Int)
    start = zeros(Int, K + 1)
    @inbounds for l in label
        start[l+1] += 1
    end
    start[1] = 1
    for l in 1:K
        start[l+1] += start[l]
    end
    members = Vector{Int}(undef, length(label))
    at = start[1:K]
    @inbounds for (v, l) in enumerate(label)
        members[at[l]] = v
        at[l] += 1
    end
    start, members
end

"The lists restricted to the nodes `idx`, which are renumbered 1 to length(idx); `local_id` is working space, all 0."
function induced_lists(ptr::Vector{Int}, nbr::Vector{<:Integer}, idx::Vector{Int}, local_id::Vector{Int})
    for (a, v) in enumerate(idx)
        local_id[v] = a
    end
    lp = Int[1]
    ln = Int32[]
    for v in idx
        for k in ptr[v]:ptr[v+1]-1
            u = Int(nbr[k])
            local_id[u] > 0 && push!(ln, Int32(local_id[u]))
        end
        push!(lp, length(ln) + 1)
    end
    for v in idx
        local_id[v] = 0
    end
    lp, ln
end

function bfs_steps!(d::AbstractVector{Int}, lp::Vector{Int}, ln::Vector{Int32}, s::Int, queue::Vector{Int})
    fill!(d, -1)
    d[s] = 0
    empty!(queue)
    push!(queue, s)
    head = 1
    while head <= length(queue)
        v = queue[head]
        head += 1
        for k in lp[v]:lp[v+1]-1
            u = Int(ln[k])
            if d[u] < 0
                d[u] = d[v] + 1
                push!(queue, u)
            end
        end
    end
    d
end

"The steps between every pair of one connected piece's nodes: a search from each."
function step_distances(lp::Vector{Int}, ln::Vector{Int32})
    n = length(lp) - 1
    D = Matrix{Float64}(undef, n, n)
    d = Vector{Int}(undef, n)
    queue = Int[]
    for s in 1:n
        bfs_steps!(d, lp, ln, s, queue)
        @inbounds for v in 1:n
            D[v, s] = d[v]
        end
    end
    D
end

"""
Nodes that share a position exactly, set on a circle of radius `r` about it,
in node order. No other node moves.
"""
function fan_coincident!(X::Matrix{Float64}, r::Float64)
    n = size(X, 1)
    order = sortperm(collect(1:n); by = v -> (X[v, 1] + 0.0, X[v, 2] + 0.0), alg = MergeSort)     # + 0.0: -0.0 sorts with 0.0
    i = 1
    while i <= n
        j = i
        while j < n && X[order[j+1], 1] == X[order[i], 1] && X[order[j+1], 2] == X[order[i], 2]
            j += 1
        end
        if j > i
            x, y, k = X[order[i], 1], X[order[i], 2], j - i + 1
            for (a, v) in enumerate(view(order, i:j))
                θ = 2π * (a - 1) / k
                X[v, 1] = x + r * cos(θ)
                X[v, 2] = y + r * sin(θ)
            end
        end
        i = j + 1
    end
    X
end

# ---- stress ----

"""
Stress majorisation of one connected piece (Gansner, Koren and North 2004),
from classical scaling. With weights 1/d² on the distances d, a round moves
the nodes to X ← L⁺ B(X) X, where L is the weights' Laplacian and row i of
B(X) X is Σⱼ (xᵢ − xⱼ) / (dᵢⱼ ‖xᵢ − xⱼ‖). L + 11ᵀ/n is positive definite and
has L's inverse on vectors that sum to 0, as B(X) X always does, so one
Cholesky factorisation serves every round. Rounds stop when the stress
changes by less than `tol` of itself.
"""
function stress_positions(D::Matrix{Float64}, iterations::Int, tol::Float64, tally::Rounds = Rounds(0, 0))
    n = size(D, 1)
    n == 1 && return zeros(1, 2)
    X = classical_scaling(D)
    L = Matrix{Float64}(undef, n, n)
    @inbounds for j in 1:n
        own = 0.0
        for i in 1:n
            i == j && continue
            w = 1 / D[i, j]^2
            L[i, j] = 1 / n - w
            own += w
        end
        L[j, j] = 1 / n + own
    end
    chol = LinearAlgebra.cholesky!(LinearAlgebra.Symmetric(L))
    Y = Matrix{Float64}(undef, n, 2)
    ranges = evenranges(n, nchunks(n * n))
    parts = zeros(length(ranges))
    prev = stress_pull!(Y, parts, X, D, ranges)
    settled = false
    for _ in 1:iterations
        LinearAlgebra.ldiv!(chol, Y)                 # the pull, solved: the new positions
        X, Y = Y, X
        cur = stress_pull!(Y, parts, X, D, ranges)
        settled = abs(prev - cur) <= tol * prev
        settled && break
        prev = cur
    end
    tally!(tally, settled)
    orient(X)
end

"""
Classical scaling (Torgerson 1952): the two leading eigenvectors of the doubly
centred squared distances, each scaled by the root of its eigenvalue.
"""
function classical_scaling(D::Matrix{Float64})
    n = size(D, 1)
    rowmean = zeros(n)
    @inbounds for j in 1:n, i in 1:n
        rowmean[i] += D[i, j]^2
    end
    rowmean ./= n
    grand = sum(rowmean) / n
    B = Matrix{Float64}(undef, n, n)
    @inbounds for j in 1:n, i in 1:n
        B[i, j] = -0.5 * (D[i, j]^2 - rowmean[i] - rowmean[j] + grand)
    end
    E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(B), n-1:n)          # the two largest, the smaller first
    hcat(E.vectors[:, 2] .* sqrt(max(E.values[2], 0.0)), E.vectors[:, 1] .* sqrt(max(E.values[1], 0.0)))
end

# One pass over the pairs of nodes: the stress of X, Σ (‖xᵢ − xⱼ‖/dᵢⱼ − 1)² over pairs, and in Y the
# pull on each node, B(X) X. A node's row is summed by one task in the order of the nodes, and the
# chunks' shares of the stress are added in chunk order: the same bits on any number of threads.
function stress_pull!(Y::Matrix{Float64}, parts::Vector{Float64}, X::Matrix{Float64}, D::Matrix{Float64}, ranges::Vector{UnitRange{Int}})
    foreach_chunk(length(ranges)) do c
        parts[c] = stress_rows!(Y, X, D, ranges[c])
    end
    sum_in_order(parts) / 2                          # each pair was met from both its ends
end

function stress_rows!(Y::Matrix{Float64}, X::Matrix{Float64}, D::Matrix{Float64}, r::UnitRange{Int})
    n = size(X, 1)
    s = 0.0
    @inbounds for i in r
        xi, yi = X[i, 1], X[i, 2]
        px = py = 0.0
        for j in 1:n
            j == i && continue
            dx, dy = xi - X[j, 1], yi - X[j, 2]
            dist = sqrt(dx * dx + dy * dy)
            d = D[j, i]
            s += (dist / d - 1)^2
            if dist > 0
                f = 1 / (d * dist)
                px += f * dx
                py += f * dy
            end
        end
        Y[i, 1] = px
        Y[i, 2] = py
    end
    s
end

# Centred, turned so that the longer spread runs along x, and flipped so that
# the first node off each axis sits on its positive side: one picture per network.
function orient(X::Matrix{Float64})
    X = X .- sum(X; dims = 1) ./ size(X, 1)
    E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(X' * X))
    X = X * E.vectors[:, sortperm(E.values; rev = true)]
    for c in 1:2
        k = findfirst(v -> abs(v) > 1e-9, view(X, :, c))
        k === nothing || X[k, c] > 0 || (X[:, c] .*= -1)
    end
    X
end

# ---- sparse stress ----

"""
Sparse stress of one connected piece (Ortmann, Klimenta and Brandes 2017):
pivots chosen farthest first, positions from pivot MDS, then localised
updates against each node's neighbours and the pivots, a pivot weighted by
the nodes of its region nearer it than half the distance.
"""
function sparse_stress_positions(lp::Vector{Int}, ln::Vector{Int32}, k::Int, iterations::Int, tally::Rounds = Rounds(0, 0))
    n = length(lp) - 1
    n <= 2 && return n == 1 ? zeros(1, 2) : [0.0 0.0; 1.0 0.0]
    queue = Int[]
    D = Matrix{Int}(undef, n, k)            # steps from each pivot
    piv = Int[]
    mind = fill(typemax(Int), n)
    # the first pivot: the node of highest degree; then the farthest from those chosen
    next = argmax(v -> lp[v+1] - lp[v], 1:n)
    for p in 1:k
        push!(piv, next)
        bfs_steps!(view(D, :, p), lp, ln, next, queue)
        for v in 1:n
            mind[v] = min(mind[v], D[v, p])
        end
        next = argmax(mind)
        mind[next] == 0 && p < k && (k = p; break)
    end
    Dk = D[:, 1:k]
    # pivot MDS: double-centred squared distances, the top two singular directions
    C = Float64.(Dk) .^ 2
    C .-= sum(C; dims = 1) ./ n
    C .-= sum(C; dims = 2) ./ k
    E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(C' * C))
    top = sortperm(E.values; rev = true)[1:min(2, k)]
    X = C * E.vectors[:, top]
    size(X, 2) == 1 && (X = hcat(X, zeros(n)))
    for c in 1:2
        s = sqrt(sum(abs2, view(X, :, c)) / n)
        s > 0 && (X[:, c] ./= s)
    end
    # scale to the distances: the mean neighbour distance one step
    tot = 0.0
    cnt = 0
    for v in 1:n, q in lp[v]:lp[v+1]-1
        tot += hypot(X[v, 1] - X[ln[q], 1], X[v, 2] - X[ln[q], 2])
        cnt += 1
    end
    cnt > 0 && tot > 0 && (X ./= tot / cnt)
    # each node's region (its nearest pivot), and the pivot weights
    region = [argmin(view(Dk, v, :)) for v in 1:n]
    W = zeros(n, k)
    for v in 1:n, p in 1:k
        dvp = Dk[v, p]
        dvp <= 0 && continue
        # nodes of p's region within half the distance from p
        W[v, p] = 1.0 / dvp^2
    end
    regsize = zeros(Int, k)
    halfcount = zeros(Int, k, 1 + maximum(Dk))
    for v in 1:n
        r = region[v]
        regsize[r] += 1
        halfcount[r, Dk[v, r]+1] += 1
    end
    cumc = cumsum(halfcount; dims = 2)
    for v in 1:n, p in 1:k
        dvp = Dk[v, p]
        dvp <= 0 && continue
        s = cumc[p, min(dvp ÷ 2, size(cumc, 2) - 1)+1]
        W[v, p] *= max(s, 1)
    end
    isp = falses(n)
    isp[piv] .= true
    settled = false
    for _ in 1:iterations
        moved = 0.0
        for v in 1:n
            sx = sy = sw = 0.0
            xv, yv = X[v, 1], X[v, 2]
            for q in lp[v]:lp[v+1]-1
                u = Int(ln[q])
                dx, dy = xv - X[u, 1], yv - X[u, 2]
                d = hypot(dx, dy)
                d = d > 1e-12 ? d : 1e-12
                sx += X[u, 1] + dx / d
                sy += X[u, 2] + dy / d
                sw += 1.0
            end
            for p in 1:k
                u = piv[p]
                (u == v || Dk[v, p] <= 1) && continue
                w = W[v, p]
                dx, dy = xv - X[u, 1], yv - X[u, 2]
                d = hypot(dx, dy)
                d = d > 1e-12 ? d : 1e-12
                sx += w * (X[u, 1] + Dk[v, p] * dx / d)
                sy += w * (X[u, 2] + Dk[v, p] * dy / d)
                sw += w
            end
            sw > 0 || continue
            nx, ny = sx / sw, sy / sw
            moved += hypot(nx - xv, ny - yv)
            X[v, 1], X[v, 2] = nx, ny
        end
        settled = moved / n < 1e-4
        settled && break
    end
    tally!(tally, settled)
    orient(X)
end

# ---- force ----

"""
Fruchterman and Reingold (1991) on one connected piece, with Barnes and Hut's
tree for the repulsion: attraction d²/k along ties, repulsion k²/d between
nodes, moves capped by a temperature that cools linearly. A round's forces
are read from that round's positions and tree, which nothing changes until
every force is known, so the nodes are shared out in chunks: each node's
force is summed by one task, in one order, and the positions are the same on
any number of threads.
"""
function force_positions(ptr::Vector{Int}, nbr::Vector{Int32}, iterations::Int, rng)
    n = length(ptr) - 1
    side = sqrt(n)
    X = side .* rand(rng, n, 2)
    k = 1.0                                  # the ideal distance: a step
    F = zeros(n, 2)
    t0 = side / 10
    tree = QuadTree(n)
    ranges = evenranges(n, nchunks(32n))
    stacks = [Int[] for _ in ranges]         # each chunk's stack for walking the tree
    for it in 1:iterations
        build!(tree, X)
        foreach_chunk(length(ranges)) do c
            forces!(F, tree, X, ptr, nbr, ranges[c], k, stacks[c])
        end
        temp = t0 * (1 - (it - 1) / iterations) + 1e-3
        for v in 1:n
            fx, fy = F[v, 1], F[v, 2]
            d = hypot(fx, fy)
            d > 0 || continue
            s = min(d, temp) / d
            X[v, 1] += fx * s
            X[v, 2] += fy * s
        end
    end
    orient(X)
end

# The force on each node of `r`: the others' repulsion, then its ties' pull.
function forces!(F::Matrix{Float64}, tree, X::Matrix{Float64}, ptr::Vector{Int}, nbr::Vector{Int32}, r::UnitRange{Int}, k::Float64, stack::Vector{Int})
    @inbounds for v in r
        fx, fy = repulsion(tree, X, v, k^2, 0.8, stack)
        for q in ptr[v]:ptr[v+1]-1
            u = Int(nbr[q])
            dx, dy = X[v, 1] - X[u, 1], X[v, 2] - X[u, 2]
            d = hypot(dx, dy)
            d > 0 || continue
            f = d / k                         # d²/k along the unit vector
            fx -= f * dx
            fy -= f * dy
        end
        F[v, 1] = fx
        F[v, 2] = fy
    end
end

"A quadtree over points, as flat arrays: each cell's bounds, mass, centre of mass and children."
mutable struct QuadTree
    cx::Vector{Float64}       # centre of mass
    cy::Vector{Float64}
    mass::Vector{Float64}
    x0::Vector{Float64}       # the cell's square
    y0::Vector{Float64}
    side::Vector{Float64}
    child::Vector{NTuple{4,Int}}
    point::Vector{Int}        # the one point in a leaf, 0 for none or for an inner cell
    ncell::Int
end
QuadTree(n::Int) = QuadTree(Float64[], Float64[], Float64[], Float64[], Float64[], Float64[], NTuple{4,Int}[], Int[], 0)

function newcell!(t::QuadTree, x0, y0, s)
    t.ncell += 1
    c = t.ncell
    if c > length(t.cx)
        push!(t.cx, 0.0); push!(t.cy, 0.0); push!(t.mass, 0.0)
        push!(t.x0, x0); push!(t.y0, y0); push!(t.side, s)
        push!(t.child, (0, 0, 0, 0)); push!(t.point, 0)
    else
        t.cx[c] = t.cy[c] = t.mass[c] = 0.0
        t.x0[c], t.y0[c], t.side[c] = x0, y0, s
        t.child[c] = (0, 0, 0, 0)
        t.point[c] = 0
    end
    c
end

function build!(t::QuadTree, X::Matrix{Float64})
    t.ncell = 0
    n = size(X, 1)
    lo = minimum(X; dims = 1)
    hi = maximum(X; dims = 1)
    s = max(hi[1] - lo[1], hi[2] - lo[2], 1e-9) * 1.0001
    root = newcell!(t, lo[1], lo[2], s)
    for v in 1:n
        tree_insert!(t, root, v, X, 0)
    end
    t
end

function quadrant(t::QuadTree, c::Int, x, y)
    h = t.side[c] / 2
    (x >= t.x0[c] + h ? 1 : 0) + (y >= t.y0[c] + h ? 2 : 0) + 1
end

function tree_insert!(t::QuadTree, c::Int, v::Int, X::Matrix{Float64}, depth::Int)
    x, y = X[v, 1], X[v, 2]
    m = t.mass[c]
    t.cx[c] = (t.cx[c] * m + x) / (m + 1)
    t.cy[c] = (t.cy[c] * m + y) / (m + 1)
    t.mass[c] = m + 1
    if m == 0
        t.point[c] = v
        return
    end
    if depth > 40                                 # points on top of each other share a leaf
        return
    end
    if t.point[c] != 0                            # a leaf: push its point down first
        w = t.point[c]
        t.point[c] = 0
        place_child!(t, c, w, X, depth)
    end
    place_child!(t, c, v, X, depth)
end

function place_child!(t::QuadTree, c::Int, v::Int, X::Matrix{Float64}, depth::Int)
    q = quadrant(t, c, X[v, 1], X[v, 2])
    ch = t.child[c][q]
    if ch == 0
        h = t.side[c] / 2
        ch = newcell!(t, t.x0[c] + (isodd(q) ? 0.0 : h), t.y0[c] + (q > 2 ? h : 0.0), h)
        t.child[c] = Base.setindex(t.child[c], ch, q)
    end
    tree_insert!(t, ch, v, X, depth + 1)
end

function repulsion(t::QuadTree, X::Matrix{Float64}, v::Int, k2::Float64, θ::Float64, stack::Vector{Int})
    fx = fy = 0.0
    x, y = X[v, 1], X[v, 2]
    empty!(stack)
    push!(stack, 1)
    while !isempty(stack)
        c = pop!(stack)
        t.mass[c] == 0 && continue
        dx, dy = x - t.cx[c], y - t.cy[c]
        d = hypot(dx, dy)
        leaf = t.child[c] == (0, 0, 0, 0)
        if leaf || t.side[c] / max(d, 1e-12) < θ
            leaf && t.point[c] == v && t.mass[c] == 1 && continue
            if d < 1e-9
                # a node on top of others: a small push in a fixed direction
                fx += 1e-3 * v
                continue
            end
            f = k2 * t.mass[c] / d^2
            fx += f * dx
            fy += f * dy
        else
            for ch in t.child[c]
                ch == 0 || push!(stack, ch)
            end
        end
    end
    fx, fy
end

# ---- rings, columns and trees ----

function concentric_layout(g::Network, center, by, rings::Int)
    n = nnodes(g)
    level = if center !== nothing
        lv = bfs_levels(g, nodeid(g, center), :all)
        far = maximum(lv; init = 0) + 1
        [l < 0 ? far : l for l in lv]
    elseif by !== nothing
        vals = by isa Measure ? Float64.(parent(compute(by, g))) : Float64.(collect(by))
        length(vals) == n || throw(TiesError("`by` has $(length(vals)) values for $n nodes"))
        rings >= 1 || throw(TiesError("`rings` is 1 or more; got $rings"))
        order = sortperm(vals; rev = true, alg = MergeSort)
        lv = zeros(Int, n)
        for (r, v) in enumerate(order)
            lv[v] = min(rings - 1, (r - 1) * rings ÷ n)
        end
        lv
    else
        throw(TiesError("`:concentric` needs `center`, a node's key, or `by`, a measure or a vector of values"))
    end
    X = zeros(n, 2)
    angle = zeros(n)
    ptr, nbr = simple_view(g)
    for l in 0:maximum(level; init = 0)
        ring = findall(==(l), level)
        isempty(ring) && continue
        # each node at the mean angle of its neighbours on inner rings, then spread evenly in that order
        want = map(ring) do v
            s = c = 0.0
            for q in ptr[v]:ptr[v+1]-1
                u = Int(nbr[q])
                level[u] < l || continue
                s += sin(angle[u])
                c += cos(angle[u])
            end
            s == 0 && c == 0 ? 0.0 : atan(s, c)
        end
        perm = sortperm(want; alg = MergeSort)
        ord = ring[perm]
        # the ring turned so that its nodes sit, on average, nearest the angles they want
        m = length(ord)
        tsin = tcos = 0.0
        for (i, w) in enumerate(want[perm])
            d = w - 2π * (i - 1) / m
            tsin += sin(d)
            tcos += cos(d)
        end
        turn = l == 0 || (tsin == 0 && tcos == 0) ? 0.0 : atan(tsin, tcos)
        # about a node, the first ring is that node alone; by a measure, the first ring is a ring
        r = center === nothing ? l + 1 : l
        for (i, v) in enumerate(ord)
            angle[v] = 2π * (i - 1) / m + turn
            X[v, 1] = r * cos(angle[v])
            X[v, 2] = r * sin(angle[v])
        end
    end
    X
end

"Each node's place among its column's, by repeated barycentres of its partners (two-layer crossing reduction)."
function twomode_layout(g::Network)
    n = nnodes(g)
    n1 = firstmode(g)
    ptr, nbr = simple_view(g)
    pos = zeros(n)
    for v in 1:n1
        pos[v] = v
    end
    for v in n1+1:n
        pos[v] = v - n1
    end
    best = pos
    bestc = typemax(Int)
    for sweep in 1:24
        side = isodd(sweep) ? (n1+1:n) : (1:n1)
        bary = [begin
            s = 0.0; c = 0
            for q in ptr[v]:ptr[v+1]-1
                s += pos[nbr[q]]; c += 1
            end
            c == 0 ? pos[v] : s / c
        end for v in side]
        ord = collect(side)[sortperm(bary; alg = MergeSort)]
        for (i, v) in enumerate(ord)
            pos[v] = i
        end
        cr = crossings_two(ptr, nbr, pos, n1)
        if cr < bestc
            bestc = cr
            best = copy(pos)
        end
    end
    # both columns span the same height; the gap between them grows with the taller one
    h1, h2 = max(n1 - 1, 1), max(n - n1 - 1, 1)
    gap = 0.6 * max(n1, n - n1)
    X = zeros(n, 2)
    for v in 1:n
        X[v, 1] = v <= n1 ? 0.0 : gap
        X[v, 2] = v <= n1 ? -(best[v] - 1) * max(h1, h2) / h1 : -(best[v] - 1) * max(h1, h2) / h2
    end
    X
end

# Crossings between two columns: pairs of ties whose ends are in opposite orders. With the ties
# sorted by their first end and then their second, those are the pairs whose second ends are out of
# order: inversions, which a merge sort counts in O(m log m).
function crossings_two(ptr, nbr, pos, n1)
    ties = Tuple{Float64,Float64}[]
    for v in 1:n1, q in ptr[v]:ptr[v+1]-1
        push!(ties, (pos[v], pos[nbr[q]]))
    end
    sort!(ties)
    seconds = last.(ties)
    count_inversions!(seconds, similar(seconds), 1, length(seconds))
end

"The pairs i < j of `a[lo:hi]` with a[i] > a[j], counted by a merge sort that leaves them sorted; `tmp` is working space."
function count_inversions!(a::Vector{Float64}, tmp::Vector{Float64}, lo::Int, hi::Int)
    lo >= hi && return 0
    mid = (lo + hi) >>> 1
    c = count_inversions!(a, tmp, lo, mid) + count_inversions!(a, tmp, mid + 1, hi)
    i, j, k = lo, mid + 1, lo
    @inbounds while i <= mid && j <= hi
        if a[i] <= a[j]
            tmp[k] = a[i]
            i += 1
        else
            tmp[k] = a[j]
            j += 1
            c += mid - i + 1                  # a[j] passes everything left in the first half
        end
        k += 1
    end
    @inbounds while i <= mid
        tmp[k] = a[i]
        i += 1
        k += 1
    end
    @inbounds while j <= hi
        tmp[k] = a[j]
        j += 1
        k += 1
    end
    copyto!(a, lo, tmp, lo, hi - lo + 1)
    c
end

function tree_root(g::Network, root)
    root === nothing || return nodeid(g, root)
    if g.directed
        r = findfirst(v -> indeg(g, v) == 0 && outdeg(g, v) > 0, 1:nnodes(g))
        r === nothing || return r
    end
    central_node(g)
end

"""
A central node: the middle of a longest shortest path, found by two
breadth-first searches (exactly a tree's centre), in the component of the
node of highest degree.
"""
function central_node(g::Network)
    ptr, nbr = simple_view(g)
    n = nnodes(g)
    start = argmax(v -> (ptr[v+1] - ptr[v], -v), 1:n)
    lp = ptr
    ln = Int32.(nbr)
    d = zeros(Int, n)
    queue = Int[]
    bfs_steps!(d, lp, ln, start, queue)
    u = argmax(v -> (d[v], -v), 1:n)
    bfs_steps!(d, lp, ln, u, queue)
    w = argmax(v -> (d[v], -v), 1:n)
    # walk back from w towards u half the way
    steps = d[w] ÷ 2
    v = w
    for _ in 1:steps
        for k in ptr[v]:ptr[v+1]-1
            x = Int(nbr[k])
            if d[x] == d[v] - 1
                v = x
                break
            end
        end
    end
    v
end

function tree_layout(g::Network, root, radial::Bool)
    n = nnodes(g)
    ptr, nbr = g.directed && root === nothing && any(v -> indeg(g, v) == 0, 1:n) ? (g.outptr, g.outnbr) : simple_view(g)
    X = zeros(n, 2)
    placed = falses(n)
    leaf_at = 0.0
    trees = Tuple{Vector{Int},Vector{Int},Vector{Int}}[]     # each tree's nodes in BFS order, parents, depths
    roots = [tree_root(g, root)]
    for v in 1:n
        push!(roots, v)
    end
    for r in roots
        placed[r] && continue
        order = [r]
        parentof = Dict(r => 0)
        depth = Dict(r => 0)
        placed[r] = true
        head = 1
        while head <= length(order)
            v = order[head]
            head += 1
            for q in ptr[v]:ptr[v+1]-1
                u = Int(nbr[q])
                placed[u] && continue
                placed[u] = true
                push!(order, u)
                parentof[u] = v
                depth[u] = depth[v] + 1
            end
        end
        push!(trees, (order, [parentof[v] for v in order], [depth[v] for v in order]))
    end
    # leaves in order, left to right; each parent over the middle of its children
    for (order, par, dep) in trees
        index = Dict(v => i for (i, v) in enumerate(order))
        kids = [Int[] for _ in order]
        for (i, p) in enumerate(par)
            p == 0 || push!(kids[index[p]], i)
        end
        xs = zeros(length(order))
        # depth first, children in order: a leaf takes the next place, a parent the middle of its children's
        stack = [(1, false)]
        while !isempty(stack)
            i, done = pop!(stack)
            if isempty(kids[i])
                xs[i] = leaf_at
                leaf_at += 1
            elseif done
                xs[i] = (xs[kids[i][1]] + xs[kids[i][end]]) / 2
            else
                push!(stack, (i, true))
                for c in Iterators.reverse(kids[i])
                    push!(stack, (c, false))
                end
            end
        end
        for (i, v) in enumerate(order)
            X[v, 1] = xs[i]
            X[v, 2] = -dep[i]
        end
        leaf_at += 1
    end
    radial || return X
    # levels on circles: a leaf's share of the turn, a level's radius. Several trees hang from a
    # centre that no node holds, their roots on the first circle: at the centre they would share a point.
    total = max(leaf_at - 1, 1)
    out = length(trees) > 1 ? 1 : 0
    Y = zeros(n, 2)
    for v in 1:n
        θ = 2π * X[v, 1] / total
        r = out - X[v, 2]
        Y[v, 1] = r * cos(θ)
        Y[v, 2] = r * sin(θ)
    end
    Y
end

"""
Sugiyama's layered layout: a depth-first search reverses the ties that close
cycles; each node's layer is the longest path to it; ties across several
layers pass through dummy nodes; sweeps of barycentres down and up order each
layer; a node sits at its place in its layer, the layer centred.
"""
function layered_layout(g::Network)
    n = nnodes(g)
    # ties as directed pairs, self-ties left out; an undirected network points away from its first node
    out = [Int[] for _ in 1:n]
    if g.directed
        for v in 1:n, k in outrange(g, v)
            u = Int(g.outnbr[k])
            u != v && push!(out[v], u)
        end
    else
        lv = bfs_levels(g, tree_root(g, nothing), :all)
        for v in 1:n, k in outrange(g, v)
            u = Int(g.outnbr[k])
            (u != v && (lv[u] > lv[v] || (lv[u] == lv[v] && u > v) || lv[v] < 0 && u > v)) && push!(out[v], u)
        end
    end
    # 1. break cycles: reverse the ties a depth-first search finds pointing back
    state = zeros(Int8, n)
    edges = Tuple{Int,Int}[]
    for s in 1:n
        state[s] == 0 || continue
        stack = [(s, 1)]
        state[s] = 1
        while !isempty(stack)
            v, i = stack[end]
            if i > length(out[v])
                state[v] = 2
                pop!(stack)
                continue
            end
            stack[end] = (v, i + 1)
            u = out[v][i]
            if state[u] == 1
                push!(edges, (u, v))           # a back tie, turned round
            else
                push!(edges, (v, u))
                state[u] == 0 && (state[u] = 1; push!(stack, (u, 1)))
            end
        end
    end
    unique!(edges)
    # 2. layers: the longest path to each node
    indegree = zeros(Int, n)
    succ = [Int[] for _ in 1:n]
    for (a, b) in edges
        push!(succ[a], b)
        indegree[b] += 1
    end
    layer = zeros(Int, n)
    queue = [v for v in 1:n if indegree[v] == 0]
    head = 1
    while head <= length(queue)
        v = queue[head]
        head += 1
        for u in succ[v]
            layer[u] = max(layer[u], layer[v] + 1)
            indegree[u] -= 1
            indegree[u] == 0 && push!(queue, u)
        end
    end
    # 3. dummy nodes for long ties
    nodes_in = [Int[] for _ in 0:maximum(layer; init = 0)]
    lay = copy(layer)
    up = [Int[] for _ in 1:n]          # each node's neighbours a layer up
    total = n
    for (a, b) in edges
        prev = a
        for l in layer[a]+1:layer[b]-1
            total += 1
            push!(lay, l)
            push!(up, Int[])
            push!(up[total], prev)
            prev = total
        end
        push!(up[b], prev)
    end
    for v in 1:total
        push!(nodes_in[lay[v]+1], v)
    end
    down = [Int[] for _ in 1:total]
    for v in 1:total, u in up[v]
        push!(down[u], v)
    end
    # 4. order within layers by barycentres, sweeping down and up
    pos = zeros(Float64, total)
    for L in nodes_in, (i, v) in enumerate(L)
        pos[v] = i
    end
    for sweep in 1:24
        downward = isodd(sweep)
        range_ = downward ? (2:length(nodes_in)) : (length(nodes_in)-1:-1:1)
        for li in range_
            L = nodes_in[li]
            bary = [begin
                nb = downward ? up[v] : down[v]
                isempty(nb) ? pos[v] : sum(pos[u] for u in nb) / length(nb)
            end for v in L]
            nodes_in[li] = L[sortperm(bary; alg = MergeSort)]
            for (i, v) in enumerate(nodes_in[li])
                pos[v] = i
            end
        end
    end
    width = maximum(length, nodes_in; init = 1)
    X = zeros(n, 2)
    for L in nodes_in, (i, v) in enumerate(L)
        v <= n || continue
        X[v, 1] = i - (length(L) + 1) / 2 + (width + 1) / 2
        X[v, 2] = -lay[v] * 1.5
    end
    X
end

function given_layout(g::Network, x, y)
    (x === nothing || y === nothing) && throw(TiesError("`:given` needs `x` and `y`: node attributes' names, or vectors in node order"))
    col(c) = c isa Symbol ? attribute(g, c) : collect(c)
    xs, ys = col(x), col(y)
    length(xs) == length(ys) == nnodes(g) || throw(TiesError("`x` and `y` need a value for each of the $(nnodes(g)) nodes"))
    any(ismissing, xs) || any(ismissing, ys) ? throw(TiesError("`x` and `y` have missing values")) : nothing
    hcat(Float64.(xs), Float64.(ys))
end

"Each community laid out by stress on its own, and the groups packed in rows, largest first."
function groups_layout(g::Network, seed, tally::Rounds = Rounds(0, 0))
    n = nnodes(g)
    p = parent(communities(g; seed))
    start, members = grouped(p, maximum(p; init = 0))
    ptr, nbr = simple_view(g)
    local_id = zeros(Int, n)
    rng = Random.Xoshiro(seed)
    groups = Vector{Int}[]
    boxes = Matrix{Float64}[]
    for c in sortperm(diff(start); rev = true, alg = MergeSort)
        idx = members[start[c]:start[c+1]-1]
        lp, ln = induced_lists(ptr, nbr, idx, local_id)
        large = length(idx) > 2000
        P = piecewise(lp, ln, large ? :sparsestress : :stress, large ? 100 : 300, 1e-5, 50, rng, tally)
        P .-= minimum(P; dims = 1)
        push!(groups, idx)
        push!(boxes, P)
    end
    # shelves: groups left to right, a new row when the row is as wide as the largest group is tall times three
    X = zeros(n, 2)
    rowwidth = 3 * maximum(b -> maximum(view(b, :, 2); init = 0.0), boxes; init = 1.0) + 3
    x0, y0, rowh = 0.0, 0.0, 0.0
    for (idx, P) in zip(groups, boxes)
        w, h = maximum(view(P, :, 1); init = 0.0), maximum(view(P, :, 2); init = 0.0)
        if x0 > 0 && x0 + w > rowwidth
            x0 = 0.0
            y0 -= rowh + 1.5
            rowh = 0.0
        end
        for (a, v) in enumerate(idx)
            X[v, 1] = x0 + P[a, 1]
            X[v, 2] = y0 - h + P[a, 2]
        end
        x0 += w + 1.5
        rowh = max(rowh, h)
    end
    X
end

"""
After Nocaj, Ortmann and Brandes (2015): the ties of each node most embedded
in triangles (by the Jaccard overlap of their ends' neighbours, each node's
top quarter), with a maximum spanning forest of overlap so no piece is cut
off, laid out by stress; the other ties are drawn but do not pull.
"""
function backbone_layout(g::Network, iterations::Int, tol::Float64, seed, tally::Rounds = Rounds(0, 0))
    n = nnodes(g)
    ptr, nbr = simple_view(g)
    src = Int[]
    dst = Int[]
    ov = Float64[]
    for v in 1:n, q in ptr[v]:ptr[v+1]-1
        u = Int(nbr[q])
        u > v || continue
        s = count_among(Int32.(nbr[ptr[u]:ptr[u+1]-1]), v, ptr, nbr)
        du, dv = ptr[u+1] - ptr[u], ptr[v+1] - ptr[v]
        push!(src, v); push!(dst, u)
        push!(ov, s / max(du + dv - 2 - s, 1))
    end
    keep = falses(length(src))
    byend = [Int[] for _ in 1:n]
    for i in eachindex(src)
        push!(byend[src[i]], i)
        push!(byend[dst[i]], i)
    end
    for v in 1:n
        list = sort(byend[v]; by = i -> -ov[i], alg = MergeSort)
        for j in 1:min(length(list), max(1, ceil(Int, length(list) / 4)))
            keep[list[j]] = true
        end
    end
    keep .|= spanning_keep(n, Id.(src), Id.(dst), ov)
    b = assemble(RowFilter(Id.(src[keep]), Id.(dst[keep]), nothing, false), n, false, nothing, g.keys, g.key,
                 Pair{Symbol,AbstractVector}[], Pair{Symbol,AbstractVector}[], nothing, g.endpoints, :weight, g.sink, derived_report(g, "backbone for a layout"))
    bptr, bnbr = simple_view(b)
    piecewise(bptr, bnbr, n <= 2000 ? :stress : :sparsestress, n <= 2000 ? iterations : 200, tol, 50, Random.Xoshiro(seed), tally)
end

# ---- orders for matrices ----

"""
    seriate(g; by = :communities)

An order of the nodes for drawing the adjacency matrix, in which nodes tied
to each other sit near each other: each node's place, from 1.

- `:communities`: [`communities`](@ref) in order of size, each group's nodes by
  degree, highest first.
- `:spectral`: by the Fiedler vector, the eigenvector of the Laplacian's
  second smallest eigenvalue (Atkins, Boman and Hendrickson 1998), within
  each component; up to 5,000 nodes.
- `:rcm`: reverse Cuthill–McKee, which keeps ties near the diagonal.
- `:degree`: highest degree first.
"""
@measure seriate (:by, :seed)

defaultname(::Measure{:seriate}) = :order

function compute(m::Measure{:seriate}, g::Network)
    by = opt(m, :by, :communities)
    n = nnodes(g)
    ptr, nbr = simple_view(g)
    deg = [ptr[v+1] - ptr[v] for v in 1:n]
    order = if by === :degree
        sortperm(deg; rev = true, alg = MergeSort)
    elseif by === :communities
        p = parent(communities(g; seed = opt(m, :seed, 1)))
        sz = zeros(Int, maximum(p; init = 0))
        for c in p
            sz[c] += 1
        end
        sortperm(collect(1:n); by = v -> (-sz[p[v]], p[v], -deg[v], v))
    elseif by === :rcm
        rcm_order(ptr, nbr, deg)
    elseif by === :spectral
        n <= 5000 || throw(TiesError("spectral seriation is for up to 5,000 nodes; this network has $(thousands(n)): use `by = :rcm`"))
        spectral_order(ptr, nbr, deg)
    else
        throw(TiesError("`by` is :communities, :spectral, :rcm or :degree; got $(repr(by))"))
    end
    rank = zeros(Int, n)
    for (i, v) in enumerate(order)
        rank[v] = i
    end
    scores(rank, defaultname(m), Note[note("order", ":$by", "seriate-by", "")], g)
end

"Reverse Cuthill–McKee: breadth-first from a node of least degree, neighbours by degree, reversed."
function rcm_order(ptr, nbr, deg)
    n = length(deg)
    seen = falses(n)
    order = Int[]
    for s in sortperm(deg; alg = MergeSort)
        seen[s] && continue
        seen[s] = true
        push!(order, s)
        head = length(order)
        while head <= length(order)
            v = order[head]
            head += 1
            nb = [Int(nbr[q]) for q in ptr[v]:ptr[v+1]-1 if !seen[nbr[q]]]
            sort!(nb; by = u -> (deg[u], u))
            for u in nb
                seen[u] || (seen[u] = true; push!(order, u))
            end
        end
    end
    reverse!(order)
end

function spectral_order(ptr, nbr, deg)
    n = length(deg)
    start, members = piece_members(ptr, nbr)
    order = Int[]
    local_id = zeros(Int, n)
    for c in sortperm(diff(start); rev = true, alg = MergeSort)
        idx = members[start[c]:start[c+1]-1]
        if length(idx) <= 2
            append!(order, idx)
            continue
        end
        for (a, v) in enumerate(idx)
            local_id[v] = a
        end
        k = length(idx)
        L = zeros(k, k)
        for (a, v) in enumerate(idx), q in ptr[v]:ptr[v+1]-1
            b = local_id[nbr[q]]
            b > 0 || continue
            L[a, b] -= 1
            L[a, a] += 1
        end
        E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(L))
        f = E.vectors[:, 2]
        # a sign fixed by the first node, so the order does not flip from run to run
        j = findfirst(x -> abs(x) > 1e-9, f)
        j === nothing || f[j] < 0 || (f .*= -1)
        append!(order, idx[sortperm(f; alg = MergeSort)])
        for v in idx
            local_id[v] = 0
        end
    end
    order
end
