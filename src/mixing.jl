# Who ties to whom: assortativity, homophily, segregation and the rich club.

"""
    assortativity(g, x = :degree; nominal)

Newman's assortativity coefficient: the correlation, over ties, between a
value at one end and the value at the other (Newman 2002, 2003). `x` is
`:degree`, a node attribute's name or a vector in node order. In a directed
network, a tie's source contributes its value and its target its value, and
for degree the source's degree out and the target's degree in, as igraph's
`assortativity_degree`. Values that are not numbers, or `nominal = true`,
give the coefficient for categories: the share of ties within a category
beyond what chance would give, scaled so that 1 means every tie is within.
NaN when the values at either end do not vary over the ties.
"""
function assortativity(g::Network, x = :degree; nominal = nothing)
    n = nnodes(g)
    if x === :degree
        xs = Float64.(parent(degree(g; mode = g.directed ? :out : :all)))
        xt = Float64.(parent(degree(g; mode = g.directed ? :in : :all)))
        return pearson_over_ties(g, xs, xt)
    end
    vals = x isa Symbol ? attribute(g, x) : x
    length(vals) == n || throw(TiesError("`x` has $(length(vals)) values for $n nodes"))
    isnominal = nominal === nothing ? !(nonmissing(eltype(vals)) <: Real) : nominal
    any(ismissing, vals) && throw(TiesError("the values have missing entries"))
    if isnominal
        return nominal_over_ties(g, group_codes(g, collect(vals)))
    end
    v = Float64.(vals)
    pearson_over_ties(g, v, v)
end

function attribute(g::Network, name::Symbol)
    i = findfirst(p -> first(p) === name, g.attrs)
    i === nothing && throw(TiesError("no node attribute `$name`" * suggest(name, first.(g.attrs))))
    last(g.attrs[i])
end

# The correlation over ties of xs at the source and xt at the target; an
# undirected tie counts once each way. Two passes: the means, then the sums of
# squares and products about them. The means are found from the values less
# the first tie's, so a value that never varies has deviations of exactly 0
# and the coefficient is NaN (0/0), not a ratio of rounding errors.
function pearson_over_ties(g::Network, xs::Vector{Float64}, xt::Vector{Float64})
    n = nnodes(g)
    x0 = y0 = sx = sy = 0.0
    cnt = 0
    @inbounds for v in 1:n, k in outrange(g, v)
        w = g.outnbr[k]
        cnt == 0 && ((x0, y0) = (xs[v], xt[w]))
        sx += xs[v] - x0; sy += xt[w] - y0
        cnt += 1
    end
    cnt == 0 && return NaN
    mx, my = x0 + sx / cnt, y0 + sy / cnt
    sxx = syy = sxy = 0.0
    @inbounds for v in 1:n, k in outrange(g, v)
        a, b = xs[v] - mx, xt[g.outnbr[k]] - my
        sxx += a * a; syy += b * b; sxy += a * b
    end
    sxy / sqrt(sxx * syy)
end

function nominal_over_ties(g::Network, codes::Vector{Int})
    K = maximum(codes; init = 0)
    e = zeros(K, K)
    cnt = 0
    @inbounds for v in 1:nnodes(g), k in outrange(g, v)
        e[codes[v], codes[g.outnbr[k]]] += 1
        cnt += 1
    end
    e ./= cnt
    a = vec(sum(e; dims = 2))
    b = vec(sum(e; dims = 1))
    ab = sum(a .* b)
    (sum(e[i, i] for i in 1:K) - ab) / (1 - ab)
end

"""
    homophily(g, group; index = :ei)

Whether ties stay within groups. `group` is a node attribute's name or a
vector in node order. Self-ties are left out.

- `index = :ei`: Krackhardt and Stern's E–I index, (E − I)/(E + I) for E ties
  between groups and I within: −1 when every tie is within, 1 when every tie
  crosses.
- `index = :coleman`: Coleman's index for each group, a table: the share of
  the group's ties that stay inside, against the share expected were ties
  formed without regard to group (the group's share of the other nodes),
  scaled to run from −1 to 1.
"""
function homophily(g::Network, group; index::Symbol = :ei)
    codes = group_codes(g, group)
    K = maximum(codes; init = 0)
    within = zeros(Int, K)
    total = zeros(Int, K)
    I = E = 0
    @inbounds for v in 1:nnodes(g), k in outrange(g, v)
        w = Int(g.outnbr[k])
        w == v && continue
        !g.directed && w < v && continue
        same = codes[v] == codes[w]
        same ? (I += 1) : (E += 1)
        total[codes[v]] += 1
        same && (within[codes[v]] += 1)
        if !g.directed
            total[codes[w]] += 1
            same && (within[codes[w]] += 1)
        end
    end
    index === :ei && return (E - I) / (E + I)
    index === :coleman || throw(TiesError("`index` is :ei or :coleman; got $(repr(index))"))
    n = nnodes(g)
    sizes = zeros(Int, K)
    for c in codes
        sizes[c] += 1
    end
    labels = group isa Symbol ? attribute(g, group) : group
    names_ = similar(collect(labels), K)
    for (v, c) in enumerate(codes)
        names_[c] = labels[v]
    end
    obs = within ./ max.(total, 1)
    expd = (sizes .- 1) ./ (n - 1)
    idx = [total[c] == 0 ? NaN : obs[c] >= expd[c] ? (obs[c] - expd[c]) / (1 - expd[c]) : (obs[c] - expd[c]) / expd[c] for c in 1:K]
    materialise(g, Pair{Symbol,AbstractVector}[:group => names_, :nodes => sizes, :ties => total, :within => obs,
                                               :expected => expd, :coleman => idx])
end

"""
    segregation(g, group; index = :freeman)

How segregated the groups are.

- `index = :freeman`: Freeman's (1978) index for the network, one less the
  ratio of ties between groups to the number expected were ties formed
  without regard to group: 0 under random mixing, 1 when no tie crosses,
  below 0 when ties cross more than chance would have them.
- `index = :spectral`: Echenique and Fryer's (2007) spectral segregation
  index for each node. Within each group, ties among its members are weighted
  by one over each member's degree; each component of these ties has a
  leading eigenvalue (the component's segregation) and an eigenvector, scaled
  so that the members' mean is that eigenvalue. 1 for a group that ties only
  inside itself; 0 for a member with no tie inside. Direction is ignored.
"""
function segregation(g::Network, group; index::Symbol = :freeman)
    codes = group_codes(g, group)
    n = nnodes(g)
    if index === :freeman
        K = maximum(codes; init = 0)
        sizes = zeros(Int, K)
        for c in codes
            sizes[c] += 1
        end
        cross = total = 0
        @inbounds for v in 1:n, k in outrange(g, v)
            w = Int(g.outnbr[k])
            w == v && continue
            !g.directed && w < v && continue
            total += 1
            codes[v] != codes[w] && (cross += 1)
        end
        pexp = 1 - sum(s * (s - 1) for s in sizes) / (n * (n - 1))
        return 1 - (cross / total) / pexp
    end
    index === :spectral || throw(TiesError("`index` is :freeman or :spectral; got $(repr(index))"))
    spectral_segregation(g, codes)
end

function spectral_segregation(g::Network, codes::Vector{Int})
    ptr, nbr = simple_view(g)
    n = nnodes(g)
    deg = [ptr[v+1] - ptr[v] for v in 1:n]
    # components of the ties within groups
    parent_ = collect(1:n)
    find(x) = (while parent_[x] != x; parent_[x] = parent_[parent_[x]]; x = parent_[x]; end; x)
    for v in 1:n, k in ptr[v]:ptr[v+1]-1
        w = Int(nbr[k])
        codes[v] == codes[w] || continue
        a, b = find(v), find(w)
        a == b || (parent_[max(a, b)] = min(a, b))
    end
    comp = [find(v) for v in 1:n]
    members = Dict{Int,Vector{Int}}()
    for v in 1:n
        push!(get!(members, comp[v], Int[]), v)
    end
    ssi = zeros(n)
    tol, maxiter = 1e-13, 100_000
    rounds, worst = 0, 0.0                                # of the component that took longest, and the one that settled least
    for (_, mem) in members
        length(mem) == 1 && continue
        local_ = Dict(v => i for (i, v) in enumerate(mem))
        x = ones(length(mem))
        y = similar(x)
        lambda = 0.0
        iters, change = 0, Inf
        while iters < maxiter
            iters += 1
            fill!(y, 0.0)
            for (i, v) in enumerate(mem), k in ptr[v]:ptr[v+1]-1
                j = get(local_, Int(nbr[k]), 0)
                j == 0 || (y[i] += x[j] / deg[v])
            end
            y .+= x                                       # shifted, as in leading_vector
            mx = maximum(y)
            y ./= mx
            change = maximum(abs.(y .- x))
            x, y = y, x
            lambda = mx - 1
            change < tol && break
        end
        rounds, worst = max(rounds, iters), max(worst, change)
        x .*= lambda / (sum(x) / length(x))
        ssi[mem] .= x
    end
    notes = Note[note("direction", "ignored", "segregation-undirected", "ties read as undirected")]
    rounds > 0 && append!(notes, convergence_notes("segregation", "largest change, in the component that settled least,", rounds, worst, tol, maxiter))
    Scores(ssi, :segregation, notes, g.keys)
end

"""
    richclub(g; normalise = false, draws = 20, seed = 1)

The rich-club coefficient φ(k) for each degree k: the density of ties among
the nodes of degree more than k (Zhou and Mondragón 2004), direction ignored.
A table with `k`, `nodes`, `ties` and `coefficient`. With `normalise = true`,
also the mean coefficient over `draws` networks with the same degrees, drawn
by swapping the ends of pairs of ties, and their ratio (Colizza et al. 2006).
"""
function richclub(g::Network; normalise::Bool = false, draws::Int = 20, seed::Int = 1)
    ptr, nbr = simple_view(g)
    phi, nk, ek = richclub_curve(ptr, nbr)
    K = length(phi)
    cols = Pair{Symbol,AbstractVector}[:k => collect(0:K-1), :nodes => nk, :ties => ek, :coefficient => phi]
    if normalise
        null = zeros(K)
        rng = Random.Xoshiro(seed)
        for _ in 1:draws
            p2, n2 = rewired(ptr, nbr, rng, 10)
            phi2, _, _ = richclub_curve(p2, n2)
            null .+= phi2[1:K]
        end
        null ./= draws
        push!(cols, :null => null)
        push!(cols, :normalised => phi ./ null)
    end
    materialise(g, cols)
end

function richclub_curve(ptr::Vector{Int}, nbr::Vector{Id})
    n = length(ptr) - 1
    deg = [ptr[v+1] - ptr[v] for v in 1:n]
    K = maximum(deg; init = 0)
    nk = zeros(Int, K)
    ek = zeros(Int, K)
    for v in 1:n
        for k in 0:deg[v]-1
            nk[k+1] += 1
        end
        for kk in ptr[v]:ptr[v+1]-1
            w = Int(nbr[kk])
            w > v || continue
            m = min(deg[v], deg[w])          # the tie stays in every club of degree below both ends'
            for k in 0:m-1
                ek[k+1] += 1
            end
        end
    end
    phi = [nk[i] < 2 ? NaN : 2ek[i] / (nk[i] * (nk[i] - 1)) for i in 1:K]
    phi, nk, ek
end

"""
A network with the same degrees, by double-edge swaps (Maslov and Sneppen
2002): `q` swaps a tie on average, each refused if it would make a self-tie
or a repeated tie.
"""
function rewired(ptr::Vector{Int}, nbr::Vector{Id}, rng, q::Int)
    n = length(ptr) - 1
    edges = Tuple{Int,Int}[]
    for v in 1:n, k in ptr[v]:ptr[v+1]-1
        w = Int(nbr[k])
        w > v && push!(edges, (v, w))
    end
    m = length(edges)
    present = Set{Tuple{Int,Int}}(edges)
    for _ in 1:q*m
        m < 2 && break
        i, j = rand(rng, 1:m), rand(rng, 1:m)
        i == j && continue
        a, b = edges[i]
        c, d = edges[j]
        rand(rng, Bool) && ((c, d) = (d, c))
        (a == d || c == b) && continue
        e1, e2 = minmax(a, d), minmax(c, b)
        (e1 in present || e2 in present) && continue
        delete!(present, edges[i]); delete!(present, edges[j])
        push!(present, e1); push!(present, e2)
        edges[i], edges[j] = e1, e2
    end
    deg = zeros(Int, n)
    for (a, b) in edges
        deg[a] += 1; deg[b] += 1
    end
    p2 = vcat(1, 1 .+ cumsum(deg))
    n2 = Vector{Id}(undef, 2m)
    cur = p2[1:n]
    for (a, b) in edges
        n2[cur[a]] = b; cur[a] += 1
        n2[cur[b]] = a; cur[b] += 1
    end
    for v in 1:n
        sort!(view(n2, p2[v]:p2[v+1]-1))
    end
    p2, n2
end
