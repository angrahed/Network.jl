# Economic complexity, on a two-mode network of places (the first mode) and
# products (the second), weighted by the value of what each place exports or
# produces: revealed comparative advantage, the complexity indices of Hidalgo
# and Hausmann (2009), fitness (Tacchella et al. 2012), and the product space
# and relatedness of Hidalgo et al. (2007). The definitions follow the Growth
# Lab's `ecomplexity` package.

"The tie's value over what the place's share of world trade would give it: weighted ties, by tie entry, NaN for a self-tie."
function rca_entries(g::Network)
    g.modes === nothing && throw(TiesError("revealed comparative advantage needs a two-mode network of places and products: `network(table; modes = (:country, :product), weight = :value)`"))
    isweighted(g) || throw(TiesError("revealed comparative advantage needs weights, such as export values"))
    any(x -> x < 0, g.outw) && throw(TiesError("revealed comparative advantage needs weights of 0 or more"))
    n = nnodes(g)
    s = zeros(n)
    @inbounds for v in 1:n, k in outrange(g, v)
        s[v] += Float64(g.outw[k])
    end
    n1 = firstmode(g)
    world = 0.0
    for v in 1:n1
        world += s[v]
    end
    out = Vector{Float64}(undef, length(g.outnbr))
    @inbounds for v in 1:n, k in outrange(g, v)
        u = Int(g.outnbr[k])
        c, p = v <= n1 ? (v, u) : (u, v)
        out[k] = (Float64(g.outw[k]) / s[c]) / (s[p] / world)
    end
    out
end

"""
    rca(g)

Balassa's revealed comparative advantage of each tie of a two-mode network of
places and products: the product's share of the place's exports over its share
of world exports, (x_cp / x_c) / (x_p / x). Above 1, the place exports more of
the product than its size predicts. A tie measure: `ties(g, rca())`.
"""
@measure rca ()
level(::Measure{:rca}) = :tie

function compute(m::Measure{:rca}, g::Network)
    r = rca_entries(g)
    Scores(r[tie_entries(g)], :rca, Note[], tie_labels(g))
end

"""
The presence matrix as each node's partners: place c has product p when its
RCA is at least `threshold` (or, unweighted, when they are tied).
"""
function presence(g::Network, threshold::Real)
    g.modes === nothing && throw(TiesError("economic complexity needs a two-mode network of places and products: `network(table; modes = (:country, :product), weight = :value)`"))
    n = nnodes(g)
    n1 = firstmode(g)
    r = isweighted(g) ? rca_entries(g) : nothing
    has(k) = r === nothing || r[k] >= threshold
    # places' products and products' places, as CSR on mode-local ids
    cptr = zeros(Int, n1 + 1)
    pptr = zeros(Int, n - n1 + 1)
    for v in 1:n1, k in outrange(g, v)
        if has(k)
            cptr[v+1] += 1
            pptr[Int(g.outnbr[k])-n1+1] += 1
        end
    end
    cptr[1] = 1
    pptr[1] = 1
    cumsum!(cptr, cptr)
    cumsum!(pptr, pptr)
    cnbr = Vector{Int}(undef, cptr[end] - 1)
    pnbr = Vector{Int}(undef, pptr[end] - 1)
    pat = pptr[1:end-1]
    for v in 1:n1
        at = cptr[v]
        for k in outrange(g, v)
            has(k) || continue
            p = Int(g.outnbr[k]) - n1
            cnbr[at] = p
            at += 1
            pnbr[pat[p]] = v
            pat[p] += 1
        end
    end
    n1, n - n1, cptr, cnbr, pptr, pnbr
end

"""
    complexity(g; method = :eigenvector, threshold = 1, iterations = 100)

The complexity of places and products in a two-mode network of places (the
first mode) and products (the second), weighted by export or production
values. A place has a product when its [`rca`](@ref) is at least `threshold`;
in an unweighted network, when they are tied.

- `method = :eigenvector`: the economic complexity index of places and the
  product complexity index of products (Hidalgo and Hausmann 2009), from the
  eigenvector of the second largest eigenvalue of the matrix that links places
  through the products they share. Places are standardised to mean 0 and
  standard deviation 1, and products on the same scale, so that a place's
  index is the mean of its products'; the sign makes the index rise with
  diversity. As the Growth Lab's `ecomplexity` computes it.
- `:fitness`: Tacchella et al.'s (2012) fitness of places and complexity of
  products, by `iterations` rounds from 1, each normalised to mean 1.

A place with no products, or a product no place has, gets NaN.
"""
@measure complexity (:method, :threshold, :iterations)

function compute(m::Measure{:complexity}, g::Network)
    method = opt(m, :method, :eigenvector)
    method in (:eigenvector, :fitness) || throw(TiesError("`method` is :eigenvector or :fitness; got $(repr(method))"))
    threshold = opt(m, :threshold, 1)
    nc, np, cptr, cnbr, pptr, pnbr = presence(g, threshold)
    diversity = [cptr[c+1] - cptr[c] for c in 1:nc]
    ubiquity = [pptr[p+1] - pptr[p] for p in 1:np]
    notes = Note[]
    isweighted(g) && push!(notes, note("presence", "rca ≥ $threshold", "complexity-presence", "a place has a product when its revealed comparative advantage reaches the threshold"))
    out = if method === :eigenvector
        eci, pci, λ = complexity_indices(nc, np, cptr, cnbr, pptr, pnbr, diversity, ubiquity)
        push!(notes, note("eigenvalue", Printf.@sprintf("%.6g", λ), "complexity-eigenvalue", "the second largest, whose eigenvector gives the indices"))
        vcat(eci, pci)
    else
        iters = Int(opt(m, :iterations, 100))
        iters >= 1 || throw(TiesError("`iterations` is 1 or more; got $iters"))
        F, Q = fitness_iterate(nc, np, cptr, cnbr, pptr, pnbr, diversity, ubiquity, iters)
        push!(notes, note("iterations", iters, "complexity-iterations", "fitness from 1, normalised to mean 1 each round"))
        vcat(F, Q)
    end
    drop = count(==(0), diversity) + count(==(0), ubiquity)
    drop > 0 && push!(notes, note("undefined", thousands(drop), "complexity-undefined", "places with no product or products no place has: NaN"))
    scores(out, defaultname(m), notes, g)
end

function complexity_indices(nc, np, cptr, cnbr, pptr, pnbr, dv, ub)
    cs = findall(>(0), dv)
    ps = findall(>(0), ub)
    C, P = length(cs), length(ps)
    ci = zeros(Int, nc)
    ci[cs] = 1:C
    pidx = zeros(Int, np)
    pidx[ps] = 1:P
    (C >= 2 && P >= 2) || return fill(NaN, nc), fill(NaN, np), NaN
    bytes = 8.0 * min(C, P)^2 * 3
    check_budget(bytes, "the complexity indices' $(min(C, P)) × $(min(C, P)) matrix", "", nothing)
    d = Float64.(dv[cs])
    u = Float64.(ub[ps])
    # The symmetric form of the smaller of the two matrices; its eigenvectors give both.
    kp = if C <= P
        S = zeros(C, C)
        for p in ps, a in pptr[p]:pptr[p+1]-1, b in pptr[p]:pptr[p+1]-1
            i, j = ci[pnbr[a]], ci[pnbr[b]]
            S[i, j] += 1 / ub[p]
        end
        for i in 1:C, j in 1:C
            S[i, j] /= sqrt(d[i] * d[j])
        end
        E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(S))
        λ = E.values[end-1]
        x = E.vectors[:, end-1] ./ sqrt.(d)                  # an eigenvector of D⁻¹ M U⁻¹ Mᵀ
        y = zeros(P)
        for p in ps, a in pptr[p]:pptr[p+1]-1
            y[pidx[p]] += x[ci[pnbr[a]]]
        end
        (y ./ u, λ)
    else
        S = zeros(P, P)
        for c in cs, a in cptr[c]:cptr[c+1]-1, b in cptr[c]:cptr[c+1]-1
            i, j = pidx[cnbr[a]], pidx[cnbr[b]]
            S[i, j] += 1 / dv[c]
        end
        for i in 1:P, j in 1:P
            S[i, j] /= sqrt(u[i] * u[j])
        end
        E = LinearAlgebra.eigen(LinearAlgebra.Symmetric(S))
        (E.vectors[:, end-1] ./ sqrt.(u), E.values[end-1])
    end
    y, λ = kp
    # a place's raw index is the mean of its products'
    kc = zeros(C)
    for c in cs
        s = 0.0
        for a in cptr[c]:cptr[c+1]-1
            s += y[pidx[cnbr[a]]]
        end
        kc[ci[c]] = s / dv[c]
    end
    sgn = pearson(d, kc) < 0 ? -1.0 : 1.0
    kc .*= sgn
    y .*= sgn
    μ = sum(kc) / C
    σ = sqrt(sum(abs2, kc .- μ) / C)
    eci = fill(NaN, nc)
    pci = fill(NaN, np)
    eci[cs] = (kc .- μ) ./ σ
    pci[ps] = (y .- μ) ./ σ
    eci, pci, λ
end

function pearson(a::Vector{Float64}, b::Vector{Float64})
    ma, mb = sum(a) / length(a), sum(b) / length(b)
    sab = sum((a .- ma) .* (b .- mb))
    sab / sqrt(sum(abs2, a .- ma) * sum(abs2, b .- mb))
end

function fitness_iterate(nc, np, cptr, cnbr, pptr, pnbr, dv, ub, iters)
    F = [d > 0 ? 1.0 : NaN for d in dv]
    Q = [u > 0 ? 1.0 : NaN for u in ub]
    Fn = similar(F)
    Qn = similar(Q)
    for _ in 1:iters
        for c in 1:nc
            dv[c] == 0 && continue
            s = 0.0
            for a in cptr[c]:cptr[c+1]-1
                s += Q[cnbr[a]]
            end
            Fn[c] = s
        end
        for p in 1:np
            ub[p] == 0 && continue
            s = 0.0
            for a in pptr[p]:pptr[p+1]-1
                s += 1 / F[pnbr[a]]
            end
            Qn[p] = 1 / s
        end
        mf = mean_defined(Fn, dv)
        mq = mean_defined(Qn, ub)
        for c in 1:nc
            dv[c] > 0 && (F[c] = Fn[c] / mf)
        end
        for p in 1:np
            ub[p] > 0 && (Q[p] = Qn[p] / mq)
        end
    end
    F, Q
end

function mean_defined(x::Vector{Float64}, k::Vector{Int})
    s = 0.0
    c = 0
    for i in eachindex(x)
        k[i] > 0 || continue
        s += x[i]
        c += 1
    end
    s / c
end

"""
    proximity(g; threshold = 1)

The product space (Hidalgo et al. 2007): a network of a two-mode network's
products, two of them tied by the smaller of the two conditional
probabilities that a place has one given that it has the other. A place has a
product when its [`rca`](@ref) is at least `threshold`.
"""
function proximity(g::Network; threshold::Real = 1)
    n1, n2, cptr, cnbr, pptr, pnbr = presence(g, threshold)
    k = [pptr[p+1] - pptr[p] for p in 1:n2]
    src, dst, w = proximity_ties(n2, cptr, cnbr, pptr, pnbr, k)
    keys = g.keys[n1+1:end]
    attrs = Pair{Symbol,AbstractVector}[nm => v[n1+1:end] for (nm, v) in g.attrs if nm !== :mode]
    text = "product space of a two-mode network's $(thousands(n2)) $(g.modes[2]) nodes, presence at rca ≥ $threshold"
    assemble(RowFilter(src, dst, w, false), n2, false, nothing, keys, g.key, attrs, Pair{Symbol,AbstractVector}[], nothing,
             (Symbol(g.modes[2], "_a"), Symbol(g.modes[2], "_b")), :proximity, g.sink, derived_report(g, text))
end

function proximity_ties(n2::Int, cptr, cnbr, pptr, pnbr, k)
    src, dst, w = Id[], Id[], Float64[]
    acc = zeros(n2)
    touched = Int[]
    for p in 1:n2
        for a in pptr[p]:pptr[p+1]-1
            c = pnbr[a]
            for b in cptr[c]:cptr[c+1]-1
                q = cnbr[b]
                q > p || continue
                acc[q] == 0 && push!(touched, q)
                acc[q] += 1
            end
        end
        sort!(touched)
        for q in touched
            push!(src, Id(p))
            push!(dst, Id(q))
            push!(w, acc[q] / max(k[p], k[q]))
            acc[q] = 0
        end
        empty!(touched)
    end
    src, dst, w
end

"""
    relatedness(g; threshold = 1)

How close each place is to each product it might add: the density of Hidalgo
et al. (2007), the proximities of the product to the place's products over its
proximities to all products, the product itself counting once with proximity
1 (as `ecomplexity` computes it). A table of every pair of place and product,
with `present` saying whether the place has the product already.
"""
function relatedness(g::Network; threshold::Real = 1)
    n1, n2, cptr, cnbr, pptr, pnbr = presence(g, threshold)
    check_budget(8.0 * n2 * n2 + 24.0 * n1 * n2, "relatedness for $(thousands(n1)) × $(thousands(n2)) pairs", "", nothing)
    k = [pptr[p+1] - pptr[p] for p in 1:n2]
    src, dst, w = proximity_ties(n2, cptr, cnbr, pptr, pnbr, k)
    φ = zeros(n2, n2)
    for i in eachindex(src)
        φ[src[i], dst[i]] = w[i]
        φ[dst[i], src[i]] = w[i]
    end
    for p in 1:n2
        k[p] > 0 && (φ[p, p] = 1.0)
    end
    den = vec(sum(φ; dims = 1))
    M = zeros(n1, n2)
    for c in 1:n1, a in cptr[c]:cptr[c+1]-1
        M[c, cnbr[a]] = 1.0
    end
    D = M * φ
    places = Vector{eltype(g.keys)}(undef, n1 * n2)
    products = similar(places)
    value = Vector{Float64}(undef, n1 * n2)
    present = Vector{Bool}(undef, n1 * n2)
    i = 0
    for c in 1:n1, p in 1:n2
        i += 1
        places[i] = g.keys[c]
        products[i] = g.keys[n1+p]
        value[i] = den[p] > 0 ? D[c, p] / den[p] : NaN
        present[i] = M[c, p] == 1
    end
    cols = Pair{Symbol,AbstractVector}[g.modes[1] => places, g.modes[2] => products, :relatedness => value, :present => present]
    materialise(g, cols)
end
