# Centralities found by iteration: eigenvector, Katz, Bonacich, hubs and authorities.
#
# Each repeats a pull over the ties (kernels.jl) until the values settle.
# Eigenvectors are found within each weak component, which keeps every
# component's values in scale while they converge; the component with the
# largest eigenvalue keeps its values and the others get 0, as ARPACK's
# answer in igraph does.

"""
Leading eigenvector of a non-negative operator that does not mix weak
components, by power iteration within each component: `apply!(y, x)` sets
y = A x. With `shift`, iterates A + I, which converges where A alone would
oscillate (a bipartite component). Returns the vector (largest entry 1, other
components 0), the eigenvalue, the iterations and the number of components
with ties. `x` is the start: a component whose nodes start at 0 stays at 0.
"""
function leading_vector(apply!, n::Int, comp::Vector{Int}, ncomp::Int, shift::Bool, tol::Float64, maxiter::Int, x::Vector{Float64} = ones(n))
    y = Vector{Float64}(undef, n)
    growth = zeros(ncomp)
    iters = 0
    change = Inf
    while iters < maxiter
        iters += 1
        apply!(y, x)
        shift && (y .+= x)
        fill!(growth, 0.0)
        @inbounds for v in 1:n
            growth[comp[v]] = max(growth[comp[v]], abs(y[v]))
        end
        change = 0.0
        @inbounds for v in 1:n
            gc = growth[comp[v]]
            y[v] = gc > 0 ? y[v] / gc : 0.0
            change = max(change, abs(y[v] - x[v]))
        end
        x, y = y, x
        change < tol && break
    end
    lambda = shift ? growth .- 1 : growth
    best = argmax(lambda)
    @inbounds for v in 1:n
        comp[v] == best || (x[v] = 0.0)
    end
    m = maximum(x; init = 0.0)
    m > 0 && (x ./= m)
    x, lambda[best], iters, change, count(>(0), lambda)
end

function weak_comp(g::Network)
    p = compute(Measure{:components}(NamedTuple()), g)
    parent(p), ngroups(p)
end

function eigen_notes(iters, change, tol, maxiter, lambda, nwith)
    notes = Note[note("eigenvalue", sprintf_g(lambda), "eigen-value", "the leading eigenvalue")]
    append!(notes, convergence_notes("eigen", "largest change", iters, change, tol, maxiter))
    nwith > 1 && push!(notes, note("components", nwith, "eigen-components",
        "the network is in pieces: nodes outside the component with the largest eigenvalue get 0"))
    notes
end

"""
    eigenvector(g; mode = :in, weights = true, tol = 1e-12, maxiter = 100_000)

Eigenvector centrality: each node's value is proportional to the sum of its
neighbours' values, weighted by the ties (Bonacich 1972). In a directed
network a node gains from the ties it receives (`mode = :in`, as igraph) or
sends (`:out`). The largest value is 1. In a network in pieces, only the
component with the largest eigenvalue gets values other than 0. A directed
network without cycles has a leading eigenvalue of 0, and every value is 0,
as in igraph.
"""
@measure eigenvector (:mode, :weights, :tol, :maxiter)
defaultname(m::Measure{:eigenvector}) = moded(:eigenvector, m, :in)

function compute(m::Measure{:eigenvector}, g::Network)
    n = nnodes(g)
    mode = modeof(m, g, :in)
    mode === :all && throw(TiesError("`mode` is :in or :out for eigenvector centrality; symmetrise the network for both"))
    weighted = opt(m, :weights, true)
    isweighted(g) && weighted && any(<(0), g.outw) && throw(TiesError("eigenvector centrality needs weights of 0 or more"))
    tol, maxiter = Float64(opt(m, :tol, 1e-12)), Int(opt(m, :maxiter, 100_000))
    n == 0 && return scores(Float64[], defaultname(m), Note[], g)
    d = direction(g, mode; weighted)
    ranges = node_chunks(d)
    comp, ncomp = weak_comp(g)
    # A component of a directed network that holds no cycle has a leading eigenvalue of 0: the
    # iteration would never settle on it, so its nodes start at 0, where they stay.
    cyclic = g.directed ? cyclic_components(g, comp, ncomp) : trues(ncomp)
    start = ones(n)
    dropped = 0
    for v in 1:n
        if !cyclic[comp[v]] && outdeg(g, v) + indeg(g, v) > 0
            start[v] = 0.0
            dropped += 1
        end
    end
    if dropped > 0 && !any(cyclic)
        vals = zeros(n)
        notes = Note[note("eigenvalue", sprintf_g(0.0), "eigen-value", "the leading eigenvalue"),
                     note("cycles", "none", "eigen-acyclic", "a directed network without cycles has a leading eigenvalue of 0: every value is 0, as in igraph")]
    else
        vals, lambda, iters, change, nwith = leading_vector((y, x) -> pull!(y, x, d, ranges), n, comp, ncomp, true, tol, maxiter, start)
        notes = eigen_notes(iters, change, tol, maxiter, lambda, nwith)
        dropped > 0 && push!(notes, note("acyclic", thousands(dropped), "eigen-acyclic",
            "nodes of components without a cycle, whose leading eigenvalue is 0: they get 0"))
    end
    g.directed && push!(notes, note("mode", ":$mode", "eigen-mode", mode === :in ? "a node gains from the ties it receives" : "a node gains from the ties it sends"))
    scores(vals, defaultname(m), notes, g)
end

"""
Which weak components of a directed network hold a cycle: a strong component
of two nodes or more, or a self-tie.
"""
function cyclic_components(g::Network, comp::Vector{Int}, ncomp::Int)
    scc = strong_labels(g)
    members = zeros(Int, maximum(scc; init = 0))
    for l in scc
        members[l] += 1
    end
    cyclic = falses(ncomp)
    for v in 1:nnodes(g)
        (members[scc[v]] > 1 || hasloop(g, v)) && (cyclic[comp[v]] = true)
    end
    cyclic
end

"""
    hubs(g; weights = true), authorities(g; weights = true)

Kleinberg's hubs and authorities: a good hub sends ties to good authorities,
and a good authority receives them from good hubs. The leading eigenvectors of
A Aᵀ and Aᵀ A, scaled so that the largest is 1, as igraph's `hits_scores`.
"""
@measure hubs (:weights, :tol, :maxiter)
@measure authorities (:weights, :tol, :maxiter)

function compute(m::Union{Measure{:hubs},Measure{:authorities}}, g::Network)
    n = nnodes(g)
    n == 0 && return scores(Float64[], kind(m), Note[], g)
    weighted = opt(m, :weights, true)
    tol, maxiter = Float64(opt(m, :tol, 1e-12)), Int(opt(m, :maxiter, 100_000))
    dout, din = direction(g, :out; weighted), direction(g, :in; weighted)
    rout, rin = node_chunks(dout), node_chunks(din)
    t = Vector{Float64}(undef, n)
    apply! = kind(m) === :hubs ? ((y, x) -> (pull!(t, x, din, rin); pull!(y, t, dout, rout))) :
                                 ((y, x) -> (pull!(t, x, dout, rout); pull!(y, t, din, rin)))
    comp, ncomp = weak_comp(g)
    x, lambda, iters, change, nwith = leading_vector(apply!, n, comp, ncomp, false, tol, maxiter)
    scores(x, kind(m), eigen_notes(iters, change, tol, maxiter, lambda, nwith), g)
end

"""
    katz(g; alpha = 0.1, beta = 1, mode = :in, weights = true)

Katz centrality: x = α Aᵀx + β, the walks reaching each node, those of length
k discounted by αᵏ, plus β (igraph's `alpha_centrality`). `mode = :out`
counts walks leaving each node instead, which is the Katz–Bonacich centrality
b = (I − αG)⁻¹1 of the peer-effects literature (Ballester, Calvó-Armengol
and Zenou 2006). `beta` is a number, a vector in node order or a node
attribute's name. The series converges only when α is below the inverse of
the leading eigenvalue.
"""
@measure katz (:alpha, :beta, :mode, :weights, :tol, :maxiter)
defaultname(m::Measure{:katz}) = moded(:katz, m, :in)

function compute(m::Measure{:katz}, g::Network)
    n = nnodes(g)
    alpha = Float64(opt(m, :alpha, 0.1))
    mode = modeof(m, g, :in)
    mode === :all && throw(TiesError("`mode` is :in or :out for Katz centrality"))
    weighted = opt(m, :weights, true)
    beta = node_values(g, opt(m, :beta, 1.0), "beta")
    tol, maxiter = Float64(opt(m, :tol, 1e-13)), Int(opt(m, :maxiter, 100_000))
    d = direction(g, mode; weighted)
    ranges = node_chunks(d)
    x = copy(beta)
    y = similar(x)
    iters, change = 0, Inf
    while iters < maxiter
        iters += 1
        pull!(y, x, d, ranges)
        @. y = alpha * y + beta
        scale = maximum(abs, y; init = 1.0)
        change = maximum(abs.(y .- x); init = 0.0) / scale
        x, y = y, x
        scale > 1e15 && throw(TiesError("Katz centrality diverges: `alpha` = $alpha is not below the inverse of the leading eigenvalue"))
        change < tol && break
    end
    scores(x, defaultname(m), convergence_notes("katz", "largest relative change", iters, change, tol, maxiter), g)
end

"Per-node values from a number, a vector in node order or an attribute's name."
function node_values(g::Network, v, what::String)
    n = nnodes(g)
    v isa Real && return fill(Float64(v), n)
    if v isa Symbol
        i = findfirst(p -> first(p) === v, g.attrs)
        i === nothing && throw(TiesError("no node attribute `$v` for `$what`" * suggest(v, first.(g.attrs))))
        return Float64[ismissing(x) ? NaN : Float64(x) for x in last(g.attrs[i])]
    end
    v isa AbstractVector && length(v) == n && return Float64.(v)
    throw(TiesError("`$what` is a number, a vector of $n values in node order, or a node attribute's name"))
end

"""
    bonacich(g; beta, rescale = false)

Bonacich's power centrality, c = α(I − βA)⁻¹A1 (Bonacich 1987): a node's
ties, each worth more when it leads to nodes with many ties (β > 0), or less,
when power comes from tying to the dependent (β < 0). α scales the values so
that their squares sum to n, as igraph's `power_centrality`; `rescale = true`
makes them sum to 1 instead. Ties out count, and weights are ignored, as in
igraph.
"""
@measure bonacich (:beta, :rescale, :tol, :maxiter)

function compute(m::Measure{:bonacich}, g::Network)
    n = nnodes(g)
    haskey(m.opts, :beta) || throw(TiesError("`bonacich` needs `beta`, the weight on ties of ties (Bonacich's exponent)"))
    beta = Float64(opt(m, :beta, 0.0))
    tol, maxiter = Float64(opt(m, :tol, 1e-14)), Int(opt(m, :maxiter, 100_000))
    d = direction(g, :out; weighted = false)
    ranges = node_chunks(d)
    # y = A1 + βAy, iterated
    # self-ties are left out, as igraph's power_centrality leaves out the diagonal
    looped = g.loops > 0 ? [v for v in 1:n if hasloop(g, v)] : Int[]
    one_ = ones(n)
    a1 = similar(one_)
    pull!(a1, one_, d, ranges)
    a1[looped] .-= 1
    x = copy(a1)
    y = similar(x)
    iters, change = 0, Inf
    while iters < maxiter
        iters += 1
        pull!(y, x, d, ranges)
        @views y[looped] .-= x[looped]
        @. y = a1 + beta * y
        scale = maximum(abs, y; init = 1.0)
        change = maximum(abs.(y .- x); init = 0.0) / scale
        x, y = y, x
        scale > 1e15 && throw(TiesError("Bonacich centrality diverges: |β| = $(abs(beta)) is not below the inverse of the leading eigenvalue"))
        change < tol && break
    end
    if opt(m, :rescale, false)
        x ./= sum(x)
    else
        x .*= sqrt(n / sum(abs2, x))
    end
    scores(x, :bonacich, convergence_notes("bonacich", "largest relative change", iters, change, tol, maxiter), g)
end
