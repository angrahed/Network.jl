# Structural holes (Burt 1992) and brokerage roles (Gould and Fernandez 1989).

"""
Each node's neighbours either way, sorted, without self-ties, with a(i, j):
the weight of the tie from i to j plus that of the tie from j to i (1 for
each in an unweighted network), Burt's measure of the pair's investment.
"""
function mutual_view(g::Network)
    n = nnodes(g)
    if !g.directed
        ptr, nbr, w = g.outptr, g.outnbr, g.outw === nothing ? ones(length(g.outnbr)) : Float64.(g.outw)
        g.loops == 0 && return ptr, nbr, w
    end
    pos = g.directed ? in_positions(g) : Id[]
    ptr = Vector{Int}(undef, n + 1)
    ptr[1] = 1
    for v in 1:n
        ptr[v+1] = ptr[v] + merged_count(g, v)
    end
    nbr = Vector{Id}(undef, ptr[end] - 1)
    a = zeros(ptr[end] - 1)
    for v in 1:n
        o, i = outrange(g, v), g.directed ? inrange(g, v) : (1:0)
        x, y, p = first(o), first(i), ptr[v]
        while x <= last(o) || y <= last(i)
            u1 = x <= last(o) ? g.outnbr[x] : typemax(Id)
            u2 = y <= last(i) ? g.innbr[y] : typemax(Id)
            u = min(u1, u2)
            s = 0.0
            if u1 == u
                s += Float64(tieweight(g.outw, x))
                x += 1
            end
            if u2 == u
                s += Float64(g.outw === nothing ? 1 : g.outw[pos[y]])
                y += 1
            end
            u == v && continue
            nbr[p] = u
            a[p] = s
            p += 1
        end
    end
    ptr, nbr, a
end

"""
    constraint(g)

Burt's constraint: how far a node's contacts are tied to each other, so that
the node has few holes to broker across. With pᵢⱼ the share of i's ties (in
and out, by weight) that go to j, the sum over contacts j of
(pᵢⱼ + Σ_q pᵢq p_qj)². Between 1/n for a node whose n contacts are strangers
to each other and about 1 for one whose contacts all tie to each other. NaN
for a node with no ties.
"""
@measure constraint ()

"""
    effectivesize(g)

Burt's effective size: the number of a node's contacts, less their redundancy,
Σⱼ (1 − Σ_q p_iq m_jq), with m_jq j's tie to q over j's strongest tie. In an
unweighted undirected network, n − 2t/n for n contacts and t ties among them
(Borgatti 1997).
"""
@measure effectivesize ()

"""
    efficiency(g)

Burt's efficiency: effective size over the number of contacts.
"""
@measure efficiency ()

"""
    hierarchy(g)

Burt's hierarchy: how far a node's constraint comes from one contact rather
than spread over all, Σⱼ rⱼ log rⱼ / (N log N), with rⱼ contact j's part of
the constraint over the mean part. 0 when every contact constrains equally.
NaN for a node with fewer than two contacts.
"""
@measure hierarchy ()

function compute(m::Union{Measure{:constraint},Measure{:effectivesize},Measure{:efficiency},Measure{:hierarchy}}, g::Network)
    isweighted(g) && any(<(0), g.outw) && throw(TiesError("Burt's measures need weights of 0 or more"))
    ptr, nbr, a = mutual_view(g)
    n = nnodes(g)
    s = [sum(view(a, ptr[v]:ptr[v+1]-1); init = 0.0) for v in 1:n]
    amax = [maximum(view(a, ptr[v]:ptr[v+1]-1); init = 0.0) for v in 1:n]
    K = kind(m)
    out = Vector{Float64}(undef, n)
    ranges = balanced(ptr, nchunks(length(nbr) * 8 + n))
    foreach_range(ranges) do r
        p = zeros(n)                 # p[j] for j among i's contacts
        indirect = zeros(n)
        for i in r
            ri = ptr[i]:ptr[i+1]-1
            if isempty(ri) || s[i] == 0
                out[i] = K === :effectivesize ? 0.0 : NaN
                continue
            end
            for k in ri
                p[nbr[k]] = a[k] / s[i]
            end
            if K === :effectivesize || K === :efficiency
                # Σ_j Σ_{q ≠ j} p_iq m_jq, with m_jq = a(j, q) / max_k a(j, k)
                red = 0.0
                for kq in ri
                    q = nbr[kq]
                    for kj in ptr[q]:ptr[q+1]-1
                        j = nbr[kj]
                        (j == i || p[j] == 0) && continue
                        red += p[q] * a[kj] / amax[j]
                    end
                end
                es = length(ri) - red
                out[i] = K === :effectivesize ? es : es / length(ri)
            else
                for kq in ri
                    q = nbr[kq]
                    s[q] == 0 && continue
                    for kj in ptr[q]:ptr[q+1]-1
                        j = nbr[kj]
                        (j == i || p[j] == 0) && continue
                        indirect[j] += p[q] * a[kj] / s[q]
                    end
                end
                if K === :constraint
                    c = 0.0
                    for k in ri
                        j = nbr[k]
                        c += (p[j] + indirect[j])^2
                    end
                    out[i] = c
                else
                    N = length(ri)
                    c = 0.0
                    for k in ri
                        j = nbr[k]
                        c += (p[j] + indirect[j])^2
                    end
                    h = 0.0
                    for k in ri
                        j = nbr[k]
                        rj = (p[j] + indirect[j])^2 / (c / N)
                        rj > 0 && (h += rj * log(rj))
                    end
                    out[i] = N < 2 ? NaN : h / (N * log(N))
                end
            end
            for k in ri
                p[nbr[k]] = 0.0
                indirect[nbr[k]] = 0.0
            end
        end
    end
    notes = Note[]
    g.directed && push!(notes, note("ties", "both ways", "burt-mutual", "a contact's tie counts its weight out plus its weight in"))
    scores(out, K, notes, g)
end

# ---- brokerage ----

const ROLES = (:coordinator, :itinerant, :representative, :gatekeeper, :liaison)

"""
    brokerage(g; group, role = :total)

Gould and Fernandez's brokerage: how often a node is the middle of a two-step
path a → b → c with no tie from a to c, counted by the groups of the three
(`group` is a node attribute's name or a vector in node order):

- `:coordinator`, all three in one group;
- `:itinerant`, a and c in one group, the broker in another;
- `:representative`, the broker in a's group, c in another;
- `:gatekeeper`, the broker in c's group, a in another;
- `:liaison`, all three in different groups;
- `:total`, all of these.

Counts are sna's `brokerage` raw counts.
"""
@measure brokerage (:group, :role)
defaultname(m::Measure{:brokerage}) = (r = opt(m, :role, :total); r === :total ? :brokerage : Symbol(:brokerage_, r))

function compute(m::Measure{:brokerage}, g::Network)
    g.directed || throw(TiesError("brokerage roles are for directed networks"))
    haskey(m.opts, :group) || throw(TiesError("`brokerage` needs `group`, a node attribute's name or a vector of groups"))
    role = opt(m, :role, :total)
    role === :total || role in ROLES || throw(TiesError("`role` is one of " * join(repr.(ROLES), ", ") * " or :total; got $(repr(role))"))
    grp = group_codes(g, opt(m, :group, nothing))
    n = nnodes(g)
    out = zeros(Int, n)
    foreach_range(balanced(g.inptr, nchunks(length(g.innbr) * 8 + n))) do r
        @inbounds for b in r
            gb = grp[b]
            cnt = 0
            for ka in inrange(g, b)
                a = Int(g.innbr[ka])
                a == b && continue
                for kc in outrange(g, b)
                    c = Int(g.outnbr[kc])
                    (c == b || c == a) && continue
                    findtie(g, a, c) != 0 && continue
                    ga, gc = grp[a], grp[c]
                    r_ = ga == gb == gc ? :coordinator : ga == gc ? :itinerant : gb == ga ? :representative :
                         gb == gc ? :gatekeeper : :liaison
                    (role === :total || r_ === role) && (cnt += 1)
                end
            end
            out[b] = cnt
        end
    end
    scores(out, defaultname(m), Note[], g)
end

"Group codes in node order from an attribute's name or a vector."
function group_codes(g::Network, group)
    vals = if group isa Symbol
        i = findfirst(p -> first(p) === group, g.attrs)
        i === nothing && throw(TiesError("no node attribute `$group`" * suggest(group, first.(g.attrs))))
        last(g.attrs[i])
    elseif group isa AbstractVector
        length(group) == nnodes(g) || throw(TiesError("`group` has $(length(group)) values for $(nnodes(g)) nodes"))
        group
    else
        throw(TiesError("a group is a node attribute's name or a vector in node order"))
    end
    any(ismissing, vals) && throw(TiesError("the groups have missing values"))
    d = Dict{Any,Int}()
    Int[get!(d, v, length(d) + 1) for v in vals]
end
