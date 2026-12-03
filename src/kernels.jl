# Shared machinery for walking ties in one direction.

"""
The ties of one direction: pointers, neighbours, and where the weights are.
`w` is `nothing` (every tie weighs 1) or the weights of the ties out; `pos`
is `nothing` when the k-th entry's weight is `w[k]`, or the positions of the
ties in among the ties out.
"""
struct Dir{W,P}
    ptr::Vector{Int}
    nbr::Vector{Id}
    w::W
    pos::P
end

@inline dirweight(::Dir{Nothing}, k) = 1.0
@inline dirweight(d::Dir{<:AbstractVector,Nothing}, k) = @inbounds Float64(d.w[k])
@inline dirweight(d::Dir{<:AbstractVector,Vector{Id}}, k) = @inbounds Float64(d.w[d.pos[k]])
@inline dirrange(d::Dir, v) = @inbounds d.ptr[v]:(d.ptr[v+1]-1)

"The ties in direction `mode` (:out or :in), with weights if `weighted` and the network has them."
function direction(g::Network, mode::Symbol; weighted::Bool = true)
    w = weighted ? g.outw : nothing
    if !g.directed || mode === :out
        return Dir(g.outptr, g.outnbr, w, nothing)
    elseif mode === :in
        return w === nothing ? Dir(g.inptr, g.innbr, nothing, nothing) : Dir(g.inptr, g.innbr, w, g.inpos)
    end
    throw(TiesError("`mode` is :out or :in here; got :$mode"))
end

"Chunks of the nodes balanced by ties, and how many there are: the same for any number of threads."
node_chunks(d::Dir) = balanced(d.ptr, nchunks(length(d.nbr) + length(d.ptr) - 1))

"""
    pull!(y, x, d, ranges)

`y[v] = Σ x[u] w(u, v)` over v's ties in direction `d`, each node's sum by
one task in the order of its ties.
"""
function pull!(y::Vector{Float64}, x::Vector{Float64}, d::Dir, ranges::Vector{UnitRange{Int}})
    foreach_range(ranges) do r
        pull_range!(y, x, d, r)
    end
    y
end

function pull_range!(y, x, d::Dir, r::UnitRange{Int})
    @inbounds for v in r
        s = 0.0
        for k in dirrange(d, v)
            s += x[d.nbr[k]] * dirweight(d, k)
        end
        y[v] = s
    end
end

"Sums over each chunk of `ranges`, added in chunk order."
function chunked_sum(f, ranges::Vector{UnitRange{Int}})
    parts = zeros(Float64, length(ranges))
    foreach_chunk(length(ranges)) do c
        s = 0.0
        for v in ranges[c]
            s += f(v)
        end
        parts[c] = s
    end
    sum_in_order(parts)
end

function sum_in_order(parts::Vector{Float64})
    s = 0.0
    for p in parts
        s += p
    end
    s
end

"Each node's weighted degree in direction `d`."
function rowsums(d::Dir, n::Int)
    out = Vector{Float64}(undef, n)
    foreach_range(node_chunks(d)) do r
        @inbounds for v in r
            s = 0.0
            for k in dirrange(d, v)
                s += dirweight(d, k)
            end
            out[v] = s
        end
    end
    out
end
