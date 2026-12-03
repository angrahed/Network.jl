# Endpoints to node ids.
#
# Each endpoint value becomes a node id, 1 to n, in order of first appearance:
# the rows are read in order, and within a row the `from` value before the
# `to` value. A node table, when given, comes first, in its own order. A
# missing endpoint gets 0, and its row is dropped later and counted.
#
# Three ways to find the ids, chosen by the columns' types:
# - direct: integers in a small range index an array, with no hashing;
# - pool: a column with a pool of values (PooledArrays, CategoricalArrays,
#   Arrow's dictionary columns) is read through its codes, so no string is
#   hashed but the pool's own values;
# - hash: anything else goes through a dictionary.

const Id = UInt32

"The coded endpoints and the key of each node."
struct Coded
    src::Vector{Id}               # 0 where the endpoint is missing or left out
    dst::Vector{Id}
    keys::AbstractVector          # the key of each node id
    strategy::Symbol              # :direct, :pool or :hash
    unknown::Vector{Any}          # endpoints absent from the node table (a few, for messages)
    nunknown::Int                 # how many endpoints those were
end

nonmissing(T::Type) = Base.nonmissingtype(T)

isinteger_type(T) = (S = nonmissing(T); S <: Integer && !(S <: Bool))

"""
    code_endpoints(a, b, seed, unmatched)

Node ids for the endpoints `a[i]` and `b[i]`. `seed` holds a node table's
keys, which take the first ids, or is `nothing`. `unmatched` says what to do
with an endpoint the node table lacks: `:error`, `:add` or `:drop`.
"""
function code_endpoints(@nospecialize(a::AbstractVector), @nospecialize(b::AbstractVector), @nospecialize(seed), unmatched::Symbol)
    length(a) == length(b) || throw(TiesError("the two endpoint columns have different lengths: $(length(a)) and $(length(b))"))
    ta, tb = eltype(a), eltype(b)
    seedT = seed === nothing ? Union{} : eltype(seed)
    if isinteger_type(ta) && isinteger_type(tb) && (seed === nothing || isinteger_type(seedT))
        lo, hi = integer_extrema(a, b, seed)
        R = hi - lo + 1
        # values beyond Int64, such as hashes held as UInt64, cannot index from `lo`: they are hashed
        if lo <= hi && typemin(Int) <= lo && hi <= typemax(Int) && R <= max(1 << 22, 4 * (2 * length(a) + (seed === nothing ? 0 : length(seed))))
            K = promote_type(nonmissing(ta), nonmissing(tb), seed === nothing ? Union{} : nonmissing(seedT))
            return code_direct(a, b, seed, unmatched, Int(lo), Int(R), K)
        end
    end
    if DataAPI.refpool(a) !== nothing && DataAPI.refpool(b) !== nothing
        return code_pool(a, b, seed, unmatched)
    end
    code_hash(a, b, seed, unmatched)
end

# The smallest and largest integer among the endpoints and the seed, as Int128 so nothing overflows.
function integer_extrema(a, b, seed)
    lo, hi = typemax(Int128), typemin(Int128)
    for col in (a, b, seed)
        col === nothing && continue
        l, h = column_extrema(col)
        lo, hi = min(lo, l), max(hi, h)
    end
    lo, hi
end

function column_extrema(col::AbstractVector)
    lo, hi = typemax(Int128), typemin(Int128)
    @inbounds for x in col
        ismissing(x) && continue
        v = Int128(x)
        lo = min(lo, v)
        hi = max(hi, v)
    end
    lo, hi
end

# ---- levels: each endpoint's place in a space of values, 0 for missing ----

struct DirectLevels{V<:AbstractVector}
    col::V
    lo::Int
end
@inline function level(L::DirectLevels, i::Int)
    x = @inbounds L.col[i]
    ismissing(x) ? 0 : Int(x) - L.lo + 1
end

struct PoolLevels{R<:AbstractVector}
    refs::R
    map::Vector{Int}             # pool index (from `base`) to level
    base::Int
end
@inline level(L::PoolLevels, i::Int) = @inbounds L.map[Int(L.refs[i]) - L.base + 1]

"""
Ids in order of first appearance for endpoints given as levels in `1:R`.
`seedlevels` are the node table's levels, which come first. Returns the coded
endpoints and, for each id, its level.
"""
function first_appearance(La, Lb, nrows::Int, R::Int, seedlevels::Vector{Int})
    k = length(seedlevels)
    idof = zeros(Id, R)
    levelof = Int[]
    sizehint!(levelof, k)
    for (j, l) in enumerate(seedlevels)
        idof[l] == 0 || throw(TiesError("the node table lists one key twice (row $j)"))
        push!(levelof, l)
        idof[l] = Id(j)
    end
    if nrows >= PARALLEL_AT[] && Threads.nthreads() > 1 && USE_THREADS[]
        parallel_first!(idof, levelof, La, Lb, nrows, R)
    else
        @inbounds for i in 1:nrows
            for L in (La, Lb)
                l = level(L, i)
                if l > 0 && idof[l] == 0
                    push!(levelof, l)
                    idof[l] = Id(length(levelof))
                end
            end
        end
    end
    src = Vector{Id}(undef, nrows)
    dst = Vector{Id}(undef, nrows)
    write_ids!(src, dst, idof, La, Lb, nrows)
    src, dst, levelof
end

# Each endpoint's id, read from `idof` (0 for a missing endpoint), in parallel.
function write_ids!(src, dst, idof, La, Lb, nrows)
    foreach_range(evenranges(nrows, nchunks(nrows))) do r
        @inbounds for i in r
            la, lb = level(La, i), level(Lb, i)
            src[i] = la == 0 ? Id(0) : idof[la]
            dst[i] = lb == 0 ? Id(0) : idof[lb]
        end
    end
    nothing
end

# The parallel form: each level's first position, by an atomic minimum; then
# the positions marked and walked in order, so ids are the same as one thread's.
function parallel_first!(idof::Vector{Id}, levelof::Vector{Int}, La, Lb, nrows::Int, R::Int)
    firstpos = fill(typemax(UInt64), R)
    ranges = evenranges(nrows, nchunks(nrows))
    foreach_range(ranges) do r
        @inbounds for i in r
            p = UInt64(2 * (i - 1))
            la = level(La, i)
            la > 0 && idof[la] == 0 && atomic_min!(firstpos, la, p)
            lb = level(Lb, i)
            lb > 0 && idof[lb] == 0 && atomic_min!(firstpos, lb, p + 1)
        end
    end
    marks = zeros(Bool, 2 * nrows)
    @inbounds for l in 1:R
        f = firstpos[l]
        f == typemax(UInt64) || (marks[f+1] = true)
    end
    k = length(levelof)
    counts = zeros(Int, length(ranges))
    foreach_chunk(length(ranges)) do c
        r = ranges[c]
        counts[c] = count(view(marks, 2 * first(r) - 1:2 * last(r)))
    end
    D = sum(counts)
    resize!(levelof, k + D)
    offsets = cumsum(counts) .- counts .+ k
    foreach_chunk(length(ranges)) do c
        id = offsets[c]
        @inbounds for i in ranges[c]
            if marks[2i-1]
                id += 1
                l = level(La, i)
                levelof[id] = l
                idof[l] = Id(id)
            end
            if marks[2i]
                id += 1
                l = level(Lb, i)
                levelof[id] = l
                idof[l] = Id(id)
            end
        end
    end
    nothing
end

function code_direct(a, b, seed, unmatched::Symbol, lo::Int, R::Int, ::Type{K}) where {K}
    seedlevels = seed === nothing ? Int[] : Int[Int(x) - lo + 1 for x in seed]
    src, dst, levelof = first_appearance(DirectLevels(a, lo), DirectLevels(b, lo), length(a), R, seedlevels)
    keys = K[K(lo + l - 1) for l in levelof]
    finish(src, dst, keys, length(seedlevels), unmatched, :direct)
end

# A pool's values as levels of one combined space, which `values` lists.
function pool_levels(col, dict::Dict{Any,Int}, values::Vector{Any})
    pool = DataAPI.refpool(col)
    refs = DataAPI.refarray(col)
    idx = eachindex(pool)
    base = first(idx)
    map = zeros(Int, length(idx))
    for r in idx
        v = pool[r]
        ismissing(v) && continue
        map[r-base+1] = get!(dict, v) do
            push!(values, v)
            length(values)
        end
    end
    PoolLevels(refs, map, base)
end

function code_pool(a, b, seed, unmatched::Symbol)
    dict = Dict{Any,Int}()
    values = Any[]
    seedlevels = Int[]
    if seed !== nothing
        for v in seed
            push!(seedlevels, get!(dict, v) do
                push!(values, v)
                length(values)
            end)
        end
    end
    La = pool_levels(a, dict, values)
    Lb = pool_levels(b, dict, values)
    src, dst, levelof = first_appearance(La, Lb, length(a), length(values), seedlevels)
    K = mapreduce(typeof, promote_type, values; init = Union{})
    keys = K === Union{} ? Any[] : K[values[l] for l in levelof]
    finish(src, dst, keys, length(seedlevels), unmatched, :pool)
end

function code_hash(a, b, seed, unmatched::Symbol)
    K = promote_type(nonmissing(eltype(a)), nonmissing(eltype(b)), seed === nothing ? Union{} : nonmissing(eltype(seed)))
    K = K === Union{} ? Any : K
    K <: AbstractString && !isconcretetype(K) && (K = String)      # two kinds of string: compare as String
    n = length(a)
    if 2n >= PARALLEL_AT[] && Threads.nthreads() > 1 && USE_THREADS[]
        return parallel_hash_ids(a, b, seed, unmatched, K)
    end
    hash_ids(a, b, seed, unmatched, K)
end

"""
Ids by hashing on many threads. Each thread owns the values whose hash falls
in its part, scans every endpoint in order and gives its values local numbers
in order of first appearance; the parts' values are then numbered together in
order of first appearance, which does not depend on how many parts there were.
"""
function parallel_hash_ids(a::AbstractVector, b::AbstractVector, seed, unmatched::Symbol, ::Type{K}) where {K}
    n = length(a)
    k = seed === nothing ? 0 : length(seed)
    total = k + 2n
    value(p) = p <= k ? seed[p] : (q = p - k; isodd(q) ? a[(q + 1) >> 1] : b[q >> 1])
    P = Threads.nthreads()
    h = Vector{UInt32}(undef, total)          # each value's part, 0 for missing
    foreach_range(evenranges(total, nchunks(total))) do r
        @inbounds for p in r
            x = value(p)
            h[p] = ismissing(x) ? UInt32(0) : UInt32(hash(convert(K, x)) % P) + UInt32(1)
        end
    end
    loc = Vector{UInt32}(undef, total)
    firsts = Vector{Vector{Int}}(undef, P)
    keysof = Vector{Vector{K}}(undef, P)
    foreach_chunk(P) do part
        d = Dict{K,UInt32}()
        fp = Int[]
        ks = K[]
        @inbounds for p in 1:total
            h[p] == part || continue
            x = convert(K, value(p))
            j = get(d, x, UInt32(0))
            if j == 0
                push!(ks, x); push!(fp, p)
                j = d[x] = UInt32(length(ks))
            elseif p <= k
                throw(TiesError("the node table lists $(repr(x)) twice"))
            end
            loc[p] = j
        end
        firsts[part], keysof[part] = fp, ks
    end
    # number every value by its first position
    D = sum(length, firsts)
    order = Vector{Tuple{Int,Int,Int}}(undef, D)        # (first position, part, local number)
    i = 0
    for part in 1:P, (j, p) in enumerate(firsts[part])
        order[i += 1] = (p, part, j)
    end
    sort!(order)
    keys = Vector{K}(undef, D)
    globalid = [Vector{Id}(undef, length(firsts[part])) for part in 1:P]
    for (id, (_, part, j)) in enumerate(order)
        keys[id] = keysof[part][j]
        globalid[part][j] = Id(id)
    end
    src = Vector{Id}(undef, n)
    dst = Vector{Id}(undef, n)
    foreach_range(evenranges(n, nchunks(n))) do r
        @inbounds for i in r
            pa, pb = k + 2i - 1, k + 2i
            src[i] = h[pa] == 0 ? Id(0) : globalid[h[pa]][loc[pa]]
            dst[i] = h[pb] == 0 ? Id(0) : globalid[h[pb]][loc[pb]]
        end
    end
    finish(src, dst, keys, k, unmatched, :hash)
end

function hash_ids(a::AbstractVector, b::AbstractVector, seed, unmatched::Symbol, ::Type{K}) where {K}
    ids = Dict{K,Id}()
    keys = K[]
    if seed !== nothing
        sizehint!(ids, length(seed))
        for (j, v) in enumerate(seed)
            haskey(ids, v) && throw(TiesError("the node table lists $(repr(v)) twice (row $j)"))
            push!(keys, v)
            ids[v] = Id(length(keys))
        end
    end
    n = length(a)
    src = Vector{Id}(undef, n)
    dst = Vector{Id}(undef, n)
    hash_pass!(src, dst, a, b, ids, keys)
    finish(src, dst, keys, seed === nothing ? 0 : length(seed), unmatched, :hash)
end

function hash_pass!(src, dst, a, b, ids::Dict{K,Id}, keys::Vector{K}) where {K}
    @inbounds for i in eachindex(a, b, src, dst)
        x = a[i]
        src[i] = ismissing(x) ? Id(0) : hash_id!(ids, keys, convert(K, x))
        y = b[i]
        dst[i] = ismissing(y) ? Id(0) : hash_id!(ids, keys, convert(K, y))
    end
    nothing
end

@inline function hash_id!(ids::Dict{K,Id}, keys::Vector{K}, x::K) where {K}
    get!(ids, x) do
        push!(keys, x)
        Id(length(keys))
    end
end

# With a node table, endpoints it lacks are an error, new nodes, or dropped.
function finish(src, dst, keys::AbstractVector, k::Int, unmatched::Symbol, strategy::Symbol)
    if k == 0 || length(keys) == k
        return Coded(src, dst, keys, strategy, Any[], 0)
    end
    extra = keys[k+1:end]
    if unmatched === :add
        return Coded(src, dst, keys, strategy, Any[], 0)
    end
    nunknown = 0
    @inbounds for i in eachindex(src)
        src[i] > k && (nunknown += 1)
        dst[i] > k && (nunknown += 1)
    end
    if unmatched === :error
        shown = join(repr.(extra[1:min(3, end)]), ", ")
        throw(TiesError("$(thousands(nunknown)) endpoints name nodes the node table lacks ($(length(extra)) keys, such as $shown); " *
                        "pass `unmatched = :add` to add them as nodes or `unmatched = :drop` to drop their ties"))
    end
    @inbounds for i in eachindex(src)
        src[i] > k && (src[i] = Id(0))
        dst[i] > k && (dst[i] = Id(0))
    end
    Coded(src, dst, keys[1:k], strategy, Any[extra[1:min(3, end)]...], nunknown)
end
