# Work on many threads, with results that do not depend on how many.
#
# Work is split into chunks whose number depends only on the sizes, never on
# the number of threads, and partial results are combined in chunk order. A
# node's own value is computed by one task from start to finish. So a sum adds
# its terms in the same order on 1 thread and on 64, and gives the same bits.
# The pattern is Wrangle.jl's.

"Below this much work (ties plus nodes), a loop runs on one thread."
const PARALLEL_AT = Ref(1 << 15)

"Whether chunks run on threads; the tests turn it off to compare."
const USE_THREADS = Ref(true)

"The number of chunks for `work` units: one below `PARALLEL_AT`, at most 256."
nchunks(work::Integer) = work < PARALLEL_AT[] ? 1 : clamp(cld(Int(work), 1 << 14), 2, 256)

"Ranges of `1:n` in `C` pieces of nearly equal length."
evenranges(n::Integer, C::Integer) = UnitRange{Int}[(div((c - 1) * n, C) + 1):div(c * n, C) for c in 1:C]

"""
Ranges of nodes `1:n` in `C` pieces of nearly equal work, a node weighing its
ties plus one: social networks have hubs, and an even split by nodes would
leave one task with most of the ties. When a few nodes hold most of the work,
as countries do in trade, the pieces after the last node are empty.
"""
function balanced(ptr::Vector{Int}, C::Integer)
    n = length(ptr) - 1
    C <= 1 && return UnitRange{Int}[1:n]
    total = ptr[end] - ptr[1] + n
    out = UnitRange{Int}[]
    lo = 1
    for c in 1:C-1
        # more chunks than nodes, or hubs that hold several chunks' work: the rest are empty
        if lo > n
            push!(out, lo:n)
            continue
        end
        target = div(c * total, C)
        # the first node v whose cumulative work (ptr[v+1] - ptr[1] + v) reaches the target
        a, b = lo, n
        while a < b
            m = (a + b) >>> 1
            ptr[m+1] - ptr[1] + m >= target ? (b = m) : (a = m + 1)
        end
        push!(out, lo:a)
        lo = a + 1
    end
    push!(out, lo:n)
    out
end

"""
One chunk's work, with the type of its function hidden. A task spawned for
`f(c)` itself would be code of a new type for every loop, compiled when the
loop first runs on threads; a package precompiles on one thread, so that code
would never be in its cache. A `Chunk` is one type for every loop.
"""
struct Chunk
    f::Any
    c::Int
end
(w::Chunk)() = w.f(w.c)

spawn(w::Chunk) = Threads.@spawn w()

"Runs `f(c)` for each chunk index, on threads when there is more than one chunk."
Base.@nospecializeinfer function foreach_chunk(@nospecialize(f), nchunk::Int)
    if nchunk == 1 || Threads.nthreads() == 1 || !USE_THREADS[]
        for c in 1:nchunk
            Chunk(f, c)()
        end
        return nothing
    end
    tasks = Task[spawn(Chunk(f, c)) for c in 1:nchunk]
    err = nothing
    for t in tasks
        try
            wait(t)
        catch e
            err === nothing && (err = unwrap(e))
        end
    end
    err === nothing || throw(err)
    return nothing
end

"The exception inside a failed task."
unwrap(e::TaskFailedException) = unwrap(e.task.exception)
unwrap(e::CompositeException) = unwrap(first(e.exceptions))
unwrap(e) = e

"Runs `f(range)` for each range, on threads when there are several."
function foreach_range(f, ranges::Vector{UnitRange{Int}})
    foreach_chunk(c -> f(ranges[c]), length(ranges))
end

# ---- atomics on the elements of a vector ----
# Julia 1.10 has no atomic operations on array elements; the intrinsics on
# pointers give them. Results built with these are integers or minima, so the
# order in which threads arrive does not change them.

@inline function atomic_add!(a::Vector{T}, i::Integer, x::T) where {T<:Union{Int32,UInt32,Int64,UInt64}}
    GC.@preserve a Core.Intrinsics.atomic_pointermodify(pointer(a, i), +, x, :monotonic)
    nothing
end

"Adds `x` to `a[i]` and returns the value before."
@inline function atomic_fetch_add!(a::Vector{T}, i::Integer, x::T) where {T<:Union{Int32,UInt32,Int64,UInt64}}
    GC.@preserve a first(Core.Intrinsics.atomic_pointermodify(pointer(a, i), +, x, :monotonic))
end

"Lowers `a[i]` to `x` if `x` is smaller; returns whether it did."
@inline function atomic_min!(a::Vector{T}, i::Integer, x::T) where {T<:Union{UInt32,UInt64,Int64}}
    GC.@preserve a begin
        p = pointer(a, i)
        old = Core.Intrinsics.atomic_pointerref(p, :monotonic)
        while x < old
            old, ok = Core.Intrinsics.atomic_pointerreplace(p, old, x, :monotonic, :monotonic)
            ok && return true
        end
    end
    false
end

"Sets `a[i]` from `expected` to `x`; returns whether it did."
@inline function atomic_cas!(a::Vector{T}, i::Integer, expected::T, x::T) where {T<:Union{UInt32,Int32,UInt64,Int64}}
    GC.@preserve a begin
        _, ok = Core.Intrinsics.atomic_pointerreplace(pointer(a, i), expected, x, :monotonic, :monotonic)
    end
    ok
end

@inline atomic_load(a::Vector{T}, i::Integer) where {T} = GC.@preserve a Core.Intrinsics.atomic_pointerref(pointer(a, i), :monotonic)
