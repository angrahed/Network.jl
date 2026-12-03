# Measures as values.
#
# Called on a network, a measure computes at once: `pagerank(g)`. Called
# without one, it is a description, `pagerank(damping = 0.9)`, which `nodes`
# and `ties` compute together. A plan groups the descriptions into passes over
# the network, so that measures sharing a pass (betweenness and closeness both
# need shortest paths from every node) are computed in one.

"""
    Measure

A measure not yet computed: its kind and the options given. Call it on a
network to compute it, or pass it to [`nodes`](@ref) or [`ties`](@ref).
"""
struct Measure{K}
    opts::NamedTuple
end

const OPTIONS = Dict{Symbol,Tuple}()
const DOCNAMES = Dict{Symbol,String}()

function Measure{K}(opts::NamedTuple, check::Bool) where {K}
    allowed = get(OPTIONS, K, ())
    for k in keys(opts)
        k in allowed || throw(TiesError("`$K` takes no option `$k`" * (isempty(allowed) ? "" : "; its options are " * join(allowed, ", ")) * suggest(k, allowed)))
    end
    Measure{K}(opts)
end

kind(::Measure{K}) where {K} = K
opt(m::Measure, k::Symbol, default) = get(m.opts, k, default)

(m::Measure)(g::Network) = compute(m, g)

function Base.show(io::IO, m::Measure{K}) where {K}
    print(io, K, "(", join(("$k = $(repr(v))" for (k, v) in pairs(m.opts)), ", "), ")")
end
Base.:(==)(a::Measure{K}, b::Measure{K}) where {K} = a.opts == b.opts

# Defines `name(g; options...)`, which computes, and `name(; options...)`, which describes.
macro measure(name, options)
    K = QuoteNode(name)
    quote
        OPTIONS[$K] = $(esc(options))
        Base.@__doc__ function $(esc(name)) end
        $(esc(name))(g::Network; kw...) = compute(Measure{$K}(values(kw), true), g)
        $(esc(name))(; kw...) = Measure{$K}(values(kw), true)
    end
end

# What each kind of measure says about itself; methods for each kind are with its code.
level(::Measure) = :node                            # :node or :tie
defaultname(m::Measure{K}) where {K} = moded(K, m)
sweepkey(::Measure, g) = nothing                     # measures with the same key share a sweep of shortest paths
passname(m::Measure, g) = string(kind(m))

# A name with the direction appended when it is not the measure's default.
function moded(base::Symbol, m::Measure, default::Symbol = :all)
    mode = opt(m, :mode, default)
    mode === default ? base : Symbol(base, "_", mode)
end

"The mode a measure uses on network `g`: `:all` on an undirected one, whatever was asked."
function modeof(m::Measure, g::Network, default::Symbol)
    mode = checkmode(opt(m, :mode, default))
    g.directed ? mode : :out
end

# ---- plans ----

"One pass over the network and the measures it gives."
struct Pass
    kind::Symbol                      # :sweep, or :single for a measure computed alone
    key::Any
    measures::Vector{Pair{Symbol,Measure}}
    text::String
end

"""
    Ties.plan(g, measures...)

How `nodes(g, measures...)` would compute the measures: the passes over the
network, and which measures each gives.
"""
struct Plan
    passes::Vector{Pass}
    network::String
end

function plan(g::Network, measures...)
    Plan(make_plan(g, named_measures(collect(Any, measures))), sprint(show, g))
end

function Base.show(io::IO, p::Plan)
    print(io, "Plan for ", p.network, ": ", length(p.passes), " pass", length(p.passes) == 1 ? "" : "es")
    for (i, pass) in enumerate(p.passes)
        print(io, "\n  ", i, ". ", pass.text, " → ", join(first.(pass.measures), ", "))
    end
end

function named_measures(items::Vector{Any})
    out = Pair{Symbol,Measure}[]
    for it in items
        if it isa Measure
            push!(out, defaultname(it) => it)
        elseif it isa Pair && it.second isa Measure
            push!(out, Symbol(it.first) => it.second)
        elseif it isa Pair && it.second isa Function && !(it.second isa Measure)
            throw(TiesError("`$(it.first) => $(it.second)` names a function, not a measure; write the measure with parentheses, as in `pagerank()`"))
        elseif it isa Function
            throw(TiesError("`$it` is a function, not a measure; write it with parentheses, as in `$(it)()`"))
        else
            throw(TiesError("expected a measure, such as `pagerank()` or `:name => degree(mode = :in)`; got $(repr(it))"))
        end
    end
    out
end

function make_plan(g::Network, named::Vector{Pair{Symbol,Measure}})
    passes = Pass[]
    sweeps = Dict{Any,Int}()
    for (nm, m) in named
        key = sweepkey(m, g)
        if key === nothing
            push!(passes, Pass(:single, nothing, Pair{Symbol,Measure}[nm => m], passname(m, g)))
        elseif haskey(sweeps, key)
            push!(passes[sweeps[key]].measures, nm => m)
        else
            push!(passes, Pass(:sweep, key, Pair{Symbol,Measure}[nm => m], sweep_text(key)))
            sweeps[key] = length(passes)
        end
    end
    passes
end

"Runs the measures, in the order given, at the given level (:node or :tie)."
function run_measures(g::Network, items::Vector{Any}, lvl::Symbol)
    named = named_measures(items)
    for (nm, m) in named
        level(m) === lvl || throw(TiesError("`$(kind(m))` gives one value per $(level(m)); " *
                                            (lvl === :node ? "use it in `ties(g, …)`" : "use it in `nodes(g, …)`")))
    end
    results = Dict{Symbol,Any}()
    for pass in make_plan(g, named)
        if pass.kind === :sweep
            out = run_sweep(g, pass.key, Measure[last(p) for p in pass.measures])
            for ((nm, _), r) in zip(pass.measures, out)
                results[nm] = r
            end
        else
            nm, m = only(pass.measures)
            results[nm] = compute(m, g)
        end
    end
    Pair{Symbol,Any}[nm => results[nm] for (nm, _) in named]
end

function scores(values::Vector, name::Symbol, notes::Vector{Note}, g::Network)
    Scores(values, name, notes, g.keys)
end
