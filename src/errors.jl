# Errors and the notes results carry.

"""
    TiesError(msg)

What went wrong, in words a user can act on.
"""
struct TiesError <: Exception
    msg::String
end
Base.showerror(io::IO, e::TiesError) = print(io, "TiesError: ", e.msg)

# Levenshtein distance, for "did you mean" suggestions.
function distance_between(a::AbstractString, b::AbstractString)
    a, b = collect(a), collect(b)
    d = collect(0:length(b))
    for i in eachindex(a)
        prev, d[1] = d[1], i
        for j in eachindex(b)
            prev, d[j+1] = d[j+1], min(d[j+1] + 1, d[j] + 1, prev + (a[i] != b[j]))
        end
    end
    d[end]
end

function suggest(name, options)
    best = sort!([o for o in options if distance_between(string(name), string(o)) <= 2]; by = o -> distance_between(string(name), string(o)))
    isempty(best) ? "" : "; did you mean `$(first(best))`?"
end

"""
    Note

One decision a computation made that the user did not specify: which
property, the value chosen, the rule that chose it and why. Charts.jl calls
these defaults-as-rules and prints them with `explain`; here every result
carries its own.
"""
struct Note
    property::String
    value::String
    rule::String
    because::String
end

note(property, value, rule, because = "") = Note(string(property), string(value), string(rule), string(because))

"""
How an iteration ended, as notes written from what happened: its rounds and
the last change set against the tolerance, and, when the rounds ran out with
the change still at or above it, that the values had not settled. `rule`
begins the notes' rules (`pagerank` gives `pagerank-converged` and
`pagerank-maxiter`) and `what` names the change measured.
"""
function convergence_notes(rule::String, what::String, iters::Int, change::Float64, tol::Float64, maxiter::Int)
    settled = change < tol
    notes = Note[note("iterations", iters, rule * "-converged", "$what $(sprintf_g(change)) $(settled ? "<" : "≥") tol = $(sprintf_g(tol))")]
    settled || push!(notes, note("converged", "no", rule * "-maxiter", "stopped after maxiter = $maxiter iterations"))
    notes
end

function Base.show(io::IO, n::Note)
    print(io, rpad(n.property, 14), " ", n.value)
    isempty(n.rule) || print(io, "  [", n.rule, "]")
    isempty(n.because) || print(io, "  ", n.because)
end

# Integers with thousands separators, as the reports print them.
function thousands(n::Integer)
    s = string(abs(n))
    parts = String[]
    while length(s) > 3
        pushfirst!(parts, s[end-2:end])
        s = s[1:end-3]
    end
    pushfirst!(parts, s)
    (n < 0 ? "-" : "") * join(parts, ",")
end
