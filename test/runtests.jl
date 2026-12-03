using Ties
using Test
using Tables
using DataFrames
using PooledArrays
using SparseArrays

const T = Ties

# Run part of the suite: Pkg.test(test_args = ["build", "igraph"]) runs the testsets whose names
# contain either word.
selected(name) = isempty(ARGS) || any(a -> occursin(lowercase(a), lowercase(name)), ARGS)

const DATA = joinpath(@__DIR__, "data")

# A CSV file as a named tuple of columns: numbers where every value parses, strings otherwise.
function readcsv(path)
    lines = readlines(path)
    header = splitcsv(lines[1])
    fields = [splitcsv(l) for l in lines[2:end]]
    cols = map(eachindex(header)) do j
        raw = [r[j] for r in fields]
        nums = tryparse.(Float64, replace.(raw, "NA" => "NaN"))
        if all(!isnothing, nums)
            all(x -> isfinite(x) && x == round(x), nums) && !any(isempty, raw) ? Int.(nums) : Float64.(nums)
        else
            String.(raw)
        end
    end
    NamedTuple{Tuple(Symbol.(header))}(Tuple(cols))
end

# One line's fields; commas inside double quotes stay in their field.
function splitcsv(line)
    out = String[]
    buf = IOBuffer()
    quoted = false
    for c in line
        if c == '"'
            quoted = !quoted
        elseif c == ',' && !quoted
            push!(out, String(take!(buf)))
        else
            print(buf, c)
        end
    end
    push!(out, String(take!(buf)))
    out
end

const EXPECTED = Tables.rowtable(readcsv(joinpath(DATA, "expected.csv")))

"igraph's (or sna's) values for one measure, as key => value."
function expected(net, measure, options = "")
    rows = [r for r in EXPECTED if r.network == net && r.measure == measure && r.options == options]
    isempty(rows) && error("no fixture for $net, $measure, $options")
    Dict(string(r.key) => r.value for r in rows)
end
expected1(net, measure, options = "") = only(values(expected(net, measure, options)))

const DIRECTED_T = let t = readcsv(joinpath(DATA, "directed.csv"))
    (from = String.(t.from), to = String.(t.to), weight = Float64.(t.weight))
end
const UNDIRECTED_T = readcsv(joinpath(DATA, "undirected.csv"))
const UNDIRECTED_N = let t = readcsv(joinpath(DATA, "undirected_nodes.csv"))
    (id = string.(t.id), group = t.group, size = t.size)
end

function testnet(name)
    name == "karate" && return T.karate()
    name == "florentine" && return T.florentine()
    name == "directed" && return network(DIRECTED_T; from = :from, to = :to, weight = :weight)
    name == "undirected" && return network((a = string.(UNDIRECTED_T.a), b = string.(UNDIRECTED_T.b), w = UNDIRECTED_T.w);
                                           from = :a, to = :b, weight = :w, directed = false, nodes = UNDIRECTED_N, key = :id)
    error(name)
end
const QUIET = Ref(get(ENV, "TIES_QUIET", "") == "1")
const NETS = ("karate", "florentine", "directed", "undirected")

"Values in the network's node order compared with igraph's, by key."
function agrees(g, values, fixture::Dict; rtol = 1e-9, atol = 1e-12)
    ok = true
    for (i, k) in enumerate(g.keys)
        e = fixture[string(k)]
        v = values[i]
        good = (isnan(e) && isnan(v)) || isapprox(v, e; rtol, atol)
        good || (ok = false; QUIET[] || @info "differs" key = k ours = v igraph = e)
    end
    @test ok
end

include("build.jl")
include("igraph.jl")
include("measures.jl")
include("groups.jl")
include("layouts.jl")
