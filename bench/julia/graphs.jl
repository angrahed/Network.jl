# Graphs.jl on one task: julia --project=. julia/graphs.jl <dataset> <task>
include("common.jl")
using Graphs
ds, task = ARGS[1], ARGS[2]
s, d = pairs_of(ds)
task == "load" && (report("graphs", ds, task, 0, 0, length(s)); exit())
n = Int(max(maximum(s), maximum(d))) + 1
function build()
    es = Edge{Int32}.(s .+ Int32(1), d .+ Int32(1))
    DIRECTED[ds] ? SimpleDiGraphFromIterator(es) : SimpleGraphFromIterator(es)
end
if task == "memory"
    t1 = @elapsed g = build()
    report("graphs", ds, task, t1, 0, "$(Base.summarysize(g)) bytes")
    exit()
end
if task == "build"
    t1 = @elapsed g = build()
    t2 = @elapsed g = build()
    report("graphs", ds, task, t1, t2, "$(nv(g)) nodes $(ne(g)) edges $(Base.summarysize(g)) bytes")
    exit()
end
g = build()
source = Int(s[1]) + 1                     # the first endpoint in the file; Orkut has no node 0
s = d = nothing
GC.gc()
run(f) = (t1 = @elapsed r = f(); t2 = @elapsed r = f(); (t1, t2, r))
t1, t2, r = if task == "pagerank"
    run(() -> pagerank(g, 0.85, 100, 1e-10))
elseif task == "components"
    run(() -> is_directed(g) ? weakly_connected_components(g) : connected_components(g))
elseif task == "coreness"
    run(() -> core_number(g))
elseif task == "transitivity"
    run(() -> global_clustering_coefficient(is_directed(g) ? SimpleGraph(g) : g))
elseif task == "bfs"
    run(() -> gdistances(g, source))
elseif task == "betweenness"
    run(() -> betweenness_centrality(g; normalize = false))
elseif task == "closeness"
    run(() -> closeness_centrality(g))
end
summary = r isa Real ? string(r) : r isa Vector{<:Vector} ? "$(length(r)) components" : "max $(maximum(r))"
report("graphs", ds, task, t1, t2, summary)
