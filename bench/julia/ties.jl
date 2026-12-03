# Ties.jl on one task: julia --project=. -t N julia/ties.jl <dataset> <task>
include("common.jl")
using Ties
const T = Ties
ds, task = ARGS[1], ARGS[2]
if ds == "baci2022"
    t = (i = readvec(Int32, "baci2022.i.i32"), j = readvec(Int32, "baci2022.j.i32"), v = readvec(Float64, "baci2022.v.f64"))
    task == "load" && (report("ties", ds, task, 0, 0, length(t.i)); exit())
    if task == "memory"
        t1 = @elapsed g = network(t; from = :i, to = :j, weight = :v, multi = :sum)
        report("ties", ds, task, t1, 0, "$(Base.summarysize(g)) bytes")
        exit()
    end
    t1 = @elapsed g = network(t; from = :i, to = :j, weight = :v, multi = :sum)
    t2 = @elapsed g = network(t; from = :i, to = :j, weight = :v, multi = :sum)
    report("ties", ds, task, t1, t2, "$(nnodes(g)) nodes $(nties(g)) ties")
    exit()
end
s, d = pairs_of(ds)
task == "load" && (report("ties", ds, task, 0, 0, length(s)); exit())
build() = network((src = s, dst = d); from = :src, to = :dst, directed = DIRECTED[ds], multi = :first)
if task == "memory"                       # one build, for the peak memory of building alone
    t1 = @elapsed g = build()
    report("ties", ds, task, t1, 0, "$(Base.summarysize(g)) bytes")
    exit()
end
if task == "build"
    t1 = @elapsed g = build()
    g = nothing; GC.gc()
    t2 = @elapsed g = build()
    report("ties", ds, task, t1, t2, "$(nnodes(g)) nodes $(nties(g)) ties $(Base.summarysize(g)) bytes")
    exit()
end
g = build()
source = T.nodeid(g, s[1])                 # the first endpoint in the file, as the other tools start from
s = d = nothing
GC.gc()
run(f) = (t1 = @elapsed r = f(); t2 = @elapsed r = f(); (t1, t2, r))
t1, t2, r = if task == "pagerank"
    run(() -> pagerank(g; tol = 1e-10))
elseif task == "components"
    run(() -> components(g))
elseif task == "coreness"
    run(() -> coreness(g))
elseif task == "transitivity"
    run(() -> transitivity(g))
elseif task == "bfs"
    run(() -> T.bfs_levels(g, source, :out))
elseif task == "betweenness"
    run(() -> betweenness(g))
elseif task == "closeness"
    run(() -> closeness(g))
elseif task == "sampled"
    run(() -> betweenness(g; sample = 10_000))
end
summary = r isa Partition ? "$(length(sizes(r))) components" : r isa Real ? string(r) :
          r isa Scores ? "max $(maximum(filter(!isnan, parent(r))))" : "reached $(count(>=(0), r))"
report("ties", ds, task, t1, t2, summary)
