# Loading the benchmark's inputs, shared by the Julia scripts.
const DATA = joinpath(@__DIR__, "..", "data")
readvec(T, name) = (path = joinpath(DATA, name); v = Vector{T}(undef, filesize(path) ÷ sizeof(T)); read!(path, v); v)
const DIRECTED = Dict("livejournal" => true, "orkut" => false, "enron" => false)
pairs_of(ds) = (readvec(Int32, "$ds.src.i32"), readvec(Int32, "$ds.dst.i32"))
function report(tool, ds, task, t1, t2, summary)
    println("RESULT,", tool, ",", Threads.nthreads(), ",", ds, ",", task, ",", round(t1, digits = 4), ",", round(t2, digits = 4), ",", summary)
end
