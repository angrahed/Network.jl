# A precompiled workload on DataFrames, the commonest source, so that the first
# network built from one does not compile.
module TiesDataFramesExt

using Ties
using DataFrames: DataFrame
using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    df = DataFrame(a = ["x", "y", "z", "x"], b = ["y", "z", "x", "z"], w = [1.0, 2.0, 3.0, 4.0])
    @compile_workload begin
        g = network(df; from = :a, to = :b, weight = :w)
        nodes(g, degree(), strength(), pagerank())
        ties(g)
        profile(g)
    end
end

end
