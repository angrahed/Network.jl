# Prints a digest of a network and its measures, computed with every threaded
# path forced on; the suite runs it on 2, 3 and 7 threads and compares.
using Ties
const T = Ties
T.PARALLEL_AT[] = 64
n = 2000
a = string.([mod(i * 7919, n) + 1 for i in 1:30_000])
b = [mod(i * 104_729 + 13, 1700) + 1 for i in 1:30_000]
w = [Float64(mod(i, 13)) + 1 for i in 1:30_000]
g = network((a = a, b = string.(b), w = w); from = :a, to = :b, weight = :w, multi = :sum)
u = network((a = a, b = string.(b), w = w); from = :a, to = :b, weight = :w, multi = :sum, directed = false)
parts = Any[g.keys, g.outnbr, g.outw, g.innbr, g.inpos, u.outnbr, u.outw]
for m in (betweenness(), closeness(mode = :in), harmonic(), :c => betweenness(cost = inv), pagerank(), eigenvector(),
          katz(alpha = 0.001), hubs(), components(), coreness(), constraint(), concentration(index = :gini), clustering())
    push!(parts, parent(T.compute(m isa Pair ? last(m) : m, g)))
end
push!(parts, parent(clustering(u; method = :barrat)), parent(betweenness(g; sample = 3000, seed = 7)))
push!(parts, Ties.triads(g).count, reciprocity(g), transitivity(u), parent(tiebetweenness(u)))
println(hash(parts))
