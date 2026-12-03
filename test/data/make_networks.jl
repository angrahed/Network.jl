# Writes the two random test networks that test/R/fixtures.R reads. The CSV
# files are committed, so the suite needs neither this script nor its seed.
using Random

rng = Xoshiro(20261201)

# Directed and weighted: 60 nodes named n01…n60, nodes 51–60 a world apart,
# some ties returned, some nodes with no ties out, integer weights 1–9.
function directed(rng)
    pairs = Set{Tuple{Int,Int}}()
    while length(pairs) < 230
        a = rand(rng, 1:50); b = rand(rng, 1:50)
        a == b || rand(rng) < 0.2 && b > 45 || push!(pairs, (a, b))   # nodes 46–50 rarely send
    end
    for (a, b) in collect(pairs)
        rand(rng) < 0.25 && b <= 45 && push!(pairs, (b, a))
    end
    while length(pairs) < 230 + 80 + 20
        a = rand(rng, 51:60); b = rand(rng, 51:60)
        a == b || push!(pairs, (a, b))
    end
    filter!(p -> p[1] ∉ (47, 48), pairs)                             # two nodes that send nothing
    rows = shuffle(rng, collect(pairs))
    name(i) = "n" * lpad(i, 2, '0')
    open(joinpath(@__DIR__, "directed.csv"), "w") do io
        println(io, "from,to,weight")
        for (a, b) in rows
            println(io, name(a), ",", name(b), ",", rand(rng, 1:9))
        end
    end
end

# Undirected and weighted: 50 nodes, three components and two nodes with no
# ties (listed in the node table only), weights with two decimals.
function undirected(rng)
    pairs = Set{Tuple{Int,Int}}()
    blocks = (1:30, 31:42, 43:48)
    for (b, m) in zip(blocks, (75, 25, 8))
        while count(p -> p[1] in b, pairs) < m
            a, c = rand(rng, b), rand(rng, b)
            a == c || push!(pairs, minmax(a, c))
        end
    end
    rows = shuffle(rng, collect(pairs))
    open(joinpath(@__DIR__, "undirected.csv"), "w") do io
        println(io, "a,b,w")
        for (a, c) in rows
            println(io, a, ",", c, ",", round(0.5 + 4.5 * rand(rng); digits = 2))
        end
    end
    open(joinpath(@__DIR__, "undirected_nodes.csv"), "w") do io
        println(io, "id,group,size")
        for v in 1:50
            println(io, v, ",", rand(rng, ("a", "b", "c")), ",", rand(rng, 1:100))
        end
    end
end

directed(rng)
undirected(rng)
