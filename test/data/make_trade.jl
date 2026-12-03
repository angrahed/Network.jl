# Writes test/data/trade.csv, the exports of 25 countries in 40 products that
# the complexity fixtures read. Committed, so the suite needs neither this
# script nor its seed. Countries have a capability and products a difficulty;
# a country exports a product more often, and more of it, when its capability
# exceeds the product's difficulty, so the table is nested as trade is.
using Random

rng = Xoshiro(20261202)
cap = sort(rand(rng, 25); rev = true)
diff = rand(rng, 40)
rows = Tuple{String,String,Float64}[]
for c in 1:25, p in 1:40
    chance = cap[c] > diff[p] ? 0.85 : 0.25
    rand(rng) < chance || continue
    value = round(exp(randn(rng) + 2 * (cap[c] - diff[p]) + 3); digits = 2)
    push!(rows, ("C" * lpad(c, 2, '0'), "P" * lpad(p, 2, '0'), value))
end
shuffle!(rng, rows)
open(joinpath(@__DIR__, "trade.csv"), "w") do io
    println(io, "country,product,value")
    for (c, p, v) in rows
        println(io, c, ",", p, ",", v)
    end
end
println(length(rows), " rows")
