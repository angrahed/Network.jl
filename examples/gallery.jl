# The chart layer's gallery: each kind of network chart on real data, written
# as PNG, PDF and HTML. Run from the package folder, in the neighbours'
# environment (which develops Ties and Charts from their folders):
#
#   julia --project=test/neighbours examples/gallery.jl [folder]
#
# The world-trade charts need BACI 2022 and the Enron chart the SNAP file, as
# `bench/prepare.jl` leaves them in bench/data; without them they are skipped.

using Ties, Charts
const T = Ties

out = isempty(ARGS) ? joinpath(@__DIR__, "gallery") : ARGS[1]
mkpath(out)
DATA = joinpath(@__DIR__, "data")
BENCH = joinpath(@__DIR__, "..", "bench", "data")

# A small CSV as a named tuple of columns: whole numbers where every value is one, text otherwise.
function readcsv(path)
    lines = readlines(path)
    header = Symbol.(split(lines[1], ","))
    rows = [split(l, ",") for l in lines[2:end]]
    cols = map(eachindex(header)) do j
        raw = String[r[j] for r in rows]
        all(x -> tryparse(Int, x) !== nothing, raw) ? parse.(Int, raw) : raw
    end
    NamedTuple{Tuple(header)}(Tuple(cols))
end

readraw(path, ::Type{T}) where {T} = (v = Vector{T}(undef, filesize(path) ÷ sizeof(T)); read!(path, v); v)

charts = Pair{String,Any}[]

# ---- the textbook networks ----

k = T.karate()
f = T.florentine()
s = T.southernwomen()

push!(charts, "karate" => chart(k; color = communities(), title = "Zachary's karate club falls into four groups",
    subtitle = "Friendships among 34 members; size by degree, colour by Leiden community", source = "Source: Zachary (1977)"))
push!(charts, "florentine" => chart(f; size = betweenness(), title = "The Medici sat between the other families",
    subtitle = "Marriages among Florentine families, about 1430; size by betweenness", source = "Source: Padgett and Ansell (1993)"))
push!(charts, "southern-women" => chart(s; title = "Two circles of Southern Women",
    subtitle = "Women of Natchez and the 14 events of 1935 each attended", source = "Source: Davis, Gardner and Gardner (1941)"))
push!(charts, "karate-matrix" => chart(k; kind = :matrix, title = "The club's two halves, as a matrix",
    subtitle = "Ties between members, ordered by community", source = "Source: Zachary (1977)"))
push!(charts, "florentine-arcs" => chart(f; layout = :arc, title = "Florentine marriages as an arc diagram",
    subtitle = "Families in the order of their communities; size by degree", source = "Source: Padgett and Ansell (1993)"))
push!(charts, "florentine-rings" => chart(f; layout = layout(:concentric; center = "Medici"), size = degree(),
    title = "Most families were two marriages from the Medici", subtitle = "Rings by steps from the Medici", source = "Source: Padgett and Ansell (1993)"))

# ---- a directed network: Coleman's high-school friendships ----

col = network(readcsv(joinpath(DATA, "coleman.csv")); from = :from, to = :to, key = :boy)
push!(charts, "coleman" => chart(col; color = communities(), size = degree(mode = :in),
    title = "Friendship among 73 boys runs in cliques", subtitle = "Each boy's named friends, autumn; ties narrow towards the friend named; size by times named",
    source = "Source: Coleman (1964), via the R package sna"))

# ---- a weighted network: Les Misérables ----

lm = network(readcsv(joinpath(DATA, "lesmis.csv")); from = :a, to = :b, weight = :scenes, directed = false, key = :character)
push!(charts, "lesmis" => chart(data(lm, :ties) * mapping(size = :scenes) * link() +
                                data(lm, :nodes) * mapping(size = strength(), color = communities(method = :infomap)) * point() +
                                data(lm, :nodes) * text(),
                                layout(:groups; labels = 12);
    title = "Les Misérables, chapter by chapter, falls into its plots", subtitle = "Characters who share scenes, by Infomap's modules, each laid out apart",
    source = "Source: Knuth (1993), via NetworkX"))
push!(charts, "lesmis-tree" => chart(backbone(lm; method = :spanningtree); layout = layout(:radial; root = "Valjean"), size = strength(),
    title = "Every character within four strong ties of Valjean", subtitle = "The maximum spanning tree of shared scenes, levels on circles about Valjean",
    source = "Source: Knuth (1993), via NetworkX"))
push!(charts, "lesmis-force" => chart(lm; layout = :force, size = strength(), color = communities(),
    title = "Valjean holds the novel together", subtitle = "Characters who share scenes; a force-directed layout, size by scenes shared",
    source = "Source: Knuth (1993), via NetworkX"))

# ---- world trade, 2022 ----

if isfile(joinpath(BENCH, "baci2022.i.i32"))
    i, j, kk = (readraw(joinpath(BENCH, "baci2022.$c.i32"), Int32) for c in ("i", "j", "k"))
    v = readraw(joinpath(BENCH, "baci2022.v.f64"), Float64)
    codes = readlines(`unzip -p $(joinpath(BENCH, "BACI_HS17_V202501.zip")) country_codes_V202501.csv`)
    iso = Dict{Int32,String}()
    for l in codes[2:end]
        p = split(l, ",")
        iso[parse(Int32, p[1])] = p[end]                     # country_code, …, country_iso3
    end
    name(c) = get(iso, c, string(c))
    trade = network((exporter = name.(i), importer = name.(j), value = v); from = :exporter, to = :importer, weight = :value,
                    multi = :sum, key = :iso3)
    push!(charts, "world-trade" => chart(trade; size = strength(mode = :in), color = communities(),
        title = "World trade has a few hubs", subtitle = "Exports between countries, 2022, the ties that stand out from each country's trade; size by imports",
        source = "Source: CEPII, BACI HS17"))
    # the product space of two-digit chapters
    cp = network((iso3 = name.(i), chapter = string.(lpad.(kk .÷ 10_000, 2, '0')), value = v); modes = (:iso3, :chapter),
                 weight = :value, multi = :sum)
    ps = proximity(cp)
    push!(charts, "product-space" => chart(ps; size = strength(), color = communities(),
        title = "The product space of 2022", subtitle = "Two-digit HS chapters tied by how often countries export both with an advantage",
        source = "Source: CEPII, BACI HS17; Hidalgo et al. (2007)"))
end

# ---- a large network: Enron's email, as communities ----

if isfile(joinpath(BENCH, "enron.src.i32"))
    es, ed = readraw(joinpath(BENCH, "enron.src.i32"), Int32), readraw(joinpath(BENCH, "enron.dst.i32"), Int32)
    enron = giant(network((a = es, b = ed); from = :a, to = :b, directed = false, multi = :first))
    push!(charts, "enron" => chart(enron; layout = layout(:auto; aggregate = 1000), size = :members, labels = 0,
        title = "Enron's email in communities", subtitle = "The largest component's 33,696 addresses as one node per Leiden community, sized by its members",
        source = "Source: Klimt and Yang (2004), via SNAP"))
end

for (nm, c) in charts
    t = @elapsed for ext in ("png", "pdf", "html")
        save(joinpath(out, "$nm.$ext"), c)
    end
    println(rpad(nm, 18), round(t; digits = 1), " s")
end
println("wrote $(length(charts)) charts to $out")
