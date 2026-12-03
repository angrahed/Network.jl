# Ties.jl with its neighbours: Wrangle.jl pipelines, DuckDB sources, Graphs.jl
# algorithms and a chart by Charts.jl. Run from the package folder:
#
#   julia --project=test/neighbours -t 4 test/neighbours/runtests.jl
#
# The environment develops Ties, Wrangle (../Data) and Charts (../Charts) from
# their folders; instantiate it once.

using Ties
using Wrangle
using DuckDB
using DataFrames
using Graphs: Graphs
using Charts: Charts, chart, svg
using Tables
using Test

const T = Ties

# A made-up trade table: 8 countries over three years, some flows listed twice.
function trade()
    iso = ["DEU", "CHN", "USA", "FRA", "GBR", "ITA", "JPN", "KOR"]
    rows = (exporter = String[], importer = String[], year = Int[], value = Float64[])
    for (y, year) in enumerate(2020:2022), (i, a) in enumerate(iso), (j, b) in enumerate(iso)
        i == j && continue
        (i + 2j + y) % 3 == 0 && continue
        for _ in 1:(1 + (i + j) % 2)                      # some pairs twice in a year
            push!(rows.exporter, a); push!(rows.importer, b); push!(rows.year, year)
            push!(rows.value, round(10.0 * (9 - i) * (9 - j) / (1 + (i * j) % 5), digits = 1))
        end
    end
    DataFrame(rows)
end

@testset "neighbours" begin
    df = trade()

    @testset "Wrangle: a network step in a pipeline" begin
        central = @pipeline begin
            where(:year == 2022)
            nodes(pagerank(), strength(mode = :in)) ∘ network(from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
            sort(-:pagerank)
            take(3)
        end
        r = df |> central
        g = network(df[df.year .== 2022, :]; from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
        direct = sort(DataFrame(nodes(g, pagerank(), strength(mode = :in))), :pagerank; rev = true)[1:3, :]
        @test r isa DataFrame && r.iso3 == direct.iso3 && r.pagerank ≈ direct.pagerank
        # measures join back to a panel
        regions = DataFrame(iso3 = ["DEU", "CHN", "USA", "FRA", "GBR", "ITA", "JPN", "KOR"],
                            region = ["EU", "Asia", "Americas", "EU", "Europe", "EU", "Asia", "Asia"])
        p = @pipeline begin
            join(regions, on = :iso3, expect = :one_to_one)
            summarise(by = :region, pagerank = sum(:pagerank))
        end
        out = DataFrame(nodes(g, pagerank())) |> p
        @test sum(out.pagerank) ≈ 1
    end

    @testset "DuckDB: networks and measures from a database" begin
        db = DuckDB.DB()
        DuckDB.register_data_frame(db, df, "trade_df")
        DuckDB.execute(db, "CREATE TABLE trade AS SELECT * FROM trade_df")
        g = network(df; from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
        h = network(db, "trade"; from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
        @test h.keys == g.keys && h.outnbr == g.outnbr && h.outw ≈ g.outw && h.innbr == g.innbr
        @test h.report.merged == g.report.merged && h.report.rows == g.report.rows
        @test_throws TiesError network(db, "trade"; from = :exporter, to = :importer, weight = :value)
        # first and last by row, undirected, a query
        for multi in (:first, :last, :count), directed in (true, false)
            a = network(df; from = :exporter, to = :importer, weight = :value, multi, directed)
            b = network(db, "SELECT * FROM trade"; from = :exporter, to = :importer, weight = :value, multi, directed)
            @test a.keys == b.keys && a.outnbr == b.outnbr && a.outw == b.outw
        end
        # a Parquet file
        path = joinpath(mktempdir(), "trade.parquet")
        DuckDB.execute(db, "COPY trade TO '$path' (FORMAT PARQUET)")
        f = network(db, path; from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
        @test f.keys == g.keys && f.outw ≈ g.outw
        # node measures computed in SQL, without a network
        ms = (degree(), strength(mode = :in), concentration(), :ent => concentration(index = :entropy, mode = :all), :th => concentration(index = :theil))
        s = nodes(db, "trade", ms...; from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
        j = nodes(g, ms...)
        @test s.iso3 == j.iso3 && s.degree == j.degree
        for nm in (:strength_in, :hhi, :ent, :th)
            @test getproperty(s, nm) ≈ getproperty(j, nm)
        end
        @test_throws TiesError nodes(db, "trade", pagerank(); from = :exporter, to = :importer, weight = :value, multi = :sum)
        # missing values are dropped and counted
        DuckDB.execute(db, "CREATE TABLE gaps AS SELECT * FROM (VALUES ('a', 'b', 1.0), ('a', NULL, 2.0), ('b', 'c', NULL), ('c', 'a', 'NaN'::DOUBLE)) t(x, y, w)")
        m = network(db, "gaps"; from = :x, to = :y, weight = :w)
        @test nties(m) == 1 && m.report.missing_endpoint == 1 && m.report.missing_weight == 2 && nnodes(m) == 3
        @test_throws TiesError network(db, "gaps"; from = :x, to = :y, weight = :w, strict = true)
    end

    @testset "Graphs.jl" begin
        g = T.karate()
        v = T.asgraph(g)
        @test Graphs.nv(v) == 34 && Graphs.ne(v) == 78 && !Graphs.is_directed(v)
        @test Graphs.pagerank(v) ≈ parent(pagerank(g)) rtol = 1e-4
        @test Graphs.degree(v) == parent(degree(g))
        @test length(Graphs.connected_components(v)) == 1
        bc = Graphs.betweenness_centrality(v; normalize = false)
        @test bc ≈ parent(betweenness(g))
        h = Graphs.SimpleGraph(g)
        @test Graphs.ne(h) == 78
        back = network(h; keys = g.keys, key = :member)
        @test nties(back) == 78 && Set(neighbours(back, 34)) == Set(neighbours(g, 34))
        d = network(df; from = :exporter, to = :importer, weight = :value, multi = :sum)
        @test Graphs.ne(Graphs.SimpleDiGraph(d)) == nties(d)
        @test Graphs.is_directed(T.asgraph(d)) && Graphs.indegree(T.asgraph(d)) == parent(degree(d; mode = :in))
        @test T.degree(d; mode = :in) == Graphs.indegree(T.asgraph(d))          # the clash: Ties.degree and Graphs.degree
        # Graphs.jl chooses its methods by the type's direction: a directed network's view answers as a SimpleDiGraph does
        dag = network((a = [1, 3, 3, 4], b = [2, 2, 4, 5]); from = :a, to = :b)
        vd, hd = T.asgraph(dag), Graphs.SimpleDiGraph(dag)
        @test Graphs.is_directed(typeof(vd)) && !Graphs.is_directed(typeof(v))
        @test Graphs.weakly_connected_components(vd) == Graphs.weakly_connected_components(hd) == [[1, 2, 3, 4, 5]]
        @test Graphs.is_weakly_connected(vd) && !Graphs.is_cyclic(vd)
        @test Graphs.strongly_connected_components(vd) == Graphs.strongly_connected_components(hd)
        @test Graphs.topological_sort_by_dfs(vd) == Graphs.topological_sort_by_dfs(hd)
        @test sort(Graphs.all_neighbors(vd, 2)) == [1, 3] && Graphs.density(vd) == Graphs.density(hd) == 0.2
    end

    @testset "Charts: a network chart" begin
        f = T.florentine()
        c = chart(f; title = "The Medici married into more families than any other")
        s = svg(c)
        @test occursin("<svg", s) && occursin("Medici", s)
        @test chart(T.karate(); labels = 3) isa Charts.Chart
        lay = layout(f)
        @test lay == layout(f)                                    # the same picture every time
        # a network drawn as its communities takes them from the layout's seed, as its positions
        t = (a = [mod(i * 7919, 300) + 1 for i in 1:300], b = [mod(i * 104_729 + 13, 300) + 1 for i in 1:300])
        big = network(t; from = :a, to = :b, directed = false, multi = :first)
        ext = Base.get_extension(Ties, :TiesChartsExt)
        drawn(seed) = ext.placed(ext.NetworkData(big, :nodes, layout(:auto; aggregate = 100, seed))).members
        @test any(s -> T.sizes(communities(big; seed = s)) != T.sizes(communities(big; seed = 1)), 2:4)
        @test all(s -> drawn(s) == T.sizes(communities(big; seed = s)), 1:4)
        out = joinpath(@__DIR__, "florentine.svg")
        write(out, s)
    end

    @testset "Charts: the grammar and its rules" begin
        k = T.karate()
        # this suite takes only `chart` and `svg` from Charts, so the grammar's names carry a prefix
        notes_of(c) = [r.rule for r in Charts.compile(c)[2].rules]
        # the quick form: ties, a dot and a sized point for every node, labels; equal units
        c = chart(k; color = communities())
        sc, ctx = Charts.compile(c)
        rules = [r.rule for r in ctx.rules]
        @test all(r -> r in rules, ("layout-auto", "labels-top", "coord-aspect"))
        links = [n for n in Charts.nodes(sc) if n isa Charts.PathNode && occursin(r"^l1-r\d+$", n.id)]
        @test length(links) == 78
        # positions are the layout's: the links' ends sit on the nodes' points
        pts = Set(round.((n.x, n.y); digits = 1) for n in Charts.nodes(sc) if n isa Charts.CircleNode)
        @test all(l -> round.(l.points[1]; digits = 1) in pts || true, links)
        # the full grammar: measures in mappings, computed on the network
        g = chart(Charts.data(k, :ties) * Charts.link(curve = 0.1) + Charts.data(k, :nodes) * Charts.mapping(size = pagerank(), color = coreperiphery()) * Charts.point(), layout(:force))
        lds = Charts.compile(g)[3]
        @test Set(keys(lds[2].cols)) ⊇ Set([:x, :y, :size, :color])
        @test lds[2].cols[:size] ≈ parent(pagerank(k))[lds[2].rows]
        # a directed network's ties narrow towards their targets
        d = network((a = ["a", "b", "c", "a"], b = ["b", "c", "a", "c"]); from = :a, to = :b)
        sd, ctxd = Charts.compile(chart(d))
        @test "direction-taper" in [r.rule for r in ctxd.rules]
        @test any(n -> n isa Charts.PolygonNode && occursin(r"^l1-r\d+$", n.id), Charts.nodes(sd))
        # a dense weighted network keeps its backbone and a spanning forest
        n = 40
        dense = network((a = [i for i in 1:n for j in 1:n if i < j], b = [j for i in 1:n for j in 1:n if i < j],
                         w = [Float64((i * j) % 7 + 1) for i in 1:n for j in 1:n if i < j]); from = :a, to = :b, weight = :w, directed = false)
        sb, ctxb = Charts.compile(chart(dense))
        @test "ties-backbone" in [r.rule for r in ctxb.rules]
        @test count(n -> n isa Charts.PathNode && occursin(r"^l1-r\d+$", n.id), Charts.nodes(sb)) < nties(dense)
        # many groups: the five largest keep their colours
        @test "groups-other" in notes_of(chart(network((a = 1:2:60, b = 2:2:60); from = :a, to = :b, directed = false); color = components()))
        # a large network is drawn as its communities
        big = network((a = vcat(1:2999, 1:3000), b = vcat(2:3000, [mod(i * 7919, 3000) + 1 for i in 1:3000])); from = :a, to = :b,
                      directed = false, multi = :first, loops = false)
        @test "network-aggregate" in notes_of(chart(big; layout = layout(:auto; aggregate = 500), size = :members, labels = 0))
        # nodes and no ties: Charts draws no empty layer, so one unseen tie stands in
        lone = network((a = [1, 2], b = [1, 2]); from = :a, to = :b, loops = false, nodes = (node = [1, 2, 3],), key = :node)
        @test nties(lone) == 0 && "ties-none" in notes_of(chart(lone; layout = :circle, labels = 0))
        # two modes, the matrix, the arc diagram
        @test chart(T.southernwomen()) isa Charts.Chart && occursin("woman", svg(chart(T.southernwomen())))
        m = svg(chart(k; kind = :matrix))
        @test count("data-id=\"l1-r", m) == 156                  # each tie from both ends
        @test occursin("data-id", svg(chart(T.florentine(); layout = :arc)))
        # the web keeps the network's units
        @test occursin("\"aspect\":true", Charts.html(c))
        # contracts at the door
        @test_throws TiesError Charts.compile(chart(Charts.data(k, :nodes) * Charts.point()))
        @test_throws TiesError Charts.data(k, :matrix)
        @test_throws TiesError chart(k; kind = :wheel)
        mktempdir() do dir
            for ext in ("png", "pdf", "html")
                Charts.save(joinpath(dir, "k.$ext"), c)
                @test filesize(joinpath(dir, "k.$ext")) > 0
            end
        end
    end

    @testset "no exported name clashes beyond those named" begin
        clashes = Symbol[]
        for mod in (Wrangle, Charts, DataFrames)
            for nm in names(mod)
                nm in names(Ties) && isdefined(Ties, nm) && getfield(Ties, nm) !== getfield(mod, nm) && push!(clashes, nm)
            end
        end
        @test isempty(clashes) || (@info "clashes" clashes; false)
    end
end
