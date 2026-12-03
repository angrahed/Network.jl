# Building Ties.jl

Ties.jl is a network-analysis package for social scientists, written in Julia from scratch. It builds a network once, in a compact form, from an edge table, and returns measures as tables that Wrangle.jl can join and Charts.jl can draw. This file was written as the plan on 1 December 2026, before any code. Milestones 0 to 4 were built the same day: their work packages below are ticked, with what was measured and what was left. No design note or research note exists; the user chose to start from this plan.

```julia
using Ties, Charts

g = network(trade; from = :exporter, to = :importer, weight = :value, multi = :sum)

nodes(g, pagerank(), strength(mode = :in), concentration(index = :hhi))   # one row per country
profile(g)                                                                 # one row for the network
chart(g; title = "Germany and China sit at the centre of world trade")
```

## Decisions for the user

Each of these changes what gets built. A recommendation follows each one. On 1 December 2026 the user took every recommendation but the ninth: they chose to start coding from this plan, without research notes or an outline. `CLAUDE.md` records the decisions as settled.

1. The name. `Networks` is already registered in General (the copy of the registry on this machine lists it). `Ties`, `Nexus`, `Links` and `Dyads` are free there. I recommend Ties: a tie is the sociologist's word for an edge, and the name is as short as Charts and Wrangle.
2. An engine of its own, or Graphs.jl underneath. Graphs.jl 1.13 stores a directed graph as two lists of `Int64` vectors, which costs 16 bytes a tie before the per-node vectors. I recommend an engine of our own, as Wrangle has, with Graphs.jl as a package extension: a `Network` implements `AbstractGraph`, so every Graphs.jl algorithm still runs on one. The cost is that `degree`, `pagerank` and a dozen other names clash when both packages are loaded, as `hexbin` does between Charts and Makie.
3. What a weight means on a path. In igraph a weight is a tie's strength in `strength` and its length in `betweenness`, and nothing warns the user. I recommend one meaning, strength, everywhere. A measure that needs a length takes `cost =` (a column, or a function of the weight such as `inv`); without one it counts steps and says so in its notes.
4. Whose numbers are right. Omnibus lets Stata decide. I recommend igraph (through R) where it gives an answer, `sna` for the two sociometric methods igraph lacks (brokerage and QAP), and the original paper for the economics measures. Where igraph's answer follows from its rule on weights, our rule stands and the test says why.
5. One package or two. I recommend one, with the chart layer as `ext/TiesChartsExt.jl`, as Omnibus does. Layouts stay in the core, because coordinates are useful without Charts.
6. Changes to Charts.jl itself. The full chart layer needs eight additions to Charts (listed under "Work in Charts' own repository"). The first milestone's chart needs none.
7. Contracts at the door. I recommend that `network` stops on a pair of nodes listed twice unless `multi =` says what to do (`:sum`, `:count`, `:first`, `:last`), as a Wrangle join stops without `expect`. Self-ties are kept and counted. Rows with a missing endpoint are dropped and counted, and a strict form stops instead.
8. How far inference goes. Null models, QAP and peer-effect regressors are a few hundred lines each. ERGMs and stochastic actor models are a package's worth of work. I recommend the first group in milestone 7 and a separate decision on ERGMs once it is done.
9. Research first or code first. Charts and Wrangle each began with research notes and a typeset design; Omnibus began with an outline and seven notes. I recommend the Omnibus route: four notes (the other libraries' data structures and speed; the algorithms; the social-science measures and their rival definitions; network visualisation) and `design/outline.md`, then milestone 0.

## Design

### A network is a value

A `Network` is built once and never changed. A function that alters one (`subnetwork`, `symmetrise`, `backbone`, `project`) returns a new one. Social-science work reads a network thousands of times and edits it rarely, so the layout in memory is chosen for reading.

Ties are held in compressed sparse rows: one array of offsets per node and one array of neighbours, sorted within each node. A directed network holds the same for incoming ties. Node ids are `UInt32`. That gives 8 bytes a tie and 16 bytes a node for a directed network without weights; `Float64` weights add 12 bytes a tie (the weight once, and an index from the incoming side). A network of 100m ties among 10m nodes takes 0.96 GB unweighted and 2.16 GB weighted. Graphs.jl's `SimpleDiGraph{Int64}` spends 1.6 GB on the ids alone.

Sorted neighbours make `hastie` a binary search and make triangle counting a merge of two sorted lists. The weight type is a parameter, and an unweighted network's weight array is `nothing`, so unweighted code paths compile without the multiplication.

Nodes keep their identity. The key column of the edge table (ISO codes, firm ids) is coded into dense ids in order of first appearance, as Wrangle orders groups. A node table, when given, sets the order and supplies attributes and isolates; an endpoint absent from it is an error unless `unmatched = :add` or `:drop`. Other columns of the edge table stay available to `ties(g)` through one index per tie, and are copied only when asked for.

Four kinds of network share the structure:

- directed or undirected, weighted or not;
- two-mode (`modes = (:country, :product)`), with the two node sets kept apart;
- signed, where the weight's sign is the tie's sign;
- a stack, `networks(table; by = :year)`: one network per period or per layer over a shared node registry, so that a node keeps its id and a measure comes back as a panel.

### Tables in, tables out

`network` accepts any Tables.jl source and reads columns, never rows. A column that exposes `DataAPI.refarray` (PooledArrays, CategoricalArrays, Arrow's dictionary-encoded strings) is coded from its pool without hashing a string. `nodes(g, ...)` and `ties(g, ...)` hand their result to the source's `Tables.materializer`, so a DataFrame in gives a DataFrame out. The result shares no memory with the input, which is Wrangle's rule.

Every network carries a report of how it was built, shown when the network is printed:

```text
Network: 214 nodes, 24,310 directed ties, weighted
built from 1,204,113 rows
  1,179,790 rows summed into ties already seen (multi = :sum)
  9 rows dropped, exporter or importer missing
  4 self-ties kept
```

Wrangle exports `report` and Charts exports `explain`, so the accessor is `Ties.report(g)`, unexported.

### Measures are values

A measure called on a network computes at once: `pagerank(g)` is a `Vector{Float64}` in node order. Called without one it is a description, `pagerank(damping = 0.9)`, as `point()` is in Charts. `nodes(g, measures...)` takes descriptions, works out which passes over the network they need, and runs each pass once. Betweenness and closeness (with harmonic centrality and eccentricity) come from one sweep of shortest paths from every node; strength and every concentration index come from one pass over the ties. Asking for four path-based measures should cost little more than asking for one. Wrangle computes a step's streaming reducers in one pass for the same reason.

Each result carries notes on what the computation decided. PageRank's give its iterations and tolerance, and say how the mass of its dangling nodes was spread; closeness's say that it was computed within components. Charts calls this "defaults are rules", and the notes use its form (property, value, rule, reason).

### Rules the package keeps

- Nodes and groups come out in order of first appearance, whatever the method and the number of threads.
- The answer does not depend on the number of threads. Work is split by sizes alone, and sums are reduced in the order of the chunks.
- A weight is a tie's strength (decision 3).
- Direction is always `mode = :out`, `:in` or `:all`; scaling is always `normalise = true` or `false`.
- Nothing dense is built silently. A function whose result is n × n (`distances(g)`, a full similarity matrix) checks the size against a memory budget and stops with the figure and a suggestion.
- Randomised methods (community detection, sampled betweenness, null models, some layouts) take `seed` and default to a fixed one, so a script gives the same answer twice.
- Docs and comments use British spelling and plain sentences. Exported names with a British spelling keep an American alias (`centralisation`, `centralization`), as `summarise` does in Wrangle.

### Speed and memory

The engine is five kernels, and nearly every measure is one of them with a different accumulator.

| Kernel | Used by | Method |
| --- | --- | --- |
| Pull iteration | PageRank, eigenvector, Katz, Bonacich, hubs and authorities, Leontief solves, DebtRank, DeGroot | Each node sums over its incoming ties; threads take ranges of nodes balanced by tie count, since degrees are skewed |
| Breadth-first search | distances, closeness, components, ego networks, stress layouts | Direction-optimising search (Beamer et al. 2012); for many sources, 64 searches at once in the bits of a word (Then et al. 2014) |
| Shortest-path sweep | betweenness, closeness with costs, eccentricity | Brandes (2001) without stored predecessors; one workspace per thread, reused across sources; a sample of sources with an error bound for large networks (Riondato and Kornaropoulos 2016) |
| Sorted intersection | triangles, clustering, transitivity, triad census, embeddedness, similarity | Ties oriented from lower to higher degree, neighbour lists merged |
| Peeling and merging | coreness, components, Leiden's aggregation | Bucket peeling in O(m) (Batagelj and Zaversnik 2003); union–find; counting sorts |

Building is itself a parallel counting sort of coded pairs, and peak memory during a build should stay within 1.5 times the finished network. Per-row loops sit behind function barriers, closures capture no reassigned variable, and tasks are spawned through one chunk type so that precompilation covers them; these are Wrangle's rules and its tests for them (`no boxed variables`) can be copied.

The targets, to be measured in milestones 0 and 2 and reported in `bench/`: PageRank and components within a factor of two of NetworKit on the same threads; every measure faster than igraph on eight threads; peak memory below igraph's and Graphs.jl's on every task.

### Dependencies and latency

The core depends on Tables, DataAPI, PrecompileTools and Random. Extensions cover DuckDB, Charts, Graphs, SparseArrays (`sparse(g)`, `network(A)`) and DataFrames (a precompiled workload). The target is half a second from `using Ties` to a first PageRank on a small table; Omnibus manages 0.13 s to its first estimate. `Network` is parametric on the weight type only, never on the table's type, so a new table compiles nothing.

## What it computes

Names marked † clash with an export of Charts or Wrangle and are either renamed here or left unexported.

### Building, reading and reshaping

| Function | What it does |
| --- | --- |
| `network(table; from, to, weight, directed, nodes, key, multi, loops)` | A network from an edge table |
| `network(table; modes = (:a, :b), weight)` | A two-mode network |
| `networks(table; by, ...)` | A stack over periods or layers |
| `network(A; names)` | From a matrix (sparse through the extension) |
| `network(db, "table or SQL"; ...)` | From DuckDB, coded and summed in the database |
| `nodes(g, measures...)`, `ties(g, measures...)` | The node and tie tables, with measures as columns |
| `nnodes`, `nties`, `neighbours`, `hastie`, `weight` | Lookups |
| `subnetwork(g, keep)`, `giant(g)`, `ego(g, node; order)` | Parts of a network |
| `symmetrise(g; rule)`, `reverse(g)`, `reweight(g, f)`, `dichotomise(g; above)` | The same nodes with other ties |
| `contract(g, membership)` | One node per group, ties summed |
| `readnetwork(path)`, `writenetwork(path, g)` | GraphML, Pajek and GEXF files |
| `gnp`, `gnm`, `configuration`, `preferential`, `smallworld`, `blocks` | Random networks, for tests and null models |
| `Ties.karate()`, `Ties.florentine()`, `Ties.southernwomen()` | The textbook datasets |

### Describing a network

`profile(g)` returns one row: nodes, ties, density, reciprocity, transitivity, mean clustering, components, the giant component's share, mean distance, diameter, degree assortativity, degree centralisation and the Gini of degree. For a stack it returns one row per period. DataFrames exports `describe`, hence the name.

| Function | What it gives |
| --- | --- |
| `Ties.density(g)` † | Ties present over ties possible (Charts exports `density`) |
| `reciprocity(g)`, `dyads(g)` | The share of ties returned; the census of mutual, asymmetric and null pairs |
| `transitivity(g)`, `triads(g)` | Closed triples over all triples; the 16-type triad census (Batagelj and Mrvar 2001) |
| `assortativity(g, x)` | Newman's coefficient, by degree or by any node column |
| `homophily(g, :group; index)` | The E–I index (Krackhardt and Stern 1988), Coleman's index |
| `segregation(g, :group)` | Freeman's index; the spectral index of Echenique and Fryer (2007) |
| `centralisation(g, measure)` | Freeman's centralisation of any centrality |
| `degreedistribution(g)` | A table ready for a log-log chart |
| `richclub(g)`, `smallworldness(g)` | Against a degree-preserving null |

### Centrality and position

| Function | Notes |
| --- | --- |
| `degree`, `strength` | By `mode`; Opsahl's blend of the two with `alpha` |
| `closeness`, `harmonic` | Harmonic is the default advice for networks in pieces |
| `betweenness` | Exact, or `sample = n` with an error bound; `tiebetweenness` for ties |
| `eigenvector`, `katz`, `bonacich` | Bonacich's power with `beta`, which is Katz–Bonacich centrality in the economics of peer effects |
| `pagerank` | `damping`, `personal`, weighted, with a stated rule for dangling nodes |
| `hubs`, `authorities` | Kleinberg's HITS |
| `coreness`, `eccentricity` | |
| `clustering`, `triangles` | Local clustering; Barrat's and Onnela's weighted forms |
| `constraint`, `effectivesize`, `efficiency`, `hierarchy` | Burt's structural holes |
| `brokerage(g, :group)` | Gould and Fernandez's five roles |
| `participation(g, membership)`, `withinmodule(g, membership)` | Guimerà and Amaral's two coordinates |
| `embeddedness`, `overlap` | For ties: shared partners, and their share of all partners |

### Concentration and inequality

The same indices answer two questions. One is how concentrated a single node's ties are: whether a country sells to few partners. The other is how concentrated a measure is across the network: whether a few banks hold most of the centrality.

| Function | What it gives |
| --- | --- |
| `concentration(g; index, mode)` | Per node, over its ties' weights: `:hhi`, `:effective` (its inverse, the count of equal-sized partners that would give the same index), `:entropy`, `:theil`, `:gini`, `:top` with `k` |
| `diversity(g, :group; index)` | Per node, over its partners' categories: Blau's index, entropy |
| `gini(x)`, `hhi(x)`, `theil(x)`, `entropy(x)`, `topshare(x, k)` | Over any vector, with optional weights |
| `lorenz(x)` | The curve as a table |
| `centralisation(g, measure)` | As above |

Charts exports `share`, so the top-k measure is `topshare`.

### Paths and reach

`distance(g, a, b)`, `path(g, a, b)`, `distances(g, sources)` (guarded by the memory budget), `reach(g, node; steps)`, `diameter`, `meandistance`, `components(g; mode = :weak or :strong)`, `cutpoints`, `bridges`, `spanningtree`, `maxflow` and `mincut`. Weighted paths use Dijkstra with a four-ary heap, and bucketed queues when costs are small integers.

### Groups

| Function | Notes |
| --- | --- |
| `communities(g; method, resolution, seed)` | `:leiden` by default (Traag et al. 2019), with modularity or the constant Potts model; `:louvain`, `:labels` (label propagation), `:infomap`, `:girvannewman` for small networks |
| `modularity(g, p)`, `compare(p, q; index)` | Normalised mutual information, the adjusted Rand index, variation of information |
| `coreness`, `cliques(g; min)` | |
| `coreperiphery(g; model)` | Borgatti and Everett's discrete and continuous models |
| `equivalence(g; kind)`, `concor(g)`, `blockimage(g, p)` | Structural and regular equivalence; the density of ties between blocks |

A partition is a vector of group ids in node order plus its notes, and is itself a table.

### Two-mode networks

`project(g, mode; weight)` gives the one-mode network of shared partners, weighted by count, Newman's collaboration weight, Jaccard, cosine or (for the product space) the minimum conditional probability. `nestedness(g)` is NODF. For trade and regional data: `rca(g)` (Balassa's index), `complexity(g)` (the economic complexity index and its product twin, Hidalgo and Hausmann 2009), `fitness(g)` (Tacchella et al. 2012), `proximity(g)` and `relatedness(g)`. Degree, closeness and betweenness are normalised per mode, after Borgatti and Everett (1997).

### Backbones and similarity

`backbone(g; method, level)` keeps the ties that carry the structure: `:disparity` (Serrano et al. 2009), `:noisecorrected` (Coscia and Neffke 2017), `:threshold`, `:spanningtree` and `:topk`. A dense weighted network such as world trade is unreadable without one, and the chart layer uses it by rule. `similarity(g; index, above)` returns a tie table of pairs (Jaccard, cosine, Adamic–Adar, profile correlation), never a dense matrix.

### Time and layers

Every measure maps over a stack and returns a long table (node, period, value) that `panel(:iso3, :year)` in Wrangle accepts as it is. `persistence(gs)` gives the share of ties that survive from one period to the next, `turnover(gs)` the entries and exits, and `pool(gs)` one network from all layers.

### Economics

| Function | Source |
| --- | --- |
| `coefficients(g; output)` | Flows to input shares |
| `leontief(g, demand)`, `multipliers(g)`, `linkages(g)` | Solved by iteration; the inverse is never formed |
| `upstreamness(g)`, `downstreamness(g)` | Antràs et al. (2012) |
| `influence(g)`, `domar(g; sales)` | Acemoglu et al. (2012) |
| `keyplayer(g; decay)` | Ballester et al. (2006) |
| `debtrank(g, shock; equity)` | Battiston et al. (2012) |
| `clearing(g; assets)` | Eisenberg and Noe (2001) |
| `cascade(g, shock; rule)` | Default cascades with a threshold rule |

### Inference and simulation

`rewire(g; swaps)` and `nullmodel(g; keep)` draw networks with the same degrees; `permutationtest(g, statistic; draws)` compares a statistic with them. `qap(g, h)` and `mrqap(y, xs...; method = :dsp)` are Krackhardt's permutation tests, with the double semi-partialling of Dekker et al. (2007). `exposure(g, x; order)` gives the mean of a column over each node's neighbours, and over neighbours of neighbours: the regressor and the instruments of Bramoullé et al. (2009). `dyadtable(g; covariates)` gives one row per pair for a gravity or dyadic regression. `diffuse(g, seeds; model)` simulates threshold, cascade, SIR and DeGroot processes.

### Layouts

`layout(g; method, seed)` returns a table of node, x and y. With `method = :auto` the choice is a rule, and the notes name it.

| Method | For |
| --- | --- |
| `:stress` | Up to about 2,000 nodes: stress majorisation (Gansner et al. 2004), started from PivotMDS so that no random numbers are needed |
| `:sparsestress` | Up to about 100,000: stress on pivots (Ortmann et al. 2017) |
| `:force` | Fruchterman–Reingold with a Barnes–Hut tree |
| `:backbone` | Small-world hairballs (Nocaj et al. 2015) |
| `:groups` | Communities packed side by side, each laid out inside its own area |
| `:circle`, `:arc` | Nodes on a circle or a line, ordered to shorten ties |
| `:layered`, `:tree`, `:radial` | Hierarchies and trees (Sugiyama et al. 1981) |
| `:concentric` | Rings by distance from one node, or by a measure |
| `:twomode` | Two columns, ordered by barycentre to cut crossings |
| `:given` | Coordinates from the node table, such as capitals' longitude and latitude |

`seriate(g; by)` orders nodes for an adjacency matrix. For a stack, `layout(gs; anchor)` gives one layout for every period, or one per period that moves each node as little as the data allow.

## The neighbours

### DuckDB

`ext/TiesDuckDBExt.jl` adds `network(db, "trade"; from, to, weight)`, to match `data(db, query)` in Charts and `table(db, name)` in Wrangle. The extension writes one statement that numbers the distinct endpoints, joins the numbers back, sums duplicate pairs and sorts by source. Julia then reads integer chunks straight into the finished arrays, and no string enters Julia except the node names, once each. An edge table larger than memory is fine as long as the network fits. Strength and the concentration indices are `GROUP BY`s, so a later work package answers them in SQL without building a network at all.

### Wrangle

Results are plain tables, so a measure joins back to a panel with `join(central, on = :iso3, expect = :many_to_one)`. And `network(...)` without a table and `nodes(...)` without a network are functions, so a network step is one line of a pipeline:

```julia
central = @pipeline begin
    where(:year == 2022)
    nodes(pagerank(), strength(mode = :in)) ∘ network(from = :exporter, to = :importer, weight = :value, multi = :sum)
    sort(-:pagerank)
    take(10)
end
```

Wrangle runs a line that is a `Function` as a step, and a composed function is one; I have not run this, and the neighbours' suite will pin it. A Wrangle `Lazy` source (a file or a database table with steps) is accepted directly: the extension adds a `keep` of the three columns, so DuckDB reads nothing else.

### Graphs.jl and Omnibus

`ext/TiesGraphsExt.jl` makes a `Network` an `AbstractGraph` and converts in both directions. Omnibus has no part in the nine milestones below. Ego networks from survey data (each respondent names their contacts) need survey weights, and belong to a later plan.

## The chart layer

### What Charts.jl has and lacks

Charts' design already specifies networks. Part II ("Data: tables, keys and many datasets") says that a grammar built on one table cannot draw a node-link diagram faithfully, and gives the syntax: `data(people; key = :id)`, `data(links; from = :source => nodes, to = :target => nodes)`, `mark(:link)` and `position = force()`. None of it is built. I checked the source for what a network chart needs:

- Marks are types and drawing is a method (`draw(ctx, ld, ::PointMark, ...)`), so a package can add a mark. Chart-level parts are folded with `apply`, so a package can add a part such as `layout(...)`. Omnibus's extension shows the quick form: a method on `Charts.chart` that builds layers and passes the user's parts through.
- `lower`, which turns a composite mark into primitives, is an `if` chain (`src/marks.jl:233`), closed to other packages.
- The aesthetics are a closed tuple (`src/compile.jl:65`), with no `xend` or `yend`; an unknown one is an error.
- The theme can hide ticks, titles and grid lines. I found no setting that drops an axis's labels and none that fixes a panel's aspect ratio.
- A batch of many marks is points, rectangles or hexagons (`BatchNode.kind`). There is no batch of segments.
- A theme element must be listed in `ELEMENTS`, or `theme()` rejects it.

### The grammar

The quick form is `chart(g, parts...; title, ...)`. The full form keeps Charts' algebra, with positions supplied by the layout:

```julia
chart(data(g, :ties)  * mapping(size = :value, color = :kind) * link(curve = 0.2) +
      data(g, :nodes) * mapping(size = pagerank(), color = :region, label = :iso3) * (point() + text()),
      layout(:stress);
      title = "Germany and China sit at the centre of world trade")
```

A measure can be mapped directly (`size = pagerank()`); the layer computes it with the others in one plan. `layout(...)` is a chart part like `facet(...)`. Scales, themes, `style` rules, annotations, `highlight`, selections, facets, `|` and `/`, `save`, `explain` and `lint` work as on any chart, because the result is a `Chart` and the output is a scene.

### Chart types

| Chart | How |
| --- | --- |
| Node-link diagram | `link()` and `point()` over a layout |
| Adjacency matrix | `adjacency()`, which lowers to `tile` with `seriate`'s order; reads better than a node-link diagram on dense networks (Ghoniem et al. 2005) |
| Arc diagram | `layout(:arc)` with curved links |
| Ego chart | `layout(:concentric)` around one node |
| Two-mode chart | `layout(:twomode)` |
| Small multiples over time | `facet(:year)` on a stack, with one shared layout |
| A network through time | `mapping(time = :year, id = :iso3)`, using Charts' time aesthetic and its transitions |
| Chord diagram, Sankey and alluvial charts | `chord()`, `sankey()`: milestone 8, since they need arcs and ribbons |
| Degree distribution, Lorenz curve, block image | Plain Charts on the tables that `degreedistribution`, `lorenz` and `blockimage` return |

### Charts' principles, applied

Defaults are rules, and `explain(c)` prints the note each one leaves:

- `layout-auto`: a tree gets `:tree`, a two-mode network `:twomode`, up to 2,000 nodes `:stress`, beyond that `:sparsestress`.
- `network-aggregate`: beyond a threshold of nodes (to be set by reading charts, as `WEB_CANVAS` was), the chart draws one node per community, sized by membership, and says so. This is M4 and `hexbin` carried over to networks: reduce to what a reader can see, and state it.
- `ties-backbone`: when ties per node pass a threshold, the chart draws the disparity backbone and reports how many ties it left out.
- `ties-opacity`: opacity falls with the number of ties, so that overlap reads as density.
- `direction-taper`: a directed tie narrows towards its target. Readers follow tapered ties more accurately than arrowheads (Holten and van Wijk 2009); `arrow = true` restores arrows.
- `labels-top`: the nodes with the largest mapped size are labelled, placed by Charts' collision-aware placer.

The same picture comes from the same data: layouts start from PivotMDS or a fixed seed, and shuffling the rows of the edge table changes nothing, which an invariance test checks as Charts' does for lines. On the web, Julia lays out and the runtime only transforms; no force simulation runs in the browser. Hovering a node highlights its ties and neighbours, a tooltip lists the node's mapped values, the legend toggles groups, and a selection on the node key links the network to any other chart of the same nodes. The level-one description reads as a sentence ("A network of 214 countries and 24,310 trade ties in five communities; Germany and China are the most central"), and the keyboard tree walks from a node to its neighbours. `lint` gains network checks: a hairball (crossings per tie above a threshold), overlapping nodes, more labels than fit, a layout whose stress is high enough that distances mislead.

### Work in Charts' own repository

These are independent of milestones 1 to 3 and can start after milestone 0.

1. `lower` by dispatch on the mark's type.
2. A `link` mark with `xend` and `yend`: straight or curved (curves flattened to paths in Julia, so the scene's schema stays at 1.1.0), tapered or with arrowheads, shortened to stop at the node's edge. Slope charts and dumbbell plots use it too.
3. A panel with no guides and one unit for x and y (`coord(aspect = 1)`), which the runtime stretches uniformly.
4. Keyed datasets, as the design specifies, with each node's neighbours in the interaction model and hover that follows them.
5. Segment batches on Canvas and WebGL and rasterised in print: a new `BatchNode` kind and schema 1.2.0.
6. Theme elements registered by other packages, or `node.*` and `link.*` in `ELEMENTS`.
7. A way for a package to add notes to `explain`.
8. Arcs and ribbons, for chord and Sankey charts.

The runtime weighs 27 KB compressed against a budget of 60 KB, so items 3 to 5 have room.

## Milestones

Each ends in something usable. Work packages are ticked when built and tested.

### M0: a thin slice

Every stage, end to end: a table in, a network, five measures, a table out, a chart. Built on 1 December 2026.

- [x] 0.1 Scaffold. `Project.toml`, the module, a test runner that runs the testsets named on the command line, the licence, CI on Julia 1.10 and 1, on one thread and on four.
- [x] 0.2 Codes. Endpoints to dense ids in order of first appearance: direct indexing for small ranges of integers, the pool of a pooled column, hashing otherwise. All three run on threads for large inputs and give the ids one thread gives (`parallel_first!`, `parallel_hash_ids`).
- [x] 0.3 The network. Compressed rows in both directions, sorted; `multi`, `loops` and missing endpoints by decision 7; the build report.
- [x] 0.4 Tables out. `nodes(g)` and `ties(g)` in the source's own type; a node table that sets the order and adds isolates.
- [x] 0.5 Three kernels. Pull iteration, breadth-first search, union–find, on one thread and on many.
- [x] 0.6 Five measures. `degree`, `strength`, `pagerank`, `concentration`, `components`; `profile` with nodes, ties, density and reciprocity (and, after M1, the rest of its row).
- [x] 0.7 Measures as values. Descriptions, `nodes(g, measures...)`, notes on each result (`Scores`, `Partition`).
- [x] 0.8 Against igraph. `test/R/fixtures.R` writes igraph's answers for the karate club, the Florentine marriages and two random networks (one directed and weighted with two weak components and nodes that send nothing; one undirected and weighted with three components and two isolates); the suite compares to a relative 1e-9. Southern Women waits for two-mode networks (M3). PageRank agrees with personal reset and dangling nodes: igraph sends a dangling node's walker to the reset distribution, which is the default here.
- [x] 0.9 Neighbours. `test/neighbours`: a Wrangle pipeline with the line `nodes(pagerank(), strength(mode = :in)) ∘ network(from = :exporter, to = :importer, …)`, whose result equals the direct call; a DuckDB table, a query and a Parquet file in; Graphs.jl; `chart(g)` on Charts as it is (lines grouped by tie, points sized by degree, repelled labels, a stress layout), with the axes blanked. 35 tests. Looked at as PNG: the Florentine and karate charts read well.
- [x] 0.10 Latency. A precompiled workload on a small table and on one of 40,000 rows (so the chunked paths compile). From a fresh process `using Ties` takes 0.05 s and a first network with its PageRank, printed, 0.08 s more (target 0.5 s).
- [x] 0.11 A first benchmark. LiveJournal and Orkut against igraph, NetworKit and Graphs.jl; see M2.8 and "Measured". BACI's build was not reached before the run was stopped.

### M1: the measures

Built on 1 December 2026. igraph 2.3.4 and sna 2.8 wrote 20,362 reference values; the suite checks 179 comparisons against them, all within a relative 1e-9.

- [x] 1.1 Centrality. Closeness, harmonic, betweenness (exact), eigenvector, Katz, Bonacich, hubs and authorities, coreness, eccentricity.
- [x] 1.2 Triangles. The intersection kernel; clustering in its weighted forms (Barrat's against igraph, Onnela's against NetworkX); transitivity; the triad and dyad censuses. Also `embeddedness` and `overlap` for ties.
- [x] 1.3 Structural holes. Constraint (against igraph), effective size and efficiency (against NetworkX), hierarchy (by hand), brokerage (against sna's five raw counts).
- [x] 1.4 Concentration. Every index, per node and over a vector; `lorenz`; `centralisation`; `diversity`. Checked by hand.
- [x] 1.5 Mixing. Assortativity by degree, by a number and by a category (against igraph), homophily (E–I and Coleman's), segregation (Freeman's and the spectral index), rich club (against NetworkX; normalised against rewired networks).
- [x] 1.6 Paths. Dijkstra with a four-ary heap, `distance`, `path`, `distances` with the budget, `reach`, `diameter`, `meandistance`, cut points and bridges. Bucketed queues for small integer costs were not built, nor `spanningtree`, `maxflow` and `mincut`, which the functions table lists under paths but this work package did not.
- [x] 1.7 Reshaping. `subnetwork`, `giant`, `ego`, `symmetrise`, `reverse`, `reweight`, `dichotomise`, `contract`.
- [x] 1.8 The rule on weights. `cost =` on every path measure: a tie column's name or a function of the weight. The fixtures hold igraph's betweenness with its weights read as lengths beside its answer in steps, and the tests state both. igraph's `eccentricity` reads the weight attribute as lengths without being asked, which the fixture script had to stop with `weights = NA`.
- [x] 1.9 Fixtures. igraph and `sna` for every measure above that they compute, on weighted directed networks, some of them in several pieces; NetworkX where neither does (`test/python/fixtures.py`).

### M2: the engine

Built on 1 December 2026.

- [ ] 2.1 Threads. Most kernels run in parallel, with the same bits on any number of threads; the suite compares one thread with four with every threaded path forced on, and runs a digest of networks and measures on 2, 3 and 7 threads. Coreness peels a level at a time on threads (Kabir and Madduri 2017), with Batagelj and Zaversnik's sequential peeling for small networks; the two agree on every test network and mode, and with igraph, but the parallel one's speed is not yet measured. Still on one thread: strong components (Tarjan), cut points and bridges (a depth-first search), assortativity, homophily, segregation, the rich club, the layout. Each is linear or nearly so.
- [x] 2.2 Fast search. Direction-optimising search (`bfs_levels`, threaded on both sides); 64 sources to a word (`msbfs`), which closeness, harmonic centrality, eccentricity, the mean distance and the diameter use when no betweenness shares the sweep.
- [x] 2.3 Sampled betweenness. Riondato and Kornaropoulos's pairs, one random stream per chunk, so the same seed gives the same estimate on any number of threads; the notes give the bound that holds for every node with probability 1 − δ. The bound on the vertex diameter is twice an eccentricity per component in an undirected network, and n in a directed one.
- [x] 2.4 Fused plans. One sweep for all path measures with the same direction and cost; `Ties.plan(g, measures...)` shows the passes. Measures over each node's ties (degree, strength, concentration) each read the ties once on their own; fusing them saves little next to a sweep.
- [ ] 2.5 The memory budget. `distances` checks its matrix against `Ties.MEMORY_BUDGET[]` (1 GiB) and stops with the figure. A build's peak is above this plan's target: building LiveJournal peaked at 3.2 GB for the whole process, of which 0.83 GB was the runtime and the input arrays, against 0.65 GB for the finished network, about 3.6 times. A build now drops its coded endpoints and collects garbage once the ties are placed; the effect is not yet measured.
- [ ] 2.6 DuckDB in full. Built: coding and summing in SQL, Parquet, CSV and JSON files, a query, `multi`'s four rules and the report's counts in SQL; degree, strength and four concentration indices answered in SQL (`nodes(db, query, …)`). Not built: Wrangle's `Lazy` as a source, and reading the integer pairs in chunks (they come as whole columns).
- [x] 2.7 Graphs.jl and SparseArrays. A `Network` cannot be an `AbstractGraph` unless Graphs.jl is a dependency, so `Ties.asgraph(g)` gives a view that is one, sharing the arrays; `SimpleGraph(g)`, `SimpleDiGraph(g)` and `network(h)` convert. `sparse(g)` and `network(A)`.
- [ ] 2.8 The benchmark. `bench/` runs igraph, NetworKit, NetworkX and Graphs.jl on LiveJournal, Orkut, Enron's email network and BACI; graph-tool is not in it, since it cannot be installed with pip. The first run finished LiveJournal and Orkut and was stopped during Enron, at the user's request, to be rerun later on the final kernels. See "Measured".

### Measured

The first benchmark, on 1 December 2026 (Apple M5, 10 cores, 32 GB), is in `bench/README.md` with its cautions: Ties' kernels changed during the run, Orkut's searches compared unlike things, and a capped process outlived its cap. The figures that the changes do not touch:

| | Ties, 8 threads | Ties, 1 thread | Best of the others |
| --- | --- | --- | --- |
| Build LiveJournal (69m ties) | 0.66 s | 1.39 s | Graphs.jl 4.0 s |
| Build Orkut (117m ties) | 1.23 s | 2.89 s | Graphs.jl 8.0 s |
| Peak memory, building Orkut | 5.0 GB | | NetworKit 8.9 GB |
| Components, LiveJournal | 0.06 s | 0.18 s | NetworKit 0.81 s |
| Breadth-first search, LiveJournal | 0.03 s | 0.32 s | Graphs.jl 0.34 s |
| Betweenness, Enron (exact), beside the orphaned process | 8.2 s | 45.6 s | igraph 38.3 s |

On one thread igraph was faster at transitivity on both large networks (6.0 s against 9.8 s on LiveJournal) and NetworKit's parallel coreness on Orkut took 0.80 s against 2.53 s for the sequential peeling Ties then had. Both kernels have been rewritten (triangles counted against marks; coreness on threads), and wait for the rerun.



### Left open by M0–M2

Claude chose these while building; the user has not seen them.

- Directions by default: `degree` and `strength` count ties both ways (`:all`), as igraph and sna do; `closeness`, `harmonic` and `eccentricity` follow ties out; `concentration` and `diversity` read ties out; `eigenvector` and `katz` gain from ties in, as igraph's do. A note says so whenever a directed network takes the default.
- A measure on a network returns a `Scores` (a vector in node order that carries its notes and labels), not a plain `Vector{Float64}` as the plan said; `parent(s)` is the plain vector. Undefined values are NaN, never `missing`.
- PageRank stops when the values change by less than 1e-12 in total, and a dangling node's walker goes to the reset distribution, as igraph's does; `dangling = :uniform` is the other rule.
- Closeness sums distances over the nodes reached, as igraph has since 0.10. Undirected betweenness counts each pair once. A pair tied both ways is never a bridge. Centralisation divides by a star whose ties run the way the measure reads them, and is NaN when any node's value is.
- Burt's measures count a contact in either direction, with a(i, j) the weights out plus in; NetworkX gives NaN for a node with no ties out, this package a value.
- The spectral segregation index scales each component's eigenvector so that its members' mean is the eigenvalue, which is a reading of Echenique and Fryer (2007) not checked against their code. Freeman's index keeps its sign below zero.
- Coleman's homophily index takes as the expected share of a group's ties within it the group's share of the other nodes, (n_g − 1)/(n − 1); Coleman (1958) used its share of all nodes, n_g/n, which counts a node's tie to itself as possible.
- The stress layout places a network's pieces side by side, largest first, with isolates in a row beneath.
- From DuckDB, nodes are numbered by `row_number() OVER ()`, which follows DuckDB's scan order: a file's or a table's order, and for a query whatever order DuckDB produces it in. The edge table's other columns are not kept.
- Names: `layout` and `centralization`, `symmetrize`, `dichotomize` (American aliases) are exported; `Ties.density`, `Ties.entropy`, `Ties.plan`, `Ties.report` and `Ties.asgraph` are not.

### Found in the neighbours

- Charts.jl 0.1: `theme("grid.axis" => :none)` draws grid lines on both axes instead of none, because `setting` turns `:none` into `nothing` and `grid_axes` (`src/layout.jl`) handles `:none` but not `nothing`. The extension sets `"grid.color" => :none` instead. Not fixed in Charts, which waits for the user.
- NetworkX 3.7: with SciPy installed, `effective_size(G, weight = …)` takes a sparse-matrix shortcut that divides each mutual weight by the wrong node's largest one (node 41 of the undirected test network: 1.4240 against 1.4146 by Burt's formula and by NetworkX's own loop). The fixtures call it with `nodes` given, which takes the loop.
- NetworKit 11.3's core decomposition refuses a graph with self-loops, and LiveJournal has some.

### M3: groups and two modes

Built on 1 December 2026. `test/R/groups.R` writes 20,064 reference values from igraph, sna, concorR, blockmodeling, backbone, vegan and economiccomplexity; `test/python/groups.py` 3,913 from NetworkX's bipartite module, cpnet and the Growth Lab's ecomplexity. The suite's 275 new tests check against them, and the whole suite of 608 passes.

- [x] 3.1 Communities. `communities(g; method)`: Leiden (the default), Louvain and label propagation, with modularity (directed modularity on a directed network) or the constant Potts model; `modularity(g, groups)`; `compare(p, q; index)` with normalised mutual information, variation of information, the Rand and adjusted Rand indices and the split-join distance. Leiden reaches the karate club's proven optimum (0.41979) and igraph's exact optimum (`cluster_optimal`) on the Florentine families from every seed tried, and on the undirected test network at least the best of 200 runs of igraph's Leiden and Louvain. Its groups are connected, and on the directed test network no single move improves them. The methods are sequential, so they give the same groups on any number of threads; none is parallel yet.
- [x] 3.2 Cores. `cliques(g; min, max)`: maximal cliques by Bron and Kerbosch with Tomita's pivot from a degeneracy order, on threads, the same sets as igraph's on all four networks. `coreperiphery(g; model)`: Borgatti and Everett's discrete model, the best core of high-degree nodes refined by single moves, which finds the optimum of all 65,534 divisions of the Florentine families and fits the karate club at least as well as the best of 200 runs of cpnet; their continuous model by MINRES (Boyd et al. 2010), solved by coordinate descent and checked against its least-squares condition at every node.
- [x] 3.3 Backbones. `backbone(g; method, level)`: the disparity filter (each tie's p-value and the ties kept agree with the R package backbone), the noise-corrected backbone (scores and deviations agree with Coscia and Neffke's formulas, transcribed in `test/python/groups.py`: a check of the arithmetic, not of the method, since their own code could not be found), a threshold, each node's k heaviest ties, and the maximum spanning forest (its weight equals igraph's `mst`).
- [x] 3.4 Two-mode networks. `network(table; modes = (:a, :b))`, a `modes` field and a `mode` attribute; `Ties.southernwomen()`; `project(g, mode; weight)` with six weights (counts, Newman's, Jaccard's against NetworkX; cosine and proximity by hand); degree, closeness and betweenness normalised per mode as Borgatti and Everett (1997), against NetworkX's bipartite module; `nestedness(g)`, NODF, against vegan. A node table for a two-mode network is not supported yet.
- [ ] 3.5 Complexity. Built: `rca` (a tie measure), `complexity(g; method = :eigenvector)` (ECI and PCI), `complexity(g; method = :fitness)`, `proximity` (the product space) and `relatedness` (the density of every place–product pair). All agree with the Growth Lab's ecomplexity, or with economiccomplexity for fitness, to 1e-8 on a synthetic table of 25 countries and 40 products (`test/data/trade.csv`). Not done: the check against published values of the economic complexity index, which needs the Atlas's own cleaned trade data.
- [x] 3.6 Similarity and equivalence. `similarity(g; index)` as a table of pairs: Jaccard, Dice, cosine and Adamic–Adar over shared neighbours (against igraph), profile correlation (against sna's `sedist`) and REGE (against blockmodeling, to the last bit); `equivalence(g; kind, groups)` by complete linkage as sna's `equiv.clust` and R's `hclust`; `concor(g; splits)` as concorR; `blockimage(g, groups)` as sna's `blockmodel`.
- [x] 3.7 Infomap and Girvan–Newman. Infomap with fine and coarse tuning; its codelengths equal igraph's on all four networks, the directed one included, with `teleport = 0.15`, and its search finds codelengths no longer than igraph's. Girvan and Newman's method gives igraph's groups and modularity on the three undirected networks.

### Left open by M3

Claude chose these while building M3; the user has not seen them.

- Infomap on an undirected network uses Rosvall and Bergstrom's flow, by degree and without teleportation, which gives the karate club the 4.311793 bits of their papers. igraph (2.3) computes PageRank flow with 15% teleportation on every network, and counts the jumps out of a module in its exit flow, which gives 4.606058 for the same groups. `teleport = 0.15` reproduces igraph's numbers; a directed network teleports at 0.15 by default.
- `communities` runs Leiden from seed 1 for two passes at least (igraph stops after two), and then until a pass moves no node or raises the objective by no more than `tol`, 0.001 of the network's total weight, with a cap of 100 passes; the note on the passes says how they ended, and `tol = 0` goes on until a pass moves no node. Changed on 2 December 2026, on the owner's instruction to make things correct and performant: the rule before (until a pass moves no node) ran to the cap on networks with weak groups, where every pass finds a gain in the fourth decimal. On a heavy-tailed network of 100,000 nodes and a million ties it took 100 passes and 36 CPU seconds for a modularity of 0.2322; the rule now takes 4 passes and 2.3 seconds for 0.2266, against 1.7 seconds and 0.2243 for two passes, and leaves a network with clear groups as it was. The constant Potts model needs an explicit `resolution`; igraph defaults to it with resolution 1, which leaves every node of an unweighted network alone.
- `compare` is exported, and clashes with nothing loaded alongside; `modularity` clashes with Graphs.jl's.
- Adamic–Adar with `mode = :all` on a directed network counts each neighbour once; igraph counts a pair tied both ways twice, as a shared neighbour and in its degree. The test compares with igraph on the collapsed undirected network.
- The discrete core–periphery model counts ties between core and periphery as ties the ideal has (Borgatti and Everett's first model, as cpnet does), and returns `true` for the core. A directed network is made symmetric for the continuous model, each pair weighing the mean of its two ties.
- Backbones leave out self-ties. The noise-corrected backbone works on the adjacency matrix, in which an undirected tie appears both ways, and keeps a tie whose score exceeds 1.64 standard deviations. `:topk` keeps a tie of a directed network if it is among its source's k heaviest out or its target's k heaviest in; `:threshold` keeps ties strictly above the level.
- Two-mode closeness is normalised as NetworkX does, times the share of other nodes reached. A key in both columns of a two-mode table names two nodes. A projection's weight column is named after its method, and it drops the `mode` attribute.
- Complexity reads the first mode as places and the second as products; a place has a product when its RCA is at least 1, or, unweighted, when they are tied. Fitness's `iterations` counts rounds from 1: economiccomplexity's `iterations = n` is n − 1 of them. `relatedness` counts the product itself, as ecomplexity does, and returns every place–product pair.
- `equivalence` clusters Hamming distances by default, as sna does. With equal distances the node order decides the tree, as in R; the tests compare in igraph's vertex order for that reason. `blockimage` returns a long table of `from`, `to`, `density` and `ties`; `nestedness` a named tuple.
- Girvan and Newman's method counts paths in steps, reads a directed network as undirected, and picks the cut by modularity with weights unless `weights = false`. It recomputes betweenness only in the component that lost a tie, but stays O(m²n): for small networks.

### M4: the chart layer

Built on 1 December 2026. The user approved Charts items 1 to 3 and asked that items 4 to 8 wait, so 4.6 to 4.8 are built only as far as Charts allows today.

- [x] 4.1 Charts items 1 to 3. In Charts: `lower` by dispatch (a package adds a composite mark with methods of `lower`, `markname` and `attributes_allowed`); the `link` mark (`x`, `y` to `xend`, `yend`; `curve`, `taper`, `arrow`, `shorten`; drawn as the scene's existing path and polygon nodes, so the schema stays at 1.1.0; emitted to Vega-Lite as rules and to ECharts as `lines`); `coord(aspect = 1)`, which widens the roomier domain so units are equal, and which the runtime keeps by moving the panel rather than stretching it. Two smaller changes went with the link mark: a curved link's bend is inside the axes' domain, and links leave room at the panel's edges as points do. Charts' suite, its runtime tests (29 in the browser, one new) and its emitter checks pass; nothing is committed there.
- [x] 4.2 Layouts. `layout(g; method)`: stress, sparse stress (pivots and pivot MDS), force (Fruchterman–Reingold with a Barnes–Hut tree), circle and arc (in `seriate`'s order), concentric (about a node, or in bands of a measure), two-mode (barycentre columns), tree and radial (from the tree's centre), layered (Sugiyama), given, groups (communities packed in rows) and backbone (after Nocaj et al. 2015); `:auto` by rule. `seriate(g; by)` orders nodes by communities, the Fiedler vector, reverse Cuthill–McKee or degree. `test/layouts.jl` checks what each promises: page distances that follow steps, leaves a step apart under their parents, rings at their distances, columns with fewer crossings, ties of an acyclic network pointing down.
- [x] 4.3 The grammar. `data(g, :nodes)` and `data(g, :ties)` hold the network until Charts compiles the chart, when Charts' `prepare_layer` hook turns each into a table: keys, attributes, positions and a column for each measure the mapping names (`mapping(size = pagerank())`). `layout(...)` is a chart part that places the nodes, gives equal units and hides the axes. The quick form, `chart(g; layout, size, color, labels)`, is built on them.
- [x] 4.4 Rules. The six, each noted for `explain` through `prepare_layer` and Charts' `note!`, so Charts item 7 was not needed: `layout-auto`, `network-aggregate` (over 1,000 nodes, one node per Leiden community), `ties-backbone` (over 12 ties per node, the disparity backbone with a maximum spanning forest, which the layout follows), `ties-opacity`, `direction-taper`, `labels-top`. Two more came from looking at the gallery: `groups-other` (beyond the palette's six colours, the five largest groups keep theirs) and `ties-none`.
- [x] 4.5 The matrix and the arc diagram. `chart(g; kind = :matrix)`: tiles in `seriate`'s order, the first node at the top left, cells about square, up to 300 nodes. `chart(g; layout = :arc)`: nodes on a line, ties as arcs above it.
- [ ] 4.6 The web. Waits for Charts item 4. Network charts are HTML already, with Charts' tooltips and hover on points, and keep their units at any width; there is no hover that follows neighbours and no selection on the node key.
- [ ] 4.7 Large networks. Built: the aggregate and backbone rules, the `:groups`, `:backbone` and `:sparsestress` layouts. Waits for Charts item 5: links are drawn one path each, so a chart of tens of thousands of ties is a large file.
- [ ] 4.8 Access and lint. Waits for Charts hooks: Charts describes a network chart as it would a scatter of x and y, and `lint` has no network checks.
- [x] 4.9 A gallery. `examples/gallery.jl` writes 13 charts on real data as PNG, PDF and HTML: the karate club, the Florentine families (by betweenness, as arcs, in rings about the Medici), Southern Women, the karate matrix, Coleman's high-school friendships (directed), Les Misérables (by Infomap's modules, by force, as a spanning tree about Valjean), world trade in 2022 and the product space of HS chapters from BACI, and Enron's email as its communities. Each was looked at; what looking found is fixed and listed under "Found in M4".

### Found in M4

- A bug from M2, found by building world trade on four threads: when a few nodes hold many rows (226 countries, 11.6 million rows), the chunks of work outnumber the nodes, and `balanced` gave the chunks past the last node a range beyond it, which threads read and wrote under `@inbounds`: a crash. The chunks past the last node are now empty, and a test builds a network of a few nodes and many rows on threads. LiveJournal's and Orkut's measurements are unaffected (millions of nodes, at most 256 chunks).
- Looking at the gallery found: nodes whose size measure is 0 vanish under Charts' honest area scaling (each node now has a dot beneath its sized point); white rings where a sized point was smaller than its dot; arcs that left the panel (fixed in Charts); nodes cut off at the panel's edge (fixed in Charts); repeated colours beyond six groups; a matrix running bottom to top; a ring layout whose rings all began at the same angle; a near-complete product space drawn as a ball with six ties (the backbone now keeps a spanning forest and the layout follows it); a tree layout rooted at a child of the root.

### Left open by M4

Claude chose these while building M4; the user has not seen them.

- The quick form draws ties in Charts' muted grey, a 2 pt dot for every node with the sized point over it, the largest point 8 pt across for a few dozen nodes and 3 pt for a thousand, and labels the ten largest nodes. A directed network's ties taper, 1.25 pt wide. Tie opacity is 25/√(ties), between 0.15 and 1.
- The thresholds: aggregation above 1,000 nodes, the backbone above 12 ties per node (disparity at 0.05), the stress layout up to 2,000 nodes, the matrix up to 300. The palette is taken to have six colours.
- A network layer without a `layout(...)` part is an error that names the fix; it could instead take `:auto` and leave the axes showing.
- The link mark: a tapered link starts twice as wide as the line, so its ink equals the line's; a curve bends to the left of its direction; an arrowhead is 2.5 widths plus 3 pt long.
- The tree layout's root is the middle of a longest shortest path; an undirected network is layered by steps from it.

### M5: time and layers

- [ ] 5.1 Stacks. `networks(...; by)`, a shared registry, measures as panels, `profile` by period.
- [ ] 5.2 Change. `persistence`, `turnover`, `pool`.
- [ ] 5.3 Layouts through time. Shared and anchored layouts; small multiples; the time aesthetic.

### M6: economics

- [ ] 6.1 Input–output. `coefficients`, `leontief`, `multipliers`, `linkages`, `upstreamness`, `downstreamness`, checked against the OECD's inter-country tables.
- [ ] 6.2 Production networks. `influence`, `domar`, `keyplayer`.
- [ ] 6.3 Contagion. `debtrank`, `clearing`, `cascade`.

### M7: inference

- [ ] 7.1 Null models. `rewire`, `nullmodel`, `permutationtest`, the random-network generators.
- [ ] 7.2 QAP. `qap` and `mrqap`, against `sna`.
- [ ] 7.3 Regressors. `exposure`, `dyadtable`.
- [ ] 7.4 Processes. `diffuse`.
- [ ] 7.5 Decide on ERGMs.

### M8: flows and files

- [ ] 8.1 Charts item 8. Arcs and ribbons.
- [ ] 8.2 Chord, Sankey and alluvial charts.
- [ ] 8.3 Edge bundling.
- [ ] 8.4 Files. GraphML, Pajek, GEXF.

## Tests and benchmarks

The suite follows the neighbours'. Fixtures from R decide the numbers (decision 4). Invariance tests shuffle rows and change the thread count. A testset named "the input is never changed" overwrites every result and compares the input with a copy. The Wrangle test for boxed variables is copied. A neighbours' suite loads Wrangle, Charts, DuckDB, DataFrames and Graphs together and checks that pipelines and charts work and which names need a prefix. Layout and chart bugs show only to the eye, so milestone 4 ends with a gallery that is looked at, as Charts' companion is.

`bench/` records three things for every task and every tool: time on one thread and on eight, peak resident memory, and time from a fresh process to the first result. The datasets are LiveJournal and Orkut from SNAP, for scale; BACI, CEPII's bilateral trade by product, as a two-mode stack over years; and the OECD's inter-country input–output tables, which are dense and small.
