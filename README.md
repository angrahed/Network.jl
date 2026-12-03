<p align="center">
  <img src="docs/src/assets/logo.svg" width="160" alt="Ties.jl logo: a network of three communities in Julia's colours, joined through a blue broker, with nodes sized by betweenness">
</p>

# Ties.jl

Network analysis in Julia, for the social sciences. An edge table goes in, a network is built once in a compact form, and measures come back as tables of the table's own type, ready to join to a panel or to chart.

The package has reached its fifth milestone of nine (see `PLAN.md`): the network and its builder, about seventy measures, communities and positions, two-mode networks and economic complexity, network charts in Charts.jl's grammar, and an engine that runs them on threads with the same answer on any number of threads. Every measure that igraph or sna computes is checked against them to nine significant digits, and most others against NetworkX, R's specialist packages or the Growth Lab's own code. It is not registered. With a clone of the repository:

```julia
pkg> dev path/to/Ties.jl
```

It needs Julia 1.10 or later.

## Quick start

Padgett's marriages among sixteen Florentine families of the fifteenth century come with the package:

```julia
using Ties, DataFrames

f = Ties.florentine()
nodes(f, degree(), betweenness(), constraint(), pagerank()) |> DataFrame
```

```text
 Row │ family    degree  betweenness  constraint  pagerank
─────┼──────────────────────────────────────────────────────
   1 │ Medici         6      47.5       0.209877  0.144373
   2 │ Guadagni       4      23.1667    0.25      0.0974236
   3 │ Albizzi        3      19.3333    0.333333  0.0783389
   4 │ Salviati       2      13.0       0.5       0.0606963
   5 │ Ridolfi        3      10.3333    0.459877  0.0688854
   6 │ Bischeri       3       9.5       0.482253  0.06818
```

(The first six rows, sorted by betweenness.) A result comes back in the type of the table the network was built from, so a `DataFrame` in gives a `DataFrame` out, ready for a Wrangle.jl pipeline or a chart.

From an edge table of your own, say trade flows with a row per product:

```julia
g = network(trade; from = :exporter, to = :importer, weight = :value, multi = :sum, key = :iso3)
nodes(g, strength(mode = :in), concentration(), pagerank())
profile(g)                       # one row: density, transitivity, distances, assortativity …
```

`multi = :sum` says what to do with a pair listed more than once. Without it a repeated pair is an error that names the first, as a Wrangle.jl join stops without `expect`:

```text
TiesError: 1 row repeats a pair already listed, such as "DEU" → "FRA"; pass `multi = :sum`,
`:count`, `:first` or `:last` to say how to combine them.
```

Rows with a missing endpoint or weight are dropped, and the network says how many:

```text
Network: 4 nodes, 4 directed ties, weighted (value)
built from 6 rows
  1 row combined into ties already seen (multi = :sum)
  1 row dropped, exporter or importer missing
```

## Measures are values

Called on a network, a measure computes at once; called without one, it describes what to compute, and `nodes` computes several together. Measures that need shortest paths from every node share one search from each:

```julia
betweenness(f)                                       # a vector in node order, with notes
nodes(f, betweenness(), closeness(), harmonic())     # one sweep for all three
Ties.plan(f, betweenness(), closeness(), harmonic(), pagerank())
```

```text
Plan for Network(16 nodes, 20 undirected ties): 2 passes
  1. shortest paths from every node (out, steps) → betweenness, closeness, harmonic
  2. pagerank → pagerank
```

Every result carries notes on what the computation decided: PageRank's iterations and its rule for nodes with no ties out, the nodes closeness could not reach, the bound on a sampled betweenness.

## Groups and two modes

Communities come from Leiden by default, with a fixed seed, so a script finds the same groups twice:

```julia
k = Ties.karate()
communities(k)                                  # four groups, modularity 0.41979, the proven optimum
communities(k; method = :infomap)               # three modules, 4.311793 bits
nodes(k, communities(), coreperiphery(), betweenness())
```

A two-mode network keeps its two kinds of node apart. Exports by country and product give revealed comparative advantage for each tie, and the complexity of each country and product:

```julia
g = network(trade; modes = (:country, :product), weight = :value, multi = :sum)
ties(g, rca())
nodes(g, complexity())                          # ECI for countries, PCI for products, as the Growth Lab computes them
proximity(g)                                    # the product space, a network of products
project(Ties.southernwomen(), :woman; weight = :newman)
```

## Drawing

With Charts.jl loaded, a network is a chart:

```julia
using Charts
chart(Ties.karate(); color = communities(), title = "Zachary's karate club falls into four groups")
chart(Ties.florentine(); size = betweenness(), layout = :arc)
chart(Ties.karate(); kind = :matrix)
```

The quick form is built on the grammar, which takes the network's nodes and ties as data and the layout as a chart part:

```julia
k = Ties.karate()
chart(data(k, :ties) * link(curve = 0.1) +
      data(k, :nodes) * mapping(size = pagerank(), color = coreperiphery()) * point() +
      data(k, :nodes) * text(),
      layout(:force); title = "…")
```

The defaults are rules, and `explain(c)` lists the ones a chart used: the layout chosen, the ten largest nodes labelled, ties tapered towards their targets in a directed network, a dense weighted network drawn by its backbone, a network of more than 1,000 nodes drawn as its communities. The chart keeps equal units on both axes, on the page and on the web.

## A weight is a strength

In igraph a weight is a tie's strength in `strength` and its length in `betweenness`, and nothing warns the user. Here a weight is a strength everywhere. A measure that needs a length takes `cost`, the name of a tie column or a function of the weight; without it, it counts steps:

```julia
betweenness(g)                    # shortest paths in steps
betweenness(g; cost = inv)        # a heavier tie is a shorter one
distance(g, "DEU", "KOR"; cost = :km)
```

## What it computes

| Family | Functions |
| --- | --- |
| Building and reading | `network` (from a table, a matrix, a DuckDB query or a Graphs.jl graph), `nodes`, `ties`, `nnodes`, `nties`, `neighbours`, `hastie`, `weight` |
| Reshaping | `subnetwork`, `giant`, `ego`, `symmetrise`, `reverse`, `reweight`, `dichotomise`, `contract` |
| The whole network | `profile`, `Ties.density`, `reciprocity`, `transitivity`, `triads`, `dyads`, `assortativity`, `homophily`, `segregation`, `richclub`, `centralisation` |
| Centrality | `degree`, `strength`, `pagerank`, `betweenness` (exact, or sampled with a bound), `closeness`, `harmonic`, `eccentricity`, `eigenvector`, `katz`, `bonacich`, `hubs`, `authorities`, `coreness` |
| Triangles | `triangles`, `clustering` (Watts–Strogatz, Barrat, Onnela), and for ties `embeddedness`, `overlap`, `tiebetweenness` |
| Structural holes | `constraint`, `effectivesize`, `efficiency`, `hierarchy`, `brokerage` (Gould and Fernandez's five roles) |
| Concentration | `concentration` (HHI, effective number, entropy, Theil, Gini, top-k share) for each node's ties; `hhi`, `gini`, `theil`, `topshare`, `lorenz` for any vector; `diversity` of partners' groups |
| Paths | `distance`, `path`, `distances`, `reach`, `diameter`, `meandistance`, `components`, `cutpoints`, `bridges` |
| Groups | `communities` (Leiden, Louvain, label propagation, Infomap, Girvan–Newman), `modularity`, `compare`, `cliques`, `coreperiphery` |
| Positions | `similarity` (Jaccard, Dice, cosine, Adamic–Adar, profile correlation, REGE), `equivalence` (structural and regular), `concor`, `blockimage` |
| Backbones | `backbone` (disparity filter, noise-corrected, threshold, top k, maximum spanning tree) |
| Two modes | `network(table; modes = (:a, :b))`, `project`, `nestedness`, per-mode normalisation of degree, closeness and betweenness, `Ties.southernwomen()` |
| Economic complexity | `rca`, `complexity` (ECI and PCI, or fitness), `proximity` (the product space), `relatedness` |
| Drawing | `layout` (stress, sparse stress, force, circle, arc, concentric, two-mode, tree, radial, layered, given, groups, backbone), `seriate`, and with Charts.jl `chart(g)`, `chart(g; kind = :matrix)`, `data(g, :nodes)`, `data(g, :ties)` and `layout(...)` as a chart part |

## With the neighbours

- Wrangle.jl: a network step is one line of a pipeline, `nodes(pagerank()) ∘ network(from = :exporter, to = :importer)`, and measures join back to a panel.
- DuckDB: `network(db, "trade"; …)` reads a table, a Parquet or CSV file, or a query. DuckDB numbers the endpoints and adds up repeated pairs, so only integers and the node names reach Julia. `nodes(db, "trade", degree(), concentration(); …)` computes the measures that are sums over a node's ties in SQL, without building a network.
- Graphs.jl: `Ties.asgraph(g)` is a view of the network that is an `AbstractGraph`, so every Graphs.jl algorithm runs on it without a copy.
- Charts.jl: `chart(g)` draws a node-link diagram, and the network's nodes and ties are data for Charts' grammar, with measures mapped directly. Each default is a rule that `explain(c)` lists. `examples/gallery.jl` draws thirteen charts on real data.
- SparseArrays: `sparse(g)` and `network(A)`.

## Speed and memory

A first benchmark on an Apple M5 (10 cores) compared Ties with igraph, NetworKit and Graphs.jl on LiveJournal (4.8 million nodes, 69 million ties) and Orkut (3.1 million nodes, 117 million ties). Ties built LiveJournal in 0.66 s on eight threads, against 4.0 s for Graphs.jl, 11.7 s for NetworKit and 14.6 s for igraph; its network took 649 MB. On eight threads, components and PageRank on both networks, and breadth-first search on LiveJournal, were faster in Ties than in any of the others. On one thread, igraph counted Orkut's triangles faster, and NetworKit's parallel coreness beat the sequential version Ties then had. Both kernels have been rewritten since, and the full benchmark, in `bench/`, will be rerun before any figure here is final.

## The rules it keeps

- A network never changes; functions that alter one return a new one.
- Nodes come out in order of first appearance, whatever the method and the number of threads.
- The answer does not depend on the number of threads: a sum adds its terms in the same order on one thread and on sixty-four.
- Nothing dense is built silently. `distances(g)` checks its n² matrix against a memory budget and stops with the figure.
- Randomised methods take a `seed` and default to a fixed one, so a script gives the same answer twice.
