# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

Ties.jl (module `Ties`, in the folder `Network/`): network analysis for the social sciences, with its own engine. An edge table goes in through Tables.jl, a network is built once in compressed sparse rows, and measures come back as tables in the source's own type. `PLAN.md` is the plan: the design, the functions, the chart layer and nine milestones. Milestones 0 to 4 were built on 1 December 2026; `PLAN.md` ticks what is done and lists what was left and why. Unfinished in them: threads for strong components, cut points and the mixing measures (2.1), the build's peak memory (2.5), Wrangle's `Lazy` as a DuckDB source (2.6), the benchmark, stopped part-way at the user's request and to be rerun in full later (2.8), a check of the complexity index against published values (3.5), and the parts of the chart layer that wait for Charts items 4, 5 and hooks for descriptions and lint (4.6 to 4.8). The name Ties is the plan's recommendation; the user said on 1 December 2026 that it can be decided later.

## Decisions

Settled by the user on 1 December 2026, by taking the plan's recommendation on every decision but the ninth:
- The name is Ties.jl. `Networks` is taken in the General registry.
- The package has its own engine. Graphs.jl is a package extension: `Ties.asgraph(g)` is a view that is an `AbstractGraph`, sharing the network's arrays. (A `Network` cannot subtype `AbstractGraph` without Graphs.jl as a dependency, which the plan's wording assumed.)
- A weight is a tie's strength everywhere. A measure that needs a length takes `cost =`, a tie column's name or a function of the weight such as `inv`; without it, it counts steps. igraph reads weights as lengths in betweenness, closeness, distances and eccentricity, silently: the fixture script passes `weights = NA` for steps and `1 / w` for `cost = inv`.
- igraph (through R) decides the numbers where it gives an answer; sna for brokerage and, later, QAP; the original paper for the economics measures. Where neither igraph nor sna has a measure, NetworkX's answer is used (effective size, Onnela's clustering, the rich club): Claude's choice, not the user's.
- One package. The chart layer is `ext/TiesChartsExt.jl`; layouts are in the core.
- Charts.jl: on 1 December 2026 the user approved Charts items 1 to 3 of `PLAN.md` (`lower` by dispatch, the `link` mark, `coord(aspect = …)`), which are made in `../Charts`, uncommitted, with its tests passing. Items 4 to 8 (keyed data and neighbour hover, segment batches and schema 1.2, theme elements from other packages, notes in `explain`, arcs) wait for the user: change nothing else in Charts without asking.
- Contracts at the door: a pair listed twice is an error unless `multi` says how to combine it (`:sum`, `:count`, `:first`, `:last`); self-ties are kept and counted; rows with a missing endpoint or weight are dropped and counted; `strict = true` stops instead.
- Null models, QAP and peer-effect regressors in M7; ERGMs decided after.
- Code first: the user chose to start from the plan without research notes or a design outline.

Choices Claude made while building, which the user has not reviewed, are listed in `PLAN.md` under "Left open by M0–M2", "Left open by M3" and "Left open by M4". Do not change them without asking.

## Commands

```sh
julia --project=. -e 'import Pkg; Pkg.test(julia_args = `-t 4`)'                 # whole suite
julia --project=test/env -t 4 test/runtests.jl igraph measures                     # testsets whose names contain these words, faster
TIES_QUIET=1 julia --project=test/env -t 4 test/runtests.jl                        # without the per-node "differs" lines
julia --project=test/neighbours -t 4 test/neighbours/runtests.jl                   # Wrangle, DuckDB, Graphs.jl, Charts
julia --project=test/neighbours -t 4 examples/gallery.jl [folder]                  # the chart layer's gallery, 13 charts as PNG, PDF and HTML; look at every one
julia +1.10 --project=. -e 'import Pkg; Pkg.test()'                                # the oldest supported Julia
```

The suite holds 608 tests and passed on 1 December 2026 on Julia 1.12 (one thread and four) and 1.10 (four), with the neighbours' 35. `test/env` and `test/neighbours` are environments with Ties developed from this folder; `test/neighbours` also develops Wrangle (`../Data`) and Charts (`../Charts`). Instantiate each once. Run the suite with threads, on one thread too (`-t 1`), and on Julia 1.10 before calling a change done.

The reference numbers:

```sh
R_MAKEVARS_USER=$PWD/.rlib/Makevars Rscript test/R/fixtures.R      # igraph's and sna's answers → test/data/expected.csv
R_MAKEVARS_USER=$PWD/.rlib/Makevars Rscript test/R/groups.R        # M3's (igraph, sna, concorR, blockmodeling, backbone, vegan, economiccomplexity) → expected_groups.csv
bench/.venv/bin/python test/python/fixtures.py                      # NetworkX's → test/data/expected_nx.csv
bench/.venv/bin/python test/python/groups.py                        # M3's (NetworkX bipartite, cpnet, ecomplexity) → expected_groups_nx.csv
julia test/data/make_networks.jl                                    # the two random test networks (committed; rerun only to change them)
julia test/data/make_trade.jl                                       # the synthetic trade table for complexity (committed)
```

igraph 2.3.4, sna 2.8, concorR 0.2.1, blockmodeling 1.1.9, backbone 3.0.4, vegan 2.7.8 and economiccomplexity 2.1.0 are installed in `.rlib` (gitignored). Homebrew's R points its Fortran link flags at a GCC version that has since been upgraded, so a source install needs `R_MAKEVARS_USER=$PWD/.rlib/Makevars`, whose `FLIBS` names the current GCC (16). The Python environment `bench/.venv` (Python 3.12, made with `uv`) holds igraph, NetworKit, NetworkX, SciPy, cpnet and ecomplexity (and netbone, installed without its dependencies and unused: its old matplotlib pin does not build).

The benchmark: `julia bench/prepare.jl` once (writes the inputs as raw arrays in `bench/data`, gitignored), then `bench/run.sh`, which appends to `bench/results/results.csv`. Each run is a fresh process under `/usr/bin/time -l`, for peak memory, capped at 30 minutes on the measured process itself. A full run takes two to three hours and owns the machine: do not run tests at the same time. The user stopped the first run part-way on 1 December 2026 and asked for the benchmark to be done later; do not start it without being asked. `bench/README.md` gives the first run's figures and their cautions.

## Architecture

- `src/codes.jl`: endpoints to node ids in order of first appearance (rows in order, `from` before `to`; a node table first). Three strategies: integers in a small range index an array (`DirectLevels`); pooled columns go through their pools (`PoolLevels`, via `DataAPI.refpool`); anything else hashes. Large inputs run in parallel: an atomic minimum of each level's first position (`parallel_first!`), and for hashing one part per thread that scans every endpoint (`parallel_hash_ids`). Both give the ids one thread gives.
- `src/network.jl`: `Network{W}`, parametric on the weight vector's type only (`Nothing` when unweighted). Ties out in CSR (`outptr`, `outnbr`, `outw`), neighbours sorted; a directed network holds the ties in (`inptr`, `innbr`) and, when weighted, `inpos` (each tie in's place among the ties out). An undirected network stores each tie twice (a self-tie once) and its in arrays are its out arrays. `BuildReport` and the display. `findtie` is a binary search.
- `src/build.jl`: `network(table; …)`. `count_dropped` counts what is dropped; `assemble` does the rest and is shared with derived networks and the DuckDB extension: `place_ties` (a stable counting sort by source; each thread takes a range of sources and scans every row, so the order never depends on threads), `combine_repeats` (sort each node's row stably, then apply `multi`), `transpose_ties`. `network(A::AbstractMatrix)` and `from_matrix`.
- `src/measures.jl`: `Measure{K}` (a kind and its options), the `@measure` macro (defines `name(g; …)`, which computes, and `name(; …)`, which describes), `defaultname`, `level` (`:node` or `:tie`), `sweepkey`, plans (`Pass`, `Plan`, `Ties.plan`) and `run_measures`.
- `src/results.jl`: `Scores` (values, name, notes, labels; an `AbstractVector`), `Partition`, `materialise` (columns to the source's type through `Tables.materializer`), `nodes`, `ties`, `NodesStep`.
- `src/kernels.jl`: `Dir` (a direction's ties and where their weights are), `pull!`, `chunked_sum`, `rowsums`.
- `src/paths.jl`: costs (`tie_costs`, `path_direction`, `undirected_view`), the sweep (`brandes`: BFS or Dijkstra with a four-ary heap from every source, per-chunk partial sums for betweenness, workspaces from a pool via `with_workspace`), `msbfs` (64 searches in the bits of a word), the sweep measures, sampled betweenness (Riondato–Kornaropoulos, one random stream per chunk), `distance`, `path`, `distances` with `MEMORY_BUDGET`, `reach`, `diameter`, `meandistance`, `bfs_levels` (direction-optimising).
- `src/centrality.jl` (degree, strength, PageRank, whose step is two passes over the nodes), `src/spectral.jl` (eigenvector, hubs and authorities by power iteration within each weak component; Katz; Bonacich), `src/components.jl` (union–find with a lock-free parallel form, Tarjan's SCC, coreness by level-synchronous peeling on threads or Batagelj and Zaversnik's for small networks, cut points and bridges), `src/triangles.jl` (triangles found once from their lowest node, counted against marks in a pooled workspace), `src/holes.jl`, `src/mixing.jl`, `src/concentration.jl` (also `centralisation`, `diversity`), `src/describe.jl` (`density`, `reciprocity`, `profile`), `src/reshape.jl`, `src/layout.jl`, `src/datasets.jl`, `src/precompile.jl`.
- `src/communities.jl` (Leiden, Louvain, label propagation on `CGraph`, a graph that aggregates; `modularity`, `compare`), `src/infomap.jl` (Infomap on `FGraph`, flow by degree or by PageRank with recorded teleportation; Girvan–Newman), `src/groups.jl` (`cliques`, `coreperiphery`), `src/backbone.jl`, `src/twomode.jl` (`firstmode`, per-mode normalisation, `project`, `nestedness`), `src/complexity.jl` (`rca`, `complexity`, `proximity`, `relatedness`), `src/similarity.jl` (`similarity`, REGE, `equivalence` with R's `hclust` ported, `concor`, `blockimage`). A two-mode network is an undirected `Network` whose `modes` field names its two columns; its first mode's nodes come first, and the attribute `mode` names each node's.
- `src/layout.jl`: `layout(g; method)` and `layout_positions` (the positions and the notes of `:auto`), every method of 4.2, `pieces` (components side by side), the Barnes–Hut `QuadTree`, `seriate`.
- `ext/TiesChartsExt.jl`, the chart layer: `data(g, :nodes | :ties)` makes a layer whose data is a `NetworkData`; the chart part `layout(method; …)` (a `NetworkLayout`, which caches the network drawn and its positions for all of a chart's builds) tags those layers and adds `coord(aspect = 1)` and a theme without axes; Charts' `prepare_layer` hook turns each layer into a table at compile time (`node_layer`, `tie_layer`), computing the measures in its mapping and applying the rules, whose notes go to Charts' `note!` so `explain(c)` lists them. The quick form `chart(g; …)` and `chart(g; kind = :matrix)` are built on it.
- `ext/TiesDuckDBExt.jl`: `network(db, query; …)` stages the edge table in temporary tables, numbers the endpoints by first appearance (`row_number() OVER ()`), combines repeats in SQL and hands sorted integer pairs to `assemble`; `nodes(db, query, measures…)` computes degree, strength and concentration in SQL. `ext/TiesGraphsExt.jl`, `ext/TiesSparseArraysExt.jl`, `ext/TiesChartsExt.jl` (`chart(g)`), `ext/TiesDataFramesExt.jl` (a precompiled workload).

## Conventions and gotchas

- The answer does not depend on the number of threads. Work is split into chunks whose number depends only on the sizes (`nchunks`, `balanced`), a node's value is computed by one task, and partial sums are added in chunk order. Integer counts may use atomics (`atomic_add!`); floating-point sums never do. The tests compare one thread with four, with `PARALLEL_AT` lowered so that every threaded path runs on small inputs.
- Never let a closure capture a name that is assigned more than once, in the closure or in the enclosing function. Julia boxes it, every use becomes dynamic, and closures run on threads share it. This made threaded betweenness wrong once (`bet` assigned in the per-chunk closure and again after it), and the test caught the same mistake in the threaded triad census and reciprocity before they were run. The testset "no boxed variables" fails on any. Give per-chunk names their own spelling.
- A loop over rows inside a function whose arguments are `@nospecialize` runs on unknown types: put it in a function of its own. `count_dropped` cost 4.4 s of a 5 s build on LiveJournal before it was one.
- Workspaces shared by tasks come from a `Channel` pool and must go back even when the work throws: use `with_workspace`. A throw before the `try` once left the pool empty and every other task waiting.
- Nodes come out in order of first appearance; `neighbours` returns keys in node order, not sorted by key.
- Undefined values are NaN (closeness of an isolate, concentration of a node with no ties), counted in the notes. Missing values never appear in measure results.
- Exported names that clash: Graphs.jl exports `degree`, `pagerank`, `eccentricity`, `triangles`, `diameter`, `assortativity`, `modularity` and `density`; with both loaded, write `Ties.degree`. Charts exports `density` and `share`, so `Ties.density` is unexported and the top-k share is `topshare`; StatsBase exports `entropy`, so `Ties.entropy` is unexported. Wrangle exports `report` and `plan`, so `Ties.report` and `Ties.plan` are unexported.
- When a result hangs on exact ties (hierarchical clustering, a cut of a tree), the order of the nodes breaks them, as in R. Ties numbers nodes by first appearance, row by row; igraph numbers a data frame's `from` column before its `to` column, and the karate club 1 to 34. Tests of such results build the network in igraph's order (`in_r_order` in `test/groups.jl`).
- igraph 2.3's Infomap computes flow with teleportation even on undirected networks; `teleport = 0.15` reproduces it. `cluster_infomap` reads a `weight` attribute unless given `e.weights`. economiccomplexity's fitness `iterations = n` is n − 1 rounds. sna's `equiv.clust` finds `sedist` by name, so the fixture script passes `equiv.fun = sna::sedist` rather than attach sna.
- `balanced(ptr, C)` gives empty ranges for chunks past the last node: with a few nodes holding many rows (world trade), chunks outnumber nodes. Code that takes chunk ranges must accept an empty one.
- The neighbours' suite takes only `chart` and `svg` from Charts, to test for name clashes, so its chart tests write `Charts.data`, `Charts.link` and the like.
- Use no feature newer than Julia 1.10. Atomics on array elements go through `Core.Intrinsics.atomic_pointer*`, which 1.10 has. Julia 1.10 also refuses a top-level name that shadows one of Base's, such as `big` in the precompile workload; 1.12 allows it.
- Docs and comments use British spelling and plain sentences, like the neighbours.

## Neighbouring packages

- Wrangle.jl (`../Data`): a line of a pipeline that is a function runs as a step, so `nodes(measures…) ∘ network(from = …, to = …)` works there; `test/neighbours` pins it.
- Charts.jl (`../Charts`): `chart(g)` draws with Charts' existing marks. Charts 0.1 draws grid lines on both axes for `"grid.axis" => :none` (its `setting` turns `:none` into `nothing`, which `grid_axes` does not handle), so the extension sets `"grid.color" => :none`; reported to the user, not fixed.
- Omnibus.jl (`../Survey`) follows the same test layout: fixtures from reference software, a neighbours' suite, a boxed-variable test.

## Environment

- Julia 1.12 (default) and 1.10 through juliaup; R 4.5 from Homebrew; Python 3.12 in `bench/.venv`.
- Apple M5, 10 cores, 32 GB.
- The `code-review-graph` MCP server does not cover this folder; ignore `~/CLAUDE.md`'s instruction to use it.
