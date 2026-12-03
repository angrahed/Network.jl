# Benchmarks

Ties.jl against igraph (the C library through python-igraph 1.0.0), NetworKit 11.3, NetworkX 3.7 and Graphs.jl 1.13 on four networks:

| Network | Nodes | Ties | Kind | Source |
| --- | --- | --- | --- | --- |
| LiveJournal | 4,847,571 | 68,993,773 | directed | SNAP, `soc-LiveJournal1` |
| Orkut | 3,072,441 | 117,185,083 | undirected | SNAP, `com-orkut` |
| Enron | 36,692 | 183,831 | undirected, listed both ways | SNAP, `email-Enron` |
| BACI 2022 | 11,612,508 rows | | directed, weighted, summed by country pair | CEPII, BACI HS17 V202501 |

graph-tool is not included: it cannot be installed with pip, and Homebrew's build was not tried.

## Running

```sh
cd bench
julia prepare.jl          # once: the downloads in data/ written as raw arrays (about five minutes)
./run.sh                  # every tool, network and task, each in a fresh process (about two hours)
```

`data/` must hold `soc-LiveJournal1.txt.gz`, `com-orkut.ungraph.txt.gz` and `email-Enron.txt.gz` from snap.stanford.edu and `BACI_HS17_V202501.zip` from cepii.fr. The Python tools run from `.venv` (Python 3.12, made with `uv venv --python 3.12 .venv` and `uv pip install --python .venv/bin/python igraph networkit networkx scipy numpy`); the Julia ones from this folder's project, which develops Ties from `..`.

Each run is one process under `/usr/bin/time -l`: it loads the network's arrays, builds the network, then runs the task twice and reports both times. The first includes Julia's compilation where there is any; the second is the one compared. `peak_bytes` is the process's maximum resident memory, input arrays and runtime included; the `load` task gives that baseline, and `memory` the peak of one build alone. Runs longer than 30 minutes are stopped.

Settings that differ between libraries: PageRank stops at a total change below 1e-10 in Ties and NetworKit; igraph uses PRPACK's solver; Graphs.jl stops after at most 100 iterations. igraph is single-threaded; Graphs.jl's algorithms here are sequential; Ties and NetworKit run on 1 and 8 threads. Transitivity reads a directed network as undirected in igraph, Graphs.jl and Ties; NetworKit's figure for LiveJournal differs, because it counts a directed network differently.

## Results so far

The first run, on 1 December 2026, was stopped part of the way through Enron's tasks, to be rerun in full later. `results/results.csv` holds what it measured. Read it with five cautions:

- Ties' kernels changed during the run. LiveJournal's Ties rows used the first versions throughout. Orkut's used PageRank's step in two passes rather than five and transitivity counted without atomic additions, but still by merging lists rather than against marks, and coreness still on one thread. The rerun will measure the final kernels on both.
- Orkut's breadth-first searches are not comparable. Orkut has no node 0, so igraph, NetworKit and Graphs.jl searched from an empty node, while Ties searched from user 1 and reached all 3,072,441. The scripts now start every tool from the first endpoint in the file.
- A Julia process stopped by the 30-minute cap (Graphs.jl's transitivity on Orkut) kept running, because the cap killed `/usr/bin/time` and not the process beneath it. It overlapped Orkut's searches and Ties' betweenness on Enron. `run.sh` now puts the cap on the measured process itself.
- `peak_bytes` comes from a process that builds the network twice; the `memory` task, which builds once, was added for the rerun.
- Node counts differ on Orkut (3,072,441 in Ties, 3,072,627 elsewhere) because the other tools number nodes from 0 to the largest id and so add 186 ids with no ties; their component counts include those as isolates.

LiveJournal, the second of two calls in seconds (Ties and NetworKit on eight threads; peak memory of the build task):

| Task | Ties | NetworKit | igraph | Graphs.jl |
| --- | --- | --- | --- | --- |
| Build | 0.66 | 11.7 | 14.6 | 4.0 |
| Peak memory, build | 3.2 GB | 5.9 GB | 10.5 GB | 7.6 GB |
| PageRank | 2.41 | 8.72 | 8.08 | 5.54 |
| Components | 0.06 | 0.81 | 1.54 | 1.45 |
| Coreness | 1.77 | refuses self-loops | 2.34 | 2.32 |
| Transitivity | 2.16 | 3.27 | 5.97 | 150.7 |
| Breadth-first search | 0.03 | 1.65 | 0.65 | 0.34 |

Orkut, the same way:

| Task | Ties | NetworKit | igraph | Graphs.jl |
| --- | --- | --- | --- | --- |
| Build | 1.23 | 26.9 | 43.9 | 8.0 |
| Peak memory, build | 5.0 GB | 8.9 GB | 12.1 GB | 9.9 GB |
| PageRank | 4.82 | 15.8 | 31.3 | 15.1 |
| Components | 0.13 | 0.60 | 1.28 | 0.71 |
| Coreness | 2.53 | 0.80 | 3.13 | 2.03 |
| Transitivity | 6.62 | 19.2 | 24.9 | stopped at 30 min |

On one thread Ties took 1.39 s and 2.89 s to build the two networks, 9.2 s and 14.9 s for PageRank and 9.8 s and 39.1 s for transitivity: slower than igraph at transitivity on both and at PageRank on LiveJournal, before the kernels above were changed.

Enron, before the run was stopped: exact betweenness took 8.2 s in Ties on eight threads (45.6 s on one), 38.3 s in igraph, 56.8 s in NetworKit on eight threads and 214 s in Graphs.jl. In a smoke test before the run, all five tools gave Enron's transitivity as 0.0853107962707866.

The machine: an Apple M5 with 10 cores and 32 GB, Julia 1.12.5, Python 3.12, on 1 December 2026.
