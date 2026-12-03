"""igraph, NetworKit or NetworkX on one task:

    .venv/bin/python python/bench.py <tool> <threads> <dataset> <task>
"""
import os, sys, time
import numpy as np

tool, threads, ds, task = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
DATA = os.path.join(os.path.dirname(__file__), "..", "data")
DIRECTED = {"livejournal": True, "orkut": False, "enron": False}

def report(t1, t2, summary):
    print(f"RESULT,{tool},{threads},{ds},{task},{t1:.4f},{t2:.4f},{summary}", flush=True)

def timed(f):
    t = time.perf_counter(); r = f(); t1 = time.perf_counter() - t
    t = time.perf_counter(); r = f(); t2 = time.perf_counter() - t
    return t1, t2, r

if ds == "baci2022":
    i = np.fromfile(os.path.join(DATA, "baci2022.i.i32"), dtype=np.int32)
    j = np.fromfile(os.path.join(DATA, "baci2022.j.i32"), dtype=np.int32)
    v = np.fromfile(os.path.join(DATA, "baci2022.v.f64"), dtype=np.float64)
    if task == "load":
        report(0, 0, len(i)); sys.exit()
    if tool == "igraph":
        import igraph as ig
        def build():
            # node ids: the country codes, renumbered
            codes, inv = np.unique(np.concatenate([i, j]), return_inverse=True)
            g = ig.Graph(n=len(codes), edges=np.column_stack([inv[:len(i)], inv[len(i):]]), directed=True, edge_attrs={"weight": v})
            g.simplify(multiple=True, loops=False, combine_edges="sum")
            return g
        if task == "memory":
            t = time.perf_counter(); g = build(); report(time.perf_counter() - t, 0, ""); sys.exit()
        t1, t2, g = timed(build)
        report(t1, t2, f"{g.vcount()} nodes {g.ecount()} ties")
    elif tool == "networkx":
        import networkx as nx
        def build():
            g = nx.DiGraph()
            for a, b, w in zip(i.tolist(), j.tolist(), v.tolist()):
                if a == b:
                    continue
                if g.has_edge(a, b):
                    g[a][b]["weight"] += w
                else:
                    g.add_edge(a, b, weight=w)
            return g
        if task == "memory":
            t = time.perf_counter(); g = build(); report(time.perf_counter() - t, 0, ""); sys.exit()
        t1, t2, g = timed(build)
        report(t1, t2, f"{g.number_of_nodes()} nodes {g.number_of_edges()} ties")
    sys.exit()

s = np.fromfile(os.path.join(DATA, f"{ds}.src.i32"), dtype=np.int32)
d = np.fromfile(os.path.join(DATA, f"{ds}.dst.i32"), dtype=np.int32)
if task == "load":
    report(0, 0, len(s)); sys.exit()
n = int(max(s.max(), d.max())) + 1
directed = DIRECTED[ds]
# searches start from the first endpoint in the file, which exists in every network (Orkut has no node 0)

if tool == "igraph":
    import igraph as ig
    def build():
        g = ig.Graph(n=n, edges=np.column_stack([s, d]), directed=directed)
        if not directed:
            g.simplify()
        return g
    if task == "memory":
        t = time.perf_counter(); g = build(); report(time.perf_counter() - t, 0, ""); sys.exit()
    if task == "build":
        t1, t2, g = timed(build); report(t1, t2, f"{g.vcount()} nodes {g.ecount()} edges"); sys.exit()
    g = build()
    f = {"pagerank": lambda: g.pagerank(),
         "components": lambda: g.connected_components(mode="weak"),
         "coreness": lambda: g.coreness(),
         "transitivity": lambda: g.transitivity_undirected(),
         "bfs": lambda: g.bfs(int(s[0])),
         "betweenness": lambda: g.betweenness(),
         "closeness": lambda: g.closeness()}[task]
    t1, t2, r = timed(f)
    summary = str(r) if isinstance(r, float) else f"{len(r)} components" if task == "components" else ""
    report(t1, t2, summary)
elif tool == "networkit":
    import networkit as nk
    nk.setNumberOfThreads(threads)
    def build():
        g = nk.graph.GraphFromCoo((s.astype(np.uint64), d.astype(np.uint64)), n=n, directed=directed)
        if not directed:
            g.removeMultiEdges()
        return g
    if task == "memory":
        t = time.perf_counter(); g = build(); report(time.perf_counter() - t, 0, ""); sys.exit()
    if task == "build":
        t1, t2, g = timed(build); report(t1, t2, f"{g.numberOfNodes()} nodes {g.numberOfEdges()} edges"); sys.exit()
    g = build()
    if task == "coreness":
        g.removeSelfLoops()
    def run(algo):
        algo.run(); return algo
    f = {"pagerank": lambda: run(nk.centrality.PageRank(g, 0.85, 1e-10)),
         "components": lambda: run(nk.components.WeaklyConnectedComponents(g) if directed else nk.components.ConnectedComponents(g)),
         "coreness": lambda: run(nk.centrality.CoreDecomposition(g)),    # self-ties removed below: NetworKit refuses them
         "transitivity": lambda: nk.globals.ClusteringCoefficient.exactGlobal(g),
         "bfs": lambda: run(nk.distance.BFS(g, int(s[0]))),
         "betweenness": lambda: run(nk.centrality.Betweenness(g)),
         "closeness": lambda: run(nk.centrality.Closeness(g, False, nk.centrality.ClosenessVariant.STANDARD))}[task]
    t1, t2, r = timed(f)
    report(t1, t2, str(r) if isinstance(r, float) else "")
elif tool == "networkx":
    import networkx as nx
    def build():
        g = nx.DiGraph() if directed else nx.Graph()
        g.add_edges_from(zip(s.tolist(), d.tolist()))
        return g
    if task == "build":
        t1, t2, g = timed(build); report(t1, t2, f"{g.number_of_nodes()} nodes {g.number_of_edges()} edges"); sys.exit()
    g = build()
    f = {"pagerank": lambda: nx.pagerank(g, tol=1e-10),
         "components": lambda: list(nx.weakly_connected_components(g) if directed else nx.connected_components(g)),
         "coreness": lambda: nx.core_number(g),
         "transitivity": lambda: nx.transitivity(g),
         "bfs": lambda: nx.single_source_shortest_path_length(g, int(s[0])),
         "betweenness": lambda: nx.betweenness_centrality(g, normalized=False),
         "closeness": lambda: nx.closeness_centrality(g)}[task]
    t1, t2, r = timed(f)
    report(t1, t2, str(r) if isinstance(r, float) else "")
