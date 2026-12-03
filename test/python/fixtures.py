"""NetworkX's answers where igraph has none, written to test/data/expected_nx.csv.

Run from the package folder with the benchmark environment's Python:

    bench/.venv/bin/python test/python/fixtures.py
"""
import csv
import networkx as nx

rows = []

def emit(net, measure, options, values):
    for k, v in values.items():
        rows.append((net, measure, options, str(k), float(v)))

karate = nx.karate_club_graph()                      # nodes 0-33; the suite adds 1
karate = nx.relabel_nodes(karate, {v: v + 1 for v in karate.nodes})
for u, v in karate.edges:
    karate[u][v].pop("weight", None)

d = nx.DiGraph()
with open("test/data/directed.csv") as f:
    for r in csv.DictReader(f):
        d.add_edge(r["from"], r["to"], weight=float(r["weight"]))

u = nx.Graph()
with open("test/data/undirected_nodes.csv") as f:
    for r in csv.DictReader(f):
        u.add_node(r["id"])
with open("test/data/undirected.csv") as f:
    for r in csv.DictReader(f):
        u.add_edge(r["a"], r["b"], weight=float(r["w"]))

emit("karate", "effectivesize", "", nx.effective_size(karate))
# `nodes` given, so NetworkX takes its loop, which follows Burt's formula; with SciPy installed its
# matrix shortcut (NetworkX 3.7) divides each mutual weight by the wrong node's largest one.
emit("undirected", "effectivesize", "", {k: v for k, v in nx.effective_size(u, nodes=list(u), weight="weight").items() if v == v})
emit("directed", "effectivesize", "", {k: v for k, v in nx.effective_size(d, nodes=list(d), weight="weight").items() if v == v})
emit("undirected", "clustering", "onnela", nx.clustering(u, weight="weight"))
emit("karate", "richclub", "", nx.rich_club_coefficient(karate, normalized=False))

with open("test/data/expected_nx.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["network", "measure", "options", "key", "value"])
    w.writerows(rows)
print(len(rows), "rows written, networkx", nx.__version__)
