"""The Python references for milestone 3, written to test/data/expected_groups_nx.csv:
NetworkX's two-mode centralities and projections (Borgatti and Everett 1997),
cpnet's Borgatti-Everett core-periphery fit, the Growth Lab's ecomplexity, and
Coscia and Neffke's noise-corrected scores. Run from the package folder:

    bench/.venv/bin/python test/python/groups.py
"""
import csv
import math
import warnings

import networkx as nx
from networkx.algorithms import bipartite
import numpy as np
import pandas as pd
import cpnet
from ecomplexity import ecomplexity, proximity

warnings.filterwarnings("ignore")
rows = []


def emit(net, measure, options, values):
    for k, v in values.items():
        rows.append((net, measure, options, str(k), float(v)))


# ---- two modes: Southern Women ----
sw = nx.Graph()
women, events = [], []
with open("test/data/southernwomen.csv") as f:
    for r in csv.DictReader(f):
        if r["woman"] not in women:
            women.append(r["woman"])
        if r["event"] not in events:
            events.append(r["event"])
        sw.add_edge(r["woman"], r["event"])
emit("southernwomen", "degree", "normalise", bipartite.degree_centrality(sw, women))
emit("southernwomen", "closeness", "normalise", bipartite.closeness_centrality(sw, women, normalized=True))
emit("southernwomen", "betweenness", "normalise", bipartite.betweenness_centrality(sw, women))


def pairs(graph, weight="weight"):
    return {f"{a}|{b}": d[weight] for a, b, d in graph.edges(data=True)}


for side, nodes in (("woman", women), ("event", events)):
    emit("southernwomen", "project", f"{side},count", pairs(bipartite.weighted_projected_graph(sw, nodes)))
    emit("southernwomen", "project", f"{side},newman", pairs(bipartite.collaboration_weighted_projected_graph(sw, nodes)))
    emit("southernwomen", "project", f"{side},jaccard", pairs(bipartite.overlap_weighted_projected_graph(sw, nodes, jaccard=True)))

# ---- core and periphery: the best of many runs of cpnet's Borgatti-Everett ----
karate = nx.karate_club_graph()
karate = nx.relabel_nodes(karate, {v: v + 1 for v in karate.nodes})
for u, v in karate.edges:
    karate[u][v].pop("weight", None)
florentine = nx.florentine_families_graph()
for name, g in (("karate", karate), ("florentine", florentine)):
    np.random.seed(1)
    be = cpnet.BE(num_runs=200)
    be.detect(g)
    emit(name, "coreperiphery", "cpnet_best", {"all": be.Q_})

# ---- economic complexity: the Growth Lab's ecomplexity ----
trade = pd.read_csv("test/data/trade.csv")
trade["year"] = 2022
cols = {"time": "year", "loc": "country", "prod": "product", "val": "value"}
cdata = ecomplexity(trade, cols, verbose=False)
eci = cdata.groupby("country")["eci"].first()
pci = cdata.groupby("product")["pci"].first()
emit("trade", "eci", "", eci.to_dict())
emit("trade", "pci", "", pci.to_dict())
emit("trade", "density", "", {f"{c}|{p}": v for c, p, v in zip(cdata["country"], cdata["product"], cdata["density"])})
emit("trade", "rca", "", {f"{c}|{p}": v for c, p, v, x in zip(cdata["country"], cdata["product"], cdata["rca"], cdata["value"]) if x > 0})
prox = proximity(trade, cols)
emit("trade", "proximity", "", {f"{a}|{b}": v for a, b, v in zip(prox["product_1"], prox["product_2"], prox["proximity"]) if a < b and v > 0})


# ---- the noise-corrected backbone (Coscia and Neffke 2017) ----
# Their formulas on the adjacency matrix: an undirected tie appears in it both ways.
def noise_corrected(edges, directed):
    table = list(edges)
    if not directed:
        table += [(b, a, w) for a, b, w in edges]
    table = [(a, b, w) for a, b, w in table if a != b]
    ni, nj = {}, {}
    for a, b, w in table:
        ni[a] = ni.get(a, 0) + w
        nj[b] = nj.get(b, 0) + w
    n = sum(w for _, _, w in table)
    score, sdev = {}, {}
    for a, b, w in edges:
        if a == b:
            continue
        x, y = ni[a], nj[b]
        mean_prior = x * y / n / n
        kappa = n / (x * y)
        s = (kappa * w - 1) / (kappa * w + 1)
        var_prior = (1 / n**2) * (x * y * (n - x) * (n - y)) / (n**2 * (n - 1))
        alpha_prior = (mean_prior**2 / var_prior) * (1 - mean_prior) - mean_prior
        beta_prior = (mean_prior / var_prior) * (1 - mean_prior**2) - (1 - mean_prior)
        alpha_post = alpha_prior + w
        beta_post = n - w + beta_prior
        expected = alpha_post / (alpha_post + beta_post)
        var_n = expected * (1 - expected) * n
        d = (1.0 / (x * y)) - (n * ((x + y) / ((x * y) ** 2)))
        var_c = var_n * (((2 * (kappa + (w * d))) / (((kappa * w) + 1) ** 2)) ** 2)
        score[f"{a}|{b}"] = s
        sdev[f"{a}|{b}"] = math.sqrt(var_c)
    return score, sdev


with open("test/data/directed.csv") as f:
    de = [(r["from"], r["to"], float(r["weight"])) for r in csv.DictReader(f)]
with open("test/data/undirected.csv") as f:
    ue = [(r["a"], r["b"], float(r["w"])) for r in csv.DictReader(f)]
for name, edges, directed in (("directed", de, True), ("undirected", ue, False)):
    score, sdev = noise_corrected(edges, directed)
    emit(name, "noisecorrected", "score", score)
    emit(name, "noisecorrected", "sdev", sdev)

with open("test/data/expected_groups_nx.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["network", "measure", "options", "key", "value"])
    w.writerows(rows)
print(len(rows), "rows written, networkx", nx.__version__, "cpnet", cpnet.__version__ if hasattr(cpnet, "__version__") else "")
