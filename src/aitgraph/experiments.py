"""The four experiments. Each returns plain dicts/lists so results can be dumped to JSON."""

from __future__ import annotations

import numpy as np
import networkx as nx

from .graphs import adjacency, degree_preserving_null, er_null, ordering, pi_graph, zk_graph
from .measures import (
    adjacency_entropy,
    bdm_bits,
    block_entropy,
    compressed_bits,
    degree_entropy,
)

ORDERINGS = ("natural", "degree", "rcm", "random")


def matrix_measures(G: nx.Graph, kind: str, seed: int = 0) -> dict:
    """Description-dependent measures of G's adjacency matrix written in node order `kind`."""
    A = adjacency(G, ordering(G, kind, seed))
    return {"bdm": bdm_bits(A), "compress": compressed_bits(A), "block_entropy": block_entropy(A)}


def _stats(xs) -> dict:
    xs = np.asarray(xs, dtype=float)
    return {"mean": float(xs.mean()), "std": float(xs.std(ddof=1)) if len(xs) > 1 else 0.0, "n": len(xs)}


# ---------------------------------------------------------------------------
# E1  Paper Fig. 3: degree-sequence entropy of Barabasi-Albert vs Erdos-Renyi graphs
# ---------------------------------------------------------------------------

def ba_vs_er(n: int = 50, ms=(1, 2, 3, 4, 5), seeds: int = 30) -> list[dict]:
    rows = []
    for m in ms:
        for s in range(seeds):
            ba = nx.barabasi_albert_graph(n, m, seed=s)
            er = er_null(ba, seed=1000 + s)  # same n and number of edges -> same edge density
            for model, G in (("BA", ba), ("ER", er)):
                row = {"m": m, "seed": s, "model": model, "edges": G.number_of_edges(),
                       "degree_entropy": degree_entropy(G), "adjacency_entropy": adjacency_entropy(G)}
                for kind in ("natural", "random"):
                    for k, v in matrix_measures(G, kind, seed=s).items():
                        row[f"{k}_{kind}"] = v
                rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# E2  ZK graph growth: entropy vs compression vs BDM, relative to null models
# ---------------------------------------------------------------------------

def zk_growth(ns=(10, 20, 30, 50, 75, 100, 150, 200, 300), nulls: int = 20) -> list[dict]:
    rows = []
    for n in ns:
        G = zk_graph(n)
        V = G.number_of_nodes()
        er = [er_null(G, seed=s) for s in range(nulls)]
        row = {
            "n": n, "nodes": V, "edges": G.number_of_edges(),
            "max_degree_repeats": int(np.bincount([d for _, d in G.degree()]).max()),
            "degree_entropy": degree_entropy(G),
            "log2_nodes": float(np.log2(V)),
            "degree_entropy_er": _stats([degree_entropy(H) for H in er]),
            "adjacency_entropy": adjacency_entropy(G),
            "adjacency_entropy_er": _stats([adjacency_entropy(H) for H in er]),
        }
        for kind in ("natural", "random"):
            zk = matrix_measures(G, kind, seed=0)
            null = [matrix_measures(H, kind, seed=100 + i) for i, H in enumerate(er)]
            for k in ("bdm", "compress"):
                st = _stats([x[k] for x in null])
                row[f"{k}_{kind}"] = zk[k]
                row[f"{k}_{kind}_er"] = st
                row[f"{k}_{kind}_ratio"] = zk[k] / st["mean"]
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# E3  Extension: how much of BDM's verdict depends on the node labelling?
# ---------------------------------------------------------------------------

def label_dependence(n: int = 100, nulls: int = 50, perms: int = 50) -> dict:
    G = zk_graph(n)
    er = [er_null(G, seed=s) for s in range(nulls)]
    dp = [degree_preserving_null(G, seed=s) for s in range(nulls)]
    out = {"n": n, "nodes": G.number_of_nodes(), "edges": G.number_of_edges(), "orderings": {}}
    for kind in ORDERINGS:
        reps = range(perms) if kind == "random" else [0]
        zk = [matrix_measures(G, kind, seed=r) for r in reps]
        # Null graphs are written down with the *same* ordering rule, so the comparison is fair.
        er_m = [matrix_measures(H, kind, seed=500 + i) for i, H in enumerate(er)]
        dp_m = [matrix_measures(H, kind, seed=900 + i) for i, H in enumerate(dp)]
        entry = {}
        for k in ("bdm", "compress", "block_entropy"):
            z = _stats([x[k] for x in zk])
            e = _stats([x[k] for x in er_m])
            d = _stats([x[k] for x in dp_m])
            entry[k] = {
                "zk": z, "er": e, "dp": d,
                "ratio_er": z["mean"] / e["mean"], "ratio_dp": z["mean"] / d["mean"],
                "ratio_er_values": [x[k] / e["mean"] for x in zk],
                "z_dp": (z["mean"] - d["mean"]) / d["std"] if d["std"] > 0 else float("nan"),
            }
        out["orderings"][kind] = entry
    # Degree entropy is label-free: same for every ordering.
    out["degree_entropy"] = {"zk": degree_entropy(G), "er": _stats([degree_entropy(H) for H in er]),
                             "dp": _stats([degree_entropy(H) for H in dp])}
    return out


# ---------------------------------------------------------------------------
# E4  Paper Fig. 1: graphs from the binary digits of pi
# ---------------------------------------------------------------------------

def pi_graphs(ns=(32, 64, 128, 256, 512), nulls: int = 20) -> list[dict]:
    rows = []
    for n in ns:
        G = pi_graph(n)
        er = [er_null(G, seed=s) for s in range(nulls)]
        degs = [d for _, d in G.degree()]
        row = {
            "n": n, "edges": G.number_of_edges(), "density": nx.density(G),
            "degree_mean": float(np.mean(degs)), "degree_std": float(np.std(degs)),
            "degree_min": int(min(degs)), "degree_max": int(max(degs)),
            "adjacency_entropy": adjacency_entropy(G),
            "degree_entropy": degree_entropy(G), "log2_n": float(np.log2(n)),
            "degree_entropy_er": _stats([degree_entropy(H) for H in er]),
        }
        zk = matrix_measures(G, "natural")
        null = [matrix_measures(H, "natural") for H in er]
        for k in ("bdm", "compress"):
            st = _stats([x[k] for x in null])
            row[k] = zk[k]
            row[f"{k}_er"] = st
            row[f"{k}_ratio"] = zk[k] / st["mean"]
            row[f"{k}_z"] = (zk[k] - st["mean"]) / st["std"] if st["std"] > 0 else float("nan")
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# E5  Extension: are the "label-free" orderings actually label-free?
# ---------------------------------------------------------------------------

def shuffled_copy(G: nx.Graph, seed: int) -> nx.Graph:
    """An isomorphic copy of G with random labels and random node/edge insertion order."""
    rng = np.random.default_rng(seed)
    nodes = list(G.nodes())
    mapping = dict(zip(nodes, (int(i) for i in rng.permutation(len(nodes)))))
    H = nx.Graph()
    H.add_nodes_from(mapping[nodes[i]] for i in rng.permutation(len(nodes)))
    edges = list(G.edges())
    H.add_edges_from((mapping[edges[i][0]], mapping[edges[i][1]]) for i in rng.permutation(len(edges)))
    return H


def ordering_stability(n: int = 100, nulls: int = 50, perms: int = 50) -> dict:
    """Shuffle ZK's labels first, then apply RCM / degree ordering; how much does the score move?"""
    G = zk_graph(n)
    er = [er_null(G, seed=s) for s in range(nulls)]
    out = {"n": n, "nodes": G.number_of_nodes(), "perms": perms, "orderings": {}}
    for kind in ("rcm", "degree"):
        base = matrix_measures(G, kind)  # applied to the construction labels, as in E3
        zk = [matrix_measures(shuffled_copy(G, 3000 + r), kind) for r in range(perms)]
        er_m = [matrix_measures(shuffled_copy(H, 4000 + i), kind) for i, H in enumerate(er)]
        entry = {}
        for k in ("bdm", "compress"):
            e = _stats([x[k] for x in er_m])
            ratios = np.array([x[k] / e["mean"] for x in zk])
            entry[k] = {
                "er": e,
                "construction_labels_ratio": base[k] / e["mean"],
                "ratio_mean": float(ratios.mean()), "ratio_std": float(ratios.std(ddof=1)),
                "ratio_min": float(ratios.min()), "ratio_max": float(ratios.max()),
                "ratio_values": ratios.tolist(),
                "distinct_values": len({round(x[k], 6) for x in zk}),
            }
        out["orderings"][kind] = entry
    return out
