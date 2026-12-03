"""Graph constructions from Zenil, Kiani & Tegner (2017), plus null models and node orderings.

Paper: "Low Algorithmic Complexity Entropy-deceiving Graphs", Phys. Rev. E 96, 012308 (arXiv:1608.05972).
"""

from __future__ import annotations

import math

import mpmath
import networkx as nx
import numpy as np


# ---------------------------------------------------------------------------
# ZK graph
# ---------------------------------------------------------------------------

def zk_add_edges(G: nx.Graph) -> None:
    """One step of the paper's `AddEdges` rule (Theorem III.4), in place.

    Wolfram original:
        c = Max[VertexDegree[g]] + 1
        EdgeAdd[g, c -> i  for i in (c+1) .. (c + c - VertexDegree[g, c])]

    i.e. node c = (max degree + 1) is connected to the next `c - deg(c)` labels above it,
    creating new nodes where needed, so that c ends with degree exactly c ("core node").
    """
    c = max(d for _, d in G.degree()) + 1
    deg_c = G.degree(c) if c in G else 0
    for i in range(c + 1, 2 * c - deg_c + 1):
        G.add_edge(c, i)


def zk_graph(n: int) -> nx.Graph:
    """ZK_n: start from 1-2 and apply AddEdges until node k has degree k for every k <= n."""
    if n < 1:
        raise ValueError("n must be >= 1")
    G = nx.Graph()
    G.add_edge(1, 2)
    for _ in range(n - 1):
        zk_add_edges(G)
    return G


def a183136(n: int) -> int:
    """OEIS A183136: sum_{k=1}^n floor(k / phi), computed exactly with integers.

    floor(k/phi) = floor(k (sqrt5 - 1) / 2) = (isqrt(5 k^2) - k) // 2.
    """
    return sum((math.isqrt(5 * k * k) - k) // 2 for k in range(1, n + 1))


# ---------------------------------------------------------------------------
# Graph from the binary digits of pi
# ---------------------------------------------------------------------------

def pi_bits(count: int) -> np.ndarray:
    """First `count` binary digits of the fractional part of pi (0.001001000011111101...)."""
    with mpmath.workprec(count + 64):
        v = int(mpmath.floor(mpmath.pi * mpmath.mpf(2) ** count))
    bits = bin(v)[2:]  # leading "11" is the integer part 3
    frac = bits[2:]
    assert len(frac) == count
    return np.frombuffer(frac.encode(), dtype=np.uint8) - ord("0")


def pi_graph(n: int) -> nx.Graph:
    """Undirected graph without self-loops whose upper-triangle adjacency bits are pi's binary digits.

    The paper fills an n x n matrix with digits; to get an *undirected* graph with no self-loops we
    fill only the n(n-1)/2 upper-triangle cells (row by row) and mirror them.
    """
    bits = pi_bits(n * (n - 1) // 2)
    A = np.zeros((n, n), dtype=np.uint8)
    A[np.triu_indices(n, k=1)] = bits
    A = A + A.T
    return nx.from_numpy_array(A)


# ---------------------------------------------------------------------------
# Null models
# ---------------------------------------------------------------------------

def er_null(G: nx.Graph, seed: int) -> nx.Graph:
    """Erdos-Renyi G(n, m) with the same number of nodes and edges as G."""
    return nx.gnm_random_graph(G.number_of_nodes(), G.number_of_edges(), seed=seed)


def degree_preserving_null(G: nx.Graph, seed: int, swaps_per_edge: int = 10) -> nx.Graph:
    """Random graph with exactly G's degree sequence (double-edge swaps), relabelled 0..n-1."""
    H = nx.convert_node_labels_to_integers(G, ordering="sorted")
    m = H.number_of_edges()
    nx.double_edge_swap(H, nswap=swaps_per_edge * m, max_tries=swaps_per_edge * m * 100, seed=seed)
    return H


# ---------------------------------------------------------------------------
# Node orderings (the adjacency matrix depends on them; the graph does not)
# ---------------------------------------------------------------------------

def ordering(G: nx.Graph, kind: str, seed: int | None = None) -> list:
    """Node order used to write down the adjacency matrix.

    - "natural": sorted node labels (the construction order for ZK / BA)
    - "random":  a uniformly random permutation (an equally valid, isomorphic description)
    - "degree":  by degree, descending, ties by label (so it still depends on the labels)
    - "rcm":     reverse Cuthill-McKee (bandwidth-reducing; NOT canonical: the start node
                 and ties are picked by node iteration order, see E5)
    """
    nodes = sorted(G.nodes())
    if kind == "natural":
        return nodes
    if kind == "random":
        rng = np.random.default_rng(seed)
        return [nodes[i] for i in rng.permutation(len(nodes))]
    if kind == "degree":
        return sorted(nodes, key=lambda v: (-G.degree(v), v))
    if kind == "rcm":
        return list(nx.utils.reverse_cuthill_mckee_ordering(G))
    raise ValueError(f"unknown ordering {kind!r}")


def adjacency(G: nx.Graph, order: list | None = None) -> np.ndarray:
    """0/1 adjacency matrix (uint8) with rows/columns in `order` (default: sorted labels)."""
    if order is None:
        order = sorted(G.nodes())
    return nx.to_numpy_array(G, nodelist=order, dtype=np.uint8)
