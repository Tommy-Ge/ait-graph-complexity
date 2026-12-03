import math

import networkx as nx
import numpy as np
import pytest

from aitgraph.graphs import (
    a183136,
    adjacency,
    degree_preserving_null,
    er_null,
    ordering,
    pi_bits,
    pi_graph,
    zk_graph,
)

# Edge counts listed in the paper (Sec. III.C) for successive ZK iterations.
PAPER_EDGES = [1, 2, 4, 7, 10, 14, 18, 23, 29, 35, 42, 50, 58, 67, 76, 86, 97, 108, 120, 132, 145]


def test_zk_edge_counts_match_paper_list():
    assert [zk_graph(n).number_of_edges() for n in range(1, 22)] == PAPER_EDGES


@pytest.mark.parametrize("n", [1, 2, 10, 50, 200, 500])
def test_zk_edge_counts_match_a183136_formula(n):
    # The paper lists A183136 starting from its 2nd term, so |E(ZK_n)| = A183136(n + 1).
    assert zk_graph(n).number_of_edges() == a183136(n + 1)


def test_zk_node_count_is_golden_not_2n():
    # Paper's Corollary III.1 says |V(ZK_n)| is 2n-1 or 2n-2. Under the paper's own construction
    # (which reproduces its listed edge counts above), it is floor((n+1) * phi) - 1 instead.
    phi = (1 + 5**0.5) / 2
    G = nx.Graph([(1, 2)])
    from aitgraph.graphs import zk_add_edges

    for n in range(1, 501):
        if n > 1:
            zk_add_edges(G)
        assert G.number_of_nodes() == math.floor((n + 1) * phi) - 1
    assert G.number_of_nodes() not in (2 * 500 - 1, 2 * 500 - 2)


@pytest.mark.parametrize("n", [3, 8, 40, 150])
def test_zk_core_node_k_has_degree_k(n):
    G = zk_graph(n)
    assert all(G.degree(k) == k for k in range(1, n + 1))
    assert max(d for _, d in G.degree()) == n
    assert nx.number_of_selfloops(G) == 0


@pytest.mark.parametrize("n", [5, 20, 100])
def test_no_degree_value_appears_more_than_three_times(n):
    # Theorem III.2
    counts = np.bincount([d for _, d in zk_graph(n).degree()])
    assert counts.max() <= 3


def test_pi_bits_prefix():
    # pi = 11.001001000011111101101010100010001000010110100011...
    expected = "001001000011111101101010100010001000010110100011"
    assert "".join(map(str, pi_bits(len(expected)))) == expected


def test_pi_graph_is_simple_and_uses_upper_triangle():
    G = pi_graph(20)
    A = adjacency(G)
    assert (A == A.T).all() and A.trace() == 0
    assert (A[np.triu_indices(20, 1)] == pi_bits(190)).all()


def test_nulls_preserve_what_they_claim():
    G = zk_graph(30)
    E = er_null(G, seed=0)
    assert (E.number_of_nodes(), E.number_of_edges()) == (G.number_of_nodes(), G.number_of_edges())
    D = degree_preserving_null(G, seed=0)
    assert sorted(d for _, d in D.degree()) == sorted(d for _, d in G.degree())
    assert not nx.utils.graphs_equal(nx.convert_node_labels_to_integers(G, ordering="sorted"), D)


@pytest.mark.parametrize("kind", ["natural", "random", "degree", "rcm"])
def test_orderings_give_isomorphic_adjacency(kind):
    G = zk_graph(12)
    order = ordering(G, kind, seed=1)
    assert sorted(order) == sorted(G.nodes())
    H = nx.from_numpy_array(adjacency(G, order))
    assert nx.is_isomorphic(G, H)


def test_shuffled_copy_is_isomorphic_with_new_labels():
    from aitgraph.experiments import shuffled_copy
    G = zk_graph(20)
    H = shuffled_copy(G, seed=1)
    assert nx.is_isomorphic(G, H)
    assert list(H.nodes()) != list(G.nodes())
