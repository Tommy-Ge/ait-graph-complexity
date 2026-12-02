import networkx as nx
import numpy as np

from aitgraph.measures import (
    adjacency_entropy,
    bdm_bits,
    block_entropy,
    compressed_bits,
    degree_entropy,
    shannon_entropy,
)


def test_shannon_entropy_basics():
    assert shannon_entropy([1, 1, 1]) == 0.0
    assert shannon_entropy([0, 1]) == 1.0
    assert abs(shannon_entropy(range(8)) - 3.0) < 1e-12


def test_degree_and_adjacency_entropy():
    assert degree_entropy(nx.cycle_graph(10)) == 0.0  # regular
    assert adjacency_entropy(nx.complete_graph(5)) == 0.0
    # density 1/2 -> 1 bit
    G = nx.Graph([(0, 1), (2, 3), (0, 2)])  # 4 nodes, 3 of 6 possible edges
    assert abs(adjacency_entropy(G) - 1.0) < 1e-12


def test_structured_matrices_score_below_random():
    rng = np.random.default_rng(0)
    R = rng.integers(0, 2, (32, 32))
    Z = np.zeros((32, 32), dtype=int)
    C = np.indices((32, 32)).sum(axis=0) % 2  # checkerboard
    for f in (bdm_bits, compressed_bits):
        assert f(Z) < f(R)
        assert f(C) < f(R)
    assert block_entropy(Z) == 0.0
    assert block_entropy(R) > 5


def test_compression_sees_repeated_rows_for_any_width():
    # A matrix made of one repeated random row must compress far below a random matrix of the same
    # size, whether or not the row length is a multiple of 8 (regression: bit-offset misalignment).
    rng = np.random.default_rng(1)
    for n in (240, 243, 244):
        rep = np.tile(rng.integers(0, 2, n), (n, 1))
        rnd = rng.integers(0, 2, (n, n))
        assert compressed_bits(rep) < 0.1 * compressed_bits(rnd)
