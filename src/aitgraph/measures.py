"""Complexity measures: Shannon entropies of different graph descriptions, lossless compression, and BDM."""

from __future__ import annotations

import warnings
import zlib
from collections import Counter
from functools import lru_cache

import networkx as nx
import numpy as np

with warnings.catch_warnings():  # pybdm 0.1.0 has an invalid escape in a docstring
    warnings.simplefilter("ignore", SyntaxWarning)
    from pybdm import BDM
    from pybdm.partitions import PartitionRecursive


def shannon_entropy(values) -> float:
    """Shannon entropy (bits) of the empirical distribution of `values`."""
    counts = np.fromiter(Counter(values).values(), dtype=float)
    p = counts / counts.sum()
    return float(-(p * np.log2(p)).sum())


def degree_entropy(G: nx.Graph) -> float:
    """Entropy of the degree-sequence distribution (the paper's Fig. 3). Label-free."""
    return shannon_entropy(d for _, d in G.degree())


def adjacency_entropy(G: nx.Graph) -> float:
    """Entropy of the n(n-1)/2 upper-triangle adjacency bits, i.e. the binary entropy of edge density."""
    n, m = G.number_of_nodes(), G.number_of_edges()
    p = m / (n * (n - 1) / 2)
    if p in (0.0, 1.0):
        return 0.0
    return float(-(p * np.log2(p) + (1 - p) * np.log2(1 - p)))


@lru_cache(maxsize=1)
def _bdm() -> BDM:
    # 2-D BDM with 4x4 CTM blocks; leftover strips are split recursively down to 2x2 (pybdm "recursive").
    return BDM(ndim=2, partition=PartitionRecursive, min_length=2)


def bdm_bits(A: np.ndarray) -> float:
    """Block Decomposition Method estimate of algorithmic complexity (bits) of a 0/1 matrix."""
    return float(_bdm().bdm(A.astype(int)))


def block_entropy(A: np.ndarray) -> float:
    """Shannon entropy (bits per block) of the same 4x4 block partition BDM uses."""
    return float(_bdm().ent(A.astype(int)))


def compressed_bits(A: np.ndarray) -> float:
    """Lossless-compression length (bits) of the adjacency matrix, zlib level 9.

    Each row is packed and zero-padded to whole bytes separately. Packing the flattened matrix instead
    puts identical rows at different bit offsets whenever n % 8 != 0, which a byte-level LZ77
    compressor cannot match, so the measure would jump with n mod 8.
    """
    packed = np.packbits(A.astype(np.uint8), axis=1).tobytes()
    return 8.0 * len(zlib.compress(packed, 9))
