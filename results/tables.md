## e1

| m | edges | H(deg) BA | H(deg) ER | BA − ER | Mann–Whitney p | BDM BA / ER (construction order) | BDM BA / ER (random labels) |
|---|---|---|---|---|---|---|---|
| 1 | 49 | 1.61 ± 0.11 | 2.32 ± 0.10 | -0.72 | 3e-11 | 1.06 | 1.01 |
| 2 | 96 | 2.35 ± 0.09 | 2.76 ± 0.13 | -0.41 | 5e-11 | 1.00 | 1.00 |
| 3 | 141 | 2.73 ± 0.11 | 3.01 ± 0.12 | -0.28 | 5e-10 | 0.94 | 0.98 |
| 4 | 184 | 3.07 ± 0.11 | 3.14 ± 0.12 | -0.06 | 0.03 | 0.94 | 0.96 |
| 5 | 225 | 3.32 ± 0.11 | 3.24 ± 0.13 | +0.08 | 0.07 | 0.92 | 0.97 |

## e2

| n | \|V\| | \|E\| | H(deg) ZK | H(deg) ER | log₂\|V\| | H(adj) ZK = ER | BDM ÷ ER, construction order | zlib ÷ ER, construction order | BDM ÷ ER, random labels | zlib ÷ ER, random labels |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 16 | 35 | 3.16 | 2.38 | 4.00 | 0.871 | 73% | 89% | 93% | 99% |
| 20 | 32 | 132 | 4.16 | 3.02 | 5.00 | 0.836 | 31% | 68% | 94% | 91% |
| 30 | 49 | 291 | 4.73 | 3.39 | 5.61 | 0.807 | 21% | 44% | 94% | 79% |
| 50 | 81 | 794 | 5.46 | 3.79 | 6.34 | 0.803 | 10% | 30% | 92% | 68% |
| 75 | 121 | 1770 | 6.05 | 4.10 | 6.92 | 0.801 | 5.1% | 22% | 85% | 57% |
| 100 | 162 | 3133 | 6.46 | 4.32 | 7.34 | 0.795 | 2.9% | 18% | 72% | 49% |
| 150 | 243 | 7017 | 7.05 | 4.64 | 7.92 | 0.793 | 1.7% | 12% | 75% | 40% |
| 200 | 324 | 12446 | 7.46 | 4.86 | 8.34 | 0.791 | 1.0% | 9.9% | 79% | 33% |
| 300 | 486 | 27940 | 8.05 | 5.16 | 8.92 | 0.790 | 0.6% | 6.9% | 76% | 25% |

## e3

| Node order | BDM ÷ ER | BDM ÷ degree-preserving | zlib ÷ ER | zlib ÷ degree-preserving |
|---|---|---|---|---|
| Construction order | 2.9% | 4.5% | 18% | 22% |
| Reverse Cuthill–McKee | 7.4% | 11% | 22% | 26% |
| Sorted by degree | 12% | 18% | 27% | 33% |
| Random relabelling | 79% (± 3.2%) | 91% | 49% (± 0.7%) | 52% |

## e3bound

| Quantity | Value |
|---|---|
| Bits to specify a relabelling, log₂(\|V\|!) | 960 |
| K of a typical ER graph with the same \|V\|, \|E\|, log₂ C(\|V\|(\|V\|−1)/2, \|E\|) | 10,366 |
| **Rough ceiling on K(relabelled ZK) ÷ K(ER)**, ignoring the O(log n) and reference-machine constant terms | **≈ 9%** |
| BDM's estimate of the same ratio | 79% |
| zlib's estimate of the same ratio | 49% |

## e4

| n | density | degree range | H(adj) | H(deg) π graph | H(deg) ER | log₂ n | BDM ÷ ER (z) | zlib ÷ ER |
|---|---|---|---|---|---|---|---|---|
| 32 | 0.456 | 10–19 | 0.9943 | 2.98 | 3.14 | 5 | 1.018 (+0.8) | 1.000 |
| 64 | 0.484 | 18–39 | 0.9992 | 3.67 | 3.74 | 6 | 1.002 (+0.2) | 1.000 |
| 128 | 0.499 | 52–76 | 1.0000 | 4.33 | 4.34 | 7 | 1.005 (+1.0) | 1.000 |
| 256 | 0.501 | 106–152 | 1.0000 | 4.89 | 4.90 | 8 | 1.010 (+2.2) | 1.000 |
| 512 | 0.500 | 216–289 | 1.0000 | 5.49 | 5.44 | 9 | 0.993 (-1.9) | 1.000 |

## e5

| Ordering, applied after shuffling the labels | BDM ÷ ER, on construction labels | BDM ÷ ER, mean ± sd over shuffles | range | distinct BDM values | zlib ÷ ER, mean ± sd |
|---|---|---|---|---|---|
| Reverse Cuthill–McKee | 7.4% | 6.8% ± 1.4% | 3.4%–7.4% | 2 of 50 | 21.5% ± 1.2% |
| Sorted by degree | 12% | 14.9% ± 0.9% | 12.8%–16.7% | 50 of 50 | 27.1% ± 0.3% |
