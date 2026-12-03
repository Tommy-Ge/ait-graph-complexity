"""Make figures/*.png and the results tables from results/*.json, and write the tables into the READMEs.

Usage: python scripts/report.py
"""

from __future__ import annotations

import json
import math
import re
import warnings
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402

warnings.filterwarnings("ignore")
from aitgraph.graphs import zk_graph  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"

# Palette: validated categorical slots 1-2 (light surface), recessive ink and grid.
BLUE, ORANGE = "#2a78d6", "#eb6834"
SURFACE, INK, INK2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.labelsize": 9.5, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.8, "axes.axisbelow": True, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 8.5,
    "font.family": "DejaVu Sans", "lines.linewidth": 2, "lines.markersize": 6,
})


def load(name):
    return json.loads((RES / f"{name}.json").read_text())


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / name, dpi=200, bbox_inches="tight")
    plt.close(fig)


def subtitle(ax, text):
    ax.text(0, 1.015, text, transform=ax.transAxes, fontsize=8.5, color=INK2, va="bottom")


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def fig_ba_vs_er(rows):
    by = defaultdict(list)
    for r in rows:
        by[(r["m"], r["model"])].append(r["degree_entropy"])
    ms = sorted({r["m"] for r in rows})
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    for model, color, dx in (("BA", BLUE, -0.17), ("ER", ORANGE, 0.17)):
        for m in ms:
            ys = np.array(by[(m, model)])
            xs = m + dx + rng.uniform(-0.07, 0.07, len(ys))
            ax.scatter(xs, ys, s=10, color=color, alpha=0.35, linewidths=0)
            ax.plot([m + dx - 0.12, m + dx + 0.12], [ys.mean()] * 2, color=color, lw=2.2,
                    solid_capstyle="round")
        ax.plot([], [], color=color, lw=2.2,
                label="Barabási–Albert (preferential attachment)" if model == "BA" else "Erdős–Rényi, same edge count")
    ax.set_xticks(ms, [f"m = {m}" for m in ms])
    ax.set_ylabel("Degree-sequence entropy (bits)")
    ax.set_title("BA catches up with ER's degree entropy only at m = 4–5", pad=22)
    subtitle(ax, f"n = 50 nodes, {len(by[(ms[0], 'BA')])} graphs per group; bar = mean, dots = individual graphs")
    ax.legend(loc="lower right")
    ax.grid(axis="x", visible=False)
    save(fig, "fig1_ba_vs_er_degree_entropy.png")


def fig_zk_entropy(rows):
    n = [r["n"] for r in rows]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.plot(n, [r["log2_nodes"] for r in rows], color=MUTED, lw=1.2, ls=(0, (4, 3)),
            label="Maximum possible, log₂|V|")
    ax.plot(n, [r["degree_entropy"] for r in rows], color=BLUE, marker="o", label="ZK graph")
    ax.plot(n, [r["degree_entropy_er"]["mean"] for r in rows], color=ORANGE, marker="o",
            label="ER graph, same nodes and edges")
    ax.set_xlabel("ZK size n (largest degree)")
    ax.set_ylabel("Degree-sequence entropy (bits)")
    ax.set_title("A deterministic graph looks more random than a random one", pad=22)
    subtitle(ax, "Shannon entropy of the degree distribution; ER is the mean of 20 samples")
    ax.legend(loc="lower right")
    save(fig, "fig2_zk_degree_entropy.png")


def fig_zk_complexity(rows):
    n = [r["n"] for r in rows]
    fig, ax = plt.subplots(figsize=(6.4, 3.9))
    ax.axhline(1, color=MUTED, lw=1.2, ls=(0, (4, 3)))
    series = [
        ("bdm", "natural", BLUE, "-", "BDM, construction order"),
        ("compress", "natural", ORANGE, "-", "zlib, construction order"),
        ("bdm", "random", BLUE, (0, (5, 2.5)), "BDM, random relabelling"),
        ("compress", "random", ORANGE, (0, (5, 2.5)), "zlib, random relabelling"),
    ]
    for k, kind, color, ls, label in series:
        ys = [r[f"{k}_{kind}_ratio"] for r in rows]
        ax.plot(n, ys, color=color, ls=ls, marker="o" if kind == "natural" else "s",
                markerfacecolor=color if kind == "natural" else SURFACE, markeredgewidth=1.5, label=label)
    ax.set_yscale("log")
    ax.set_yticks([0.005, 0.01, 0.03, 0.1, 0.3, 1], ["0.5%", "1%", "3%", "10%", "30%", "100%"])
    ax.minorticks_off()
    ax.text(n[0], 1.08, "as complex as a random graph", fontsize=8.5, color=INK2, va="bottom")
    ax.set_ylim(0.004, 1.6)
    ax.set_xlabel("ZK size n (largest degree)")
    ax.set_ylabel("Complexity relative to ER null")
    ax.set_title("BDM's advantage over zlib depends on how nodes are labelled", pad=22)
    subtitle(ax, "ZK estimate ÷ mean over 20 ER graphs written in the same kind of order; log scale")
    ax.legend(loc="lower left", ncol=2)
    save(fig, "fig3_zk_complexity_vs_er.png")


ORDER_LABELS = {"natural": "Construction order", "rcm": "Reverse Cuthill–McKee",
                "degree": "Sorted by degree", "random": "Random relabelling"}


def fig_label_dependence(e3):
    kinds = ["natural", "rcm", "degree", "random"]
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    ax.axvline(1, color=MUTED, lw=1.2, ls=(0, (4, 3)))
    for k, color, dy, label in (("bdm", BLUE, 0.12, "BDM"), ("compress", ORANGE, -0.12, "zlib")):
        for i, kind in enumerate(kinds):
            e = e3["orderings"][kind][k]
            y = len(kinds) - 1 - i + dy
            vals = e["ratio_er_values"]
            if len(vals) > 1:
                ax.scatter(vals, [y] * len(vals), s=9, color=color, alpha=0.3, linewidths=0)
            ax.scatter([e["ratio_er"]], [y], s=46, color=color, edgecolors=SURFACE, linewidths=1.5, zorder=3)
            ax.annotate(f"{e['ratio_er']:.0%}" if e["ratio_er"] >= 0.1 else f"{e['ratio_er']:.1%}",
                        (max(vals + [e["ratio_er"]]), y), xytext=(8, 0), textcoords="offset points", va="center",
                        fontsize=8, color=INK2)
        ax.scatter([], [], s=46, color=color, label=label)
    ax.set_yticks(range(len(kinds)), [ORDER_LABELS[k] for k in reversed(kinds)])
    ax.set_xlim(0, 1.12)
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
    ax.set_xlabel("ZK complexity as % of an ER graph written in the same order")
    ax.set_title(f"Same graph, four descriptions (ZK, n = {e3['n']}, {e3['nodes']} nodes)", pad=22)
    subtitle(ax, "Faint dots: 50 random relabellings. Dashed line: as complex as a random graph")
    ax.legend(loc="upper right", bbox_to_anchor=(0.97, 1.0))
    ax.grid(axis="y", visible=False)
    save(fig, "fig4_label_dependence.png")


def fig_zk_drawing():
    n = 8
    G = zk_graph(n)
    core = set(range(1, n + 1))
    pos = nx.kamada_kawai_layout(G)
    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    ax.set_axis_off()
    nx.draw_networkx_edges(G, pos, ax=ax, edge_color="#c9c8c2", width=1.0)
    nx.draw_networkx_nodes(G, pos, nodelist=[v for v in G if v not in core], node_color=SURFACE,
                           edgecolors=MUTED, linewidths=1.2, node_size=150, ax=ax)
    nx.draw_networkx_nodes(G, pos, nodelist=sorted(core), node_color=BLUE, edgecolors=SURFACE,
                           linewidths=1.5, node_size=260, ax=ax)
    nx.draw_networkx_labels(G, pos, labels={v: str(v) for v in core}, font_size=8, font_color="white", ax=ax)
    ax.set_title(f"ZK$_{{{n}}}$: core node k has degree k", pad=8)
    ax.text(0.0, -0.04, "Filled: core nodes 1–8.  Hollow: supportive nodes.", transform=ax.transAxes,
            fontsize=8, color=INK2)
    save(fig, "fig0_zk8.png")


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

def pct(x):
    return f"{x:.1%}" if x < 0.1 else f"{x:.0%}"


def table_e1(rows):
    by = defaultdict(list)
    for r in rows:
        by[(r["m"], r["model"])].append(r)
    out = ["| m | edges | H(deg) BA | H(deg) ER | BA − ER | Mann–Whitney p | BDM BA / ER (construction order) | BDM BA / ER (random labels) |",
           "|---|---|---|---|---|---|---|---|"]
    for m in sorted({r["m"] for r in rows}):
        ba, er = by[(m, "BA")], by[(m, "ER")]
        hb = np.array([r["degree_entropy"] for r in ba])
        he = np.array([r["degree_entropy"] for r in er])
        p = mannwhitneyu(hb, he).pvalue
        rn = np.mean([r["bdm_natural"] for r in ba]) / np.mean([r["bdm_natural"] for r in er])
        rr = np.mean([r["bdm_random"] for r in ba]) / np.mean([r["bdm_random"] for r in er])
        out.append(f"| {m} | {ba[0]['edges']} | {hb.mean():.2f} ± {hb.std(ddof=1):.2f} | {he.mean():.2f} ± {he.std(ddof=1):.2f} "
                   f"| {hb.mean() - he.mean():+.2f} | {p:.1g} | {rn:.2f} | {rr:.2f} |")
    return "\n".join(out)


def table_e2(rows):
    out = ["| n | \\|V\\| | \\|E\\| | H(deg) ZK | H(deg) ER | log₂\\|V\\| | H(adj) ZK = ER | BDM ÷ ER, construction order | zlib ÷ ER, construction order | BDM ÷ ER, random labels | zlib ÷ ER, random labels |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        out.append(f"| {r['n']} | {r['nodes']} | {r['edges']} | {r['degree_entropy']:.2f} | {r['degree_entropy_er']['mean']:.2f} "
                   f"| {r['log2_nodes']:.2f} | {r['adjacency_entropy']:.3f} | {pct(r['bdm_natural_ratio'])} | {pct(r['compress_natural_ratio'])} "
                   f"| {pct(r['bdm_random_ratio'])} | {pct(r['compress_random_ratio'])} |")
    return "\n".join(out)


def table_e3(e3):
    out = ["| Node order | BDM ÷ ER | BDM ÷ degree-preserving | zlib ÷ ER | zlib ÷ degree-preserving |",
           "|---|---|---|---|---|"]
    for kind in ("natural", "rcm", "degree", "random"):
        b, c = e3["orderings"][kind]["bdm"], e3["orderings"][kind]["compress"]
        sd = lambda e: f" (± {e['zk']['std'] / e['er']['mean']:.1%})" if e["zk"]["n"] > 1 else ""  # noqa: E731
        out.append(f"| {ORDER_LABELS[kind]} | {pct(b['ratio_er'])}{sd(b)} | {pct(b['ratio_dp'])} | "
                   f"{pct(c['ratio_er'])}{sd(c)} | {pct(c['ratio_dp'])} |")
    return "\n".join(out)


def log2_factorial(n: int) -> float:
    return math.lgamma(n + 1) / math.log(2)


def log2_binom(n: int, k: int) -> float:
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)) / math.log(2)


def table_e3_bound(e3):
    """Ceiling on K(relabelled ZK) / K(ER) implied by AIT, versus what the estimators report."""
    V, m = e3["nodes"], e3["edges"]
    perm = log2_factorial(V)                  # bits to name the relabelling
    er_k = log2_binom(V * (V - 1) // 2, m)    # K of a typical G(V, m) graph, up to O(log)
    r = e3["orderings"]["random"]
    return "\n".join([
        "| Quantity | Value |", "|---|---|",
        f"| Bits to specify a relabelling, log₂(\\|V\\|!) | {perm:,.0f} |",
        f"| K of a typical ER graph with the same \\|V\\|, \\|E\\|, log₂ C(\\|V\\|(\\|V\\|−1)/2, \\|E\\|) | {er_k:,.0f} |",
        f"| **Rough ceiling on K(relabelled ZK) ÷ K(ER)**, ignoring the O(log n) and reference-machine constant terms | **≈ {perm / er_k:.0%}** |",
        f"| BDM's estimate of the same ratio | {r['bdm']['ratio_er']:.0%} |",
        f"| zlib's estimate of the same ratio | {r['compress']['ratio_er']:.0%} |",
    ])


def table_e5(e5):
    out = ["| Ordering, applied after shuffling the labels | BDM ÷ ER, on construction labels | BDM ÷ ER, mean ± sd over shuffles | range | distinct BDM values | zlib ÷ ER, mean ± sd |",
           "|---|---|---|---|---|---|"]
    for kind in ("rcm", "degree"):
        b, c = e5["orderings"][kind]["bdm"], e5["orderings"][kind]["compress"]
        out.append(f"| {ORDER_LABELS[kind]} | {pct(b['construction_labels_ratio'])} | {b['ratio_mean']:.1%} ± {b['ratio_std']:.1%} "
                   f"| {b['ratio_min']:.1%}–{b['ratio_max']:.1%} | {b['distinct_values']} of {e5['perms']} "
                   f"| {c['ratio_mean']:.1%} ± {c['ratio_std']:.1%} |")
    return "\n".join(out)


def table_e4(rows):
    out = ["| n | density | degree range | H(adj) | H(deg) π graph | H(deg) ER | log₂ n | BDM ÷ ER (z) | zlib ÷ ER |",
           "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        out.append(f"| {r['n']} | {r['density']:.3f} | {r['degree_min']}–{r['degree_max']} | {r['adjacency_entropy']:.4f} "
                   f"| {r['degree_entropy']:.2f} | {r['degree_entropy_er']['mean']:.2f} | {r['log2_n']:.0f} "
                   f"| {r['bdm_ratio']:.3f} ({r['bdm_z']:+.1f}) | {r['compress_ratio']:.3f} |")
    return "\n".join(out)


def inject(path: Path, tables: dict) -> None:
    if not path.exists():
        return
    text = path.read_text()
    for key, md in tables.items():
        pat = re.compile(rf"(<!-- TABLE:{key} -->\n)(?:.*?\n)?(<!-- /TABLE:{key} -->)", re.S)
        text, k = pat.subn(lambda m: m.group(1) + md + "\n" + m.group(2), text)
        if k == 0:
            print(f"  (no marker for {key} in {path.name})")
    path.write_text(text)


def main():
    e1, e2, e3, e4, e5 = (load(n) for n in ("e1_ba_vs_er", "e2_zk_growth", "e3_label_dependence", "e4_pi_graphs",
                                            "e5_ordering_stability"))
    fig_zk_drawing()
    fig_ba_vs_er(e1)
    fig_zk_entropy(e2)
    fig_zk_complexity(e2)
    fig_label_dependence(e3)
    tables = {"e1": table_e1(e1), "e2": table_e2(e2), "e3": table_e3(e3), "e3bound": table_e3_bound(e3),
              "e4": table_e4(e4), "e5": table_e5(e5)}
    (RES / "tables.md").write_text("\n\n".join(f"## {k}\n\n{v}" for k, v in tables.items()) + "\n")
    for readme in ("README.md", "README.zh-CN.md"):
        inject(ROOT / readme, tables)
    print("wrote figures/ and results/tables.md")


if __name__ == "__main__":
    main()
