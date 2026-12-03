"""Run all experiments and write results/*.json.  Usage: python scripts/run_all.py [--quick]"""

from __future__ import annotations

import argparse
import json
import platform
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

from aitgraph import experiments as ex  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"


def dump(name: str, obj) -> None:
    OUT.mkdir(exist_ok=True)
    (OUT / f"{name}.json").write_text(json.dumps(obj, indent=1))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="small sizes, for a smoke test")
    args = ap.parse_args()

    if args.quick:
        cfg = dict(e1=dict(seeds=3), e2=dict(ns=(10, 20, 30), nulls=3),
                   e3=dict(n=30, nulls=4, perms=4), e4=dict(ns=(32, 64), nulls=3),
                   e5=dict(n=30, nulls=4, perms=4))
    else:
        cfg = dict(e1={}, e2={}, e3={}, e4={}, e5={})

    t0 = time.time()
    steps = [
        ("e1_ba_vs_er", ex.ba_vs_er, cfg["e1"]),
        ("e2_zk_growth", ex.zk_growth, cfg["e2"]),
        ("e3_label_dependence", ex.label_dependence, cfg["e3"]),
        ("e4_pi_graphs", ex.pi_graphs, cfg["e4"]),
        ("e5_ordering_stability", ex.ordering_stability, cfg["e5"]),
    ]
    for name, fn, kw in steps:
        t = time.time()
        dump(name, fn(**kw))
        print(f"{name}: {time.time() - t:.1f}s", flush=True)
    dump("meta", {"quick": args.quick, "python": platform.python_version(),
                  "machine": platform.machine(), "seconds": round(time.time() - t0, 1)})


if __name__ == "__main__":
    main()
