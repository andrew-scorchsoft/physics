"""Make batches for the agents that look for later answers.

Usage: python batch_check.py LATER.jsonl OUT_DIR AREA [AREA ...]"""
import json, sys, tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
later = {(r := json.loads(l))["paper"]: r for l in open(sys.argv[1])}
for a in sys.argv[3:]:
    P = tomllib.loads((ROOT / f"registry/problems/{a}.toml").read_text())["problem"]; shown = set()
    with open(f"{sys.argv[2]}/{a}.txt", "w") as f:
        for p in sorted(P, key=lambda p: p["paper"]):
            r = later.get(p["paper"], dict(total=None, citing=[]))
            f.write(f'\n{p["id"]} | from {p["paper"]} ({p["year"]}) | {p["title"]}\n  Question: {p["question"]}\n  Settled by: {p["settled_by"]}\n')
            if p["paper"] not in shown: f.write(f'  Papers citing {p["paper"]} ({r["total"]} in all): ' + "; ".join(r["citing"]) + "\n")
            shown.add(p["paper"])
    print(a, len(P), "problems,", Path(f"{sys.argv[2]}/{a}.txt").stat().st_size // 4, "tokens or so")
