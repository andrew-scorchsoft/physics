"""Make batches for the agents that look for later answers. Takes only problems nobody has checked yet, and keeps an area together where it can.

Usage: python batch_check.py LATER.jsonl OUT_DIR HOW_MANY_BATCHES PREFIX [AREA ...]"""
import json, sys, tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
later = {(r := json.loads(l))["paper"]: r for l in open(sys.argv[1])}
given = {l.split(" |")[0] for f in Path(sys.argv[2]).glob("*.txt") for l in f.read_text().splitlines() if l.startswith("Q")}   # already in another batch
n, prefix, areas = int(sys.argv[3]), sys.argv[4], sys.argv[5:]; todo = []
for f in sorted((ROOT / "registry/problems").glob("*.toml")):
    if areas and f.stem not in areas: continue
    todo += [(f.stem, p) for p in sorted(tomllib.loads(f.read_text())["problem"], key=lambda p: p["paper"]) if p["looked"] == "not yet" and p["id"] not in given and p["paper"] in later]
size = -(-len(todo) // n)
for k in range(n):
    shown, out = set(), Path(sys.argv[2]) / f"{prefix}{k + 1}.txt"
    with out.open("w") as f:
        for a, p in todo[k * size:(k + 1) * size]:
            r = later[p["paper"]]
            f.write(f'\n{p["id"]} | {a} | from {p["paper"]} ({p["year"]}) | {p["title"]}\n  Question: {p["question"]}\n  Settled by: {p["settled_by"]}\n')
            if p["paper"] not in shown: f.write(f'  Papers citing {p["paper"]} ({r["total"]} in all): ' + "; ".join(c[:105] for c in r["citing"][:32]) + "\n")
            shown.add(p["paper"])
    print(out.name, len(todo[k * size:(k + 1) * size]), "problems,", out.stat().st_size // 4, "tokens or so")
