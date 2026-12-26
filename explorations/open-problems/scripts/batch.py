"""Turn extracted sentences into reading batches for the agents that pick problems.

Usage: python batch.py HITS.jsonl OUT_DIR AREA [AREA ...]"""
import json, os, sys

hits, out, areas = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(out, exist_ok=True)
for a in areas:
    with open(f"{out}/{a}.txt", "w") as f:
        for l in open(hits):
            p = json.loads(l)
            if p["area"] != a or not p["hits"]: continue
            f.write(f'\n=== {p["arxiv"]} | {p["year"]} | {p["first"]} | {p["cites"]} citations | {p["title"][:140]}\n')
            for k, h in enumerate(p["hits"][:25]):
                f.write(f'[{p["arxiv"]}#{k}] ({h["where"][:50]}) ...{h["before"][-160:]} <<{h["quote"][:520]}>> {h["after"][:160]}...\n')
    print(a, os.path.getsize(f"{out}/{a}.txt") // 4, "tokens or so")
