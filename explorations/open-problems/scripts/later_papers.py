"""For each picked problem, list the later papers that cite its source, so an agent can look for an answer.

Usage: python later_papers.py PICKS_DIR OUT.jsonl"""
import json, sys, time, urllib.parse, urllib.request
from pathlib import Path

def ask(q, size, sort):
    u = "https://inspirehep.net/api/literature?" + urllib.parse.urlencode(dict(q=q, size=size, sort=sort, fields="titles.title,arxiv_eprints.value,earliest_date,citation_count"))
    for wait in (1, 4):
        try: return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-urllib"}), timeout=20))["hits"]
        except Exception: time.sleep(wait)
    return None

if __name__ == "__main__":
    out = Path(sys.argv[2]); have = {json.loads(l)["paper"] for l in out.read_text().splitlines()} if out.exists() else set()
    want = sorted({json.loads(l)["hit"].rsplit("#", 1)[0] for f in Path(sys.argv[1]).glob("*.jsonl") for l in f.read_text().splitlines() if l.strip()} - have)
    with out.open("a") as f:
        for a in want:
            row = dict(paper=a, total=None, citing=[])
            for sort, n in (("mostrecent", 25), ("mostcited", 15)):
                h = ask(f"refersto:arxiv:{a}", n, sort)
                if h is None: continue
                row["total"] = h["total"]
                for x in h["hits"]:
                    m = x["metadata"]; t = (m.get("arxiv_eprints") or [{"value": ""}])[0]["value"] + " " + m.get("earliest_date", "")[:4] + " " + m["titles"][0]["title"][:130]
                    if t not in row["citing"]: row["citing"].append(t)
                if h["total"] <= 25: break
            f.write(json.dumps(row, ensure_ascii=False) + "\n"); f.flush(); time.sleep(0.35)
    print(len(want), "looked up")
