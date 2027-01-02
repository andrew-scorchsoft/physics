"""Find our own work that fits an idea, cheaply. Usage: python tools/related.py grain "rest frame" lattice "top speed"

Prints the closest results, directions, papers, old ideas, open problems and folders, one line each, best first.
Each word matches the start of a word, so "graviton" finds "gravitons". Put phrases in quotes.
Rare words count for more. Run it twice with different words: the same idea often has another name here."""
import math, pathlib, re, signal, sys, tomllib
from registry_io import load

ROOT = pathlib.Path(__file__).resolve().parent.parent
SHOW = {"result": 8, "direction": 5, "paper": 3, "old idea": 5, "open problem": 4, "folder": 4}   # lines per kind

def items():
    """(kind, id, status, headline, everything searchable)"""
    reg = ROOT / "registry"
    def rows(path):
        for v in tomllib.loads(path.read_text(encoding="utf-8")).values():
            if isinstance(v, list): yield from (r for r in v if isinstance(r, dict))
    def words(r, *keys): return " ".join(str(r.get(k, "")) for k in keys)
    for r in load("results")["result"]:
        yield "result", r["id"], r["status"], r["claim"], words(r, "claim", "why", "weak", "exploration")
    for r in rows(reg / "directions.toml"):
        yield "direction", r["id"], r.get("status", ""), r["title"], words(r, "title", "question", "why", "spark", "outcome", "verdict")
    for r in rows(reg / "papers.toml"):
        if "id" in r: yield "paper", r["id"], r.get("status", ""), r.get("title", ""), " ".join(str(v) for v in r.values())
    for p in sorted((reg / "ideas").glob("*.toml")):
        for r in rows(p):
            if "id" in r and "claim" in r: yield "old idea", r["id"], r.get("status", "not started"), r["title"], words(r, "title", "claim", "why", "outcome", "verdict")
    for p in sorted((reg / "problems").glob("*.toml")):
        for r in rows(p):
            if "id" in r and "title" in r: yield "open problem", r["id"], r.get("status", ""), r["title"], words(r, "title", "question", "quote")
    for line in (ROOT / "explorations/README.md").read_text(encoding="utf-8").splitlines():
        m = re.match(r"\| \[([^\]]+)\]\(([^)]+)\) \|(.*)", line)
        if m: yield "folder", "explorations/" + m[2], "", re.sub(r"\]\([^)]*\)", "]", m[3]).strip(" |"), line

def main(terms):
    if not terms: raise SystemExit(__doc__)
    pats = [re.compile(r"\b" + r"[\s-]+".join(map(re.escape, t.split())), re.I) for t in terms]
    every = list(items())
    hits = [[bool(p.search(text)) for p in pats] for *_, text in every]
    rare = [math.log((len(every) + 1) / (sum(h[i] for h in hits) + 1)) for i in range(len(pats))]
    best = {}
    for it, h in zip(every, hits):
        score = sum(w * (2 if p.search(it[3]) else 1) for w, p, x in zip(rare, pats, h) if x)   # the headline counts double
        if score: best.setdefault(it[0], []).append((score, it))
    for kind, n in SHOW.items():
        got = sorted(best.get(kind, []), key=lambda x: -x[0])
        if got: print(f"\n{kind} ({min(n, len(got))} of {len(got)} matches)")
        for _, (_, id, status, head, _) in got[:n]:
            print(f"  {id} [{status}] {head[:150]}{'...' if len(head) > 150 else ''}" if status else f"  {id}: {head[:150]}")
    for t, h in zip(terms, zip(*hits)):
        if not any(h): print(f"\nNothing matches '{t}'. Try another name for it.")

if __name__ == "__main__":
    if hasattr(signal, "SIGPIPE"): signal.signal(signal.SIGPIPE, signal.SIG_DFL)   # so piping into head is quiet
    main(sys.argv[1:])
