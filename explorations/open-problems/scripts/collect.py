"""Check the picked problems against the authors' own sentences and write registry/problems/*.toml.

Usage: python collect.py HITS.jsonl PICKS_DIR [CHECKED_DIR [SCORES.json]]
CHECKED_DIR holds what the agents who looked for later answers found, one JSON object per line, matched by id.
Each pick names a sentence by its paper and number, and gives a run of words from it. If those words aren't in the paper, the pick is refused."""
import json, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
AREAS = {"quantum-gravity": "Quantum gravity", "strings": "String theory and supergravity", "holography": "Holography", "black-holes": "Black holes", "gravity-quantum-tests": "Is gravity quantum?", "unification": "Unifying the forces",
         "standard-model": "Gaps in the Standard Model", "amplitudes": "Particle scattering and its rules", "field-theory": "Quantum field theory", "dark-matter": "Dark matter", "dark-energy": "Dark energy and modified gravity", "early-universe": "The early universe",
         "gravitational-waves": "Gravitational waves and dense stars", "quantum-foundations": "Foundations of quantum theory", "quantum-information": "Quantum information and physics", "mathematical-physics": "Mathematical physics", "nuclear-particle-anomalies": "Particle and nuclear puzzles"}
norm = lambda s: re.sub(r"\W+", " ", re.sub(r"\\[a-zA-Z]+", " ", s)).lower().split()
tidy = lambda s: re.sub(r"\\(?:ac|acp|acs|gls|glspl|mbox|textrm|textsc|underline)\{([^{}]*)\}", r"\1", s).replace("\\&", "&").replace("``", "'").replace("''", "'").strip()   # drops typesetting codes, never words
q = lambda s: json.dumps(s, ensure_ascii=False)

papers = {(p := json.loads(l))["arxiv"]: p for l in open(sys.argv[1])}
old, work = {}, {}   # work: notes on what we did, kept when the files are rebuilt
for f in (ROOT / "registry/problems").glob("*.toml"):
    import tomllib
    for p in tomllib.loads(f.read_text()).get("problem", []): old[(p["paper"], p["title"])] = p["id"]; work[p["id"]] = {k: p[k] for k in ("status", "outcome", "verdict") if k in p}
n = max([int(i[1:]) for i in old.values()] + [0]); refused, rows, seen = [], [], set()
for f in sorted(Path(sys.argv[2]).glob("*.jsonl")):
    for l in f.read_text().splitlines():
        if not l.strip(): continue
        d = json.loads(l); a, k = d["hit"].rsplit("#", 1); p = papers.get(a)
        if not p or int(k) >= len(p["hits"]): refused.append((d["hit"], "no such sentence")); continue
        h = p["hits"][int(k)]; have, want = " ".join(norm(h["quote"])), " ".join(norm(d["quote"]))
        if want not in have or len(want.split()) < 5: refused.append((d["hit"], "words not in the paper")); continue
        c = " ".join(norm(d.get("context", "")))
        if c and c not in " ".join(norm(h["before"])) and c not in " ".join(norm(h["after"])): refused.append((d["hit"], "context not in the paper")); continue
        if len(d["quote"].split()) > 45: refused.append((d["hit"], "quote too long")); continue
        if d["area"] not in AREAS: refused.append((d["hit"], "unknown area")); continue
        if (a, d["title"]) in seen: continue
        seen.add((a, d["title"])); i = old.get((a, d["title"]))
        if not i: n += 1; i = f"Q{n:04d}"
        rows.append(dict(id=i, title=d["title"], question=d["question"], quote=tidy(d["quote"]), paper=a, where=h["where"][:80] if len(re.findall(r"[A-Za-z]{3,}", h["where"])) else "text", year=int(p["year"] or 0), cites=p["cites"], settled_by=d["settled_by"], also=[x for x in d.get("also", []) if x != a], state=d.get("state", "unclear"), state_note=d.get("state_note", "Later papers not checked yet."), looked=d.get("looked", "not yet"), area=d["area"], **({"context" if c in " ".join(norm(h["before"])) else "context_after": tidy(d["context"])} if c else {})))
found = {(d := json.loads(l))["id"]: d for f in sorted(Path(sys.argv[3]).glob("*.jsonl")) for l in f.read_text().splitlines() if l.strip()} if len(sys.argv) > 3 else {}
for r in rows:
    if r["id"] in found:
        d = found[r["id"]]; r.update(state=d["state"], state_note=d["state_note"], looked=d.get("looked", "2026-12-26"), latest=d.get("latest", []))
        if d.get("flag"): r["flag"] = d["flag"]
marks = json.load(open(sys.argv[4])) if len(sys.argv) > 4 else {}   # id -> scores, score_note, scorers, race
for r in rows: r.update(marks.get(r["id"], {})); r.update(work.get(r["id"], {}))
for a, name in AREAS.items():
    g = sorted((r for r in rows if r["area"] == a), key=lambda r: r["id"])
    if g: (ROOT / f"registry/problems/{a}.toml").write_text(f"[area]\nname = {q(name)}\n" + "".join("\n[[problem]]\n" + "".join(f"{k} = {q(v)}\n" for k, v in r.items() if k != "area") for r in g))
print(len(rows), "kept,", len(refused), "refused"); [print("  ", *r) for r in refused[:40]]
