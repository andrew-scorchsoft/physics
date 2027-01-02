"""Repo checks: IDs, scores, links, file sizes and private details. Usage: python tools/check.py"""
import re, subprocess, sys, tomllib
from pathlib import Path
from urllib.parse import unquote

import ideas, problems
from registry_io import load

ROOT = Path(__file__).resolve().parents[1]; bad = []
LIMIT = 1_000_000   # bytes. Link to bigger files at their source instead.
files = [f for f in ROOT.rglob("*") if f.is_file() and ".git" not in f.relative_to(ROOT).parts and "__pycache__" not in f.parts]
ids = []; bad += ideas.problems() + problems.problems()
for n in ("papers", "results", "claims", "directions"):
    rows = next(iter(load(n).values())); ids += [r["id"] for r in rows]
    for r in rows:
        for a in ("importance", "tractable", "checkable", "data", "novel", "fit"):
            if n == "directions" and (a in r or "importance" in r) and r.get(a) not in range(1, 6): bad.append(f'{r["id"]}: {a} must be 1 to 5. Score all six or none')
        if n == "results" and (r["status"] == "proved" or "checked" in r) and r.get("checked") not in ("software", "rerun", "blind", "again", "read", "author"): bad.append(f'{r["id"]}: add checked, saying how the proof was checked. RESULTS.md explains the labels')
        if n == "papers" and r["status"] == "current" and not r.get("leaves_open"): bad.append(f'{r["id"]}: add leaves_open, saying what the paper leaves open, and log each question in registry/directions.toml')
        if n == "papers" and r["date"] > "2026-12-28" and not r.get("ai_work"): bad.append(f'{r["id"]}: add ai_work, saying which AI did which parts. The top of registry/papers.toml shows how')
        if n == "papers" and not all(re.match(r"[A-Z][^:]{1,40}: \S", w) for w in r.get("ai_work", [])): bad.append(f'{r["id"]}: each ai_work line must read "Name: which parts it did"')
        for k in ("folder", "exploration", "notes"):
            if k in r and not (ROOT / r[k]).exists(): bad.append(f'{r["id"]}: missing {r[k]}')
bad += [f"duplicate id {i}" for i in set(ids) if ids.count(i) > 1]

# RESULTS.md#rNN is a permanent public index link, even when details are paged.
result_index = (ROOT / "RESULTS.md").read_text(encoding="utf-8")
for row in load("results")["result"]:
    ident = row["id"].lower()
    lo = ((int(ident[1:]) - 1) // 200) * 200 + 1
    page = f"RESULTS-{lo:04d}-{lo + 199:04d}.md"
    if result_index.count(f'<a id="{ident}"></a>') != 1 or f"]({page}#{ident})" not in result_index:
        bad.append(f"{row['id']}: missing or duplicate stable result index anchor/detail link")

table = (ROOT / "explorations/README.md").read_text(encoding="utf-8")
bad += [f"explorations/{d.name}: add a row to explorations/README.md saying what it asks and what it found" for d in sorted((ROOT / "explorations").iterdir()) if d.is_dir() and any(d.rglob("*.md")) and f"]({d.name}" not in table]
import contacts, finds, readiness; bad += contacts.problems() + finds.problems() + readiness.problems()
for f in files:
    rel = f.relative_to(ROOT)
    if f.stat().st_size > LIMIT: bad.append(f"{rel}: over {LIMIT:,} bytes")
    if f.suffix not in {".md", ".py", ".tex", ".txt", ".toml", ".csv", ".json", ".yml", ".cff", ".ini", ".dat"}: continue
    t = f.read_text(errors="replace")
    for m in re.findall(r"(?<![\w.])[\w.+-]+@[\w-]+\.(?:com|org|net|edu|ac\.uk|co\.uk|uk|de)\b", t):
        if m != "andrew.research@lee-ward.com": bad.append(f"{rel}: email address {m}")  # Andrew's public contact address, the only one allowed
    if re.search(r"^(<{7}|>{7}) ", t, re.M): bad.append(f"{rel}: unfinished merge")
    if f.name != "check.py":
        for m in set(re.findall(r"/home/user/|/root/|/tmp/claude", t)): bad.append(f"{rel}: private path {m}")
    if f.suffix == ".md":
        body = re.sub(r"```.*?```", "", t, flags=re.S)
        anchors = set(re.findall(r'<a id="([^"]+)"', t)) | {re.sub(r"[^\w\- ]", "", h.lower()).strip().replace(" ", "-") for h in re.findall(r"^#+ (.+)$", t, re.M)}
        for link in re.findall(r"\]\(([^)\s]+)\)", body):
            if re.match(r"[a-z]+:", link) or link.startswith("../../issues"): continue
            path, _, frag = unquote(link).partition("#"); target = (f.parent / path) if path else f
            if not target.exists(): bad.append(f"{rel}: broken link {link}")
            elif frag and target.suffix == ".md":
                tt = target.read_text(); known = set(re.findall(r'<a id="([^"]+)"', tt)) | {re.sub(r"[^\w\- ]", "", h.lower()).strip().replace(" ", "-") for h in re.findall(r"^#+ (.+)$", tt, re.M)}
                if frag not in known: bad.append(f"{rel}: broken anchor {link}")
if subprocess.run([sys.executable, str(ROOT / "tools/build.py"), "--check"]).returncode: bad.append("generated pages are out of date")
if subprocess.run([sys.executable, str(ROOT / "tools/checks/check_registry_shards.py")]).returncode: bad.append("result registry shard regression failed")
if subprocess.run([sys.executable, str(ROOT / "tools/checks/check_direction_pages.py")]).returncode: bad.append("direction detail pagination regression failed")
print("\n".join(bad) or f"All good: {len(files)} files checked."); sys.exit(bool(bad))
