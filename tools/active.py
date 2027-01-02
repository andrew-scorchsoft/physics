"""Show what other sessions may be working on right now. Usage: python tools/active.py [days, default 3]

Lists branches with unmerged work, what they touch, and any idea or direction marked active."""
import re, subprocess, sys, time

DAYS = float(sys.argv[1]) if len(sys.argv) > 1 else 3

def git(*a, need=True):
    p = subprocess.run(["git", *a], capture_output=True, text=True)
    if p.returncode and need: raise SystemExit(f"git {' '.join(a)} failed: {p.stderr.strip()}")
    return p.stdout.strip() if not p.returncode else ""

def ago(t):
    h = (time.time() - int(t)) / 3600
    return f"{h * 60:.0f} minutes ago" if h < 1 else f"{h:.0f} hours ago" if h < 48 else f"{h / 24:.0f} days ago"

def marked_active(ref):
    """IDs whose registry entry says status = "active" on this branch."""
    out = git("grep", "-hE", r'^(id|status) = ', ref, "--", "registry/ideas", "registry/problems", "registry/directions.toml", need=False)
    ids, last = set(), None
    for line in out.splitlines():
        k, v = re.match(r'(id|status) = "?([^"]*)', line).groups()
        if k == "id": last = v
        elif v == "active": ids.add(last)
    return ids

def used(ref):
    """Highest number used on this branch for results, predictions, anomalies, claims and directions."""
    out = git("grep", "-hE", r'^id = "[A-Z][0-9]+"', ref, "--", *(f"registry/{n}.toml" for n in ("results", "predictions", "anomalies", "claims", "directions", "finds", "contacts")), "registry/results-archive-*.toml", need=False)
    top = {}
    for k, n in re.findall(r'"([A-Z])(\d+)"', out): top[k] = max(top.get(k, 0), int(n))
    return top

try: git("fetch", "--prune", "--quiet", "origin", "+refs/heads/*:refs/remotes/origin/*")
except SystemExit as e: print(f"WARNING: couldn't refresh, so this may be out of date. {e}\n")

here, main = git("branch", "--show-current"), "origin/main"
on_main = marked_active(main)
print("Marked active on main:", ", ".join(sorted(on_main)) or "nothing")
print("\nLatest on main:")
print("\n".join(f"  {ago(l.split('|', 1)[0])}: {l.split('|', 1)[1]}" for l in git("log", "-5", "--format=%ct|%s", main).splitlines()))

rows = [r.split("|", 1) for r in git("for-each-ref", "--sort=-committerdate", "--format=%(committerdate:unix)|%(refname:short)", "refs/remotes/origin").splitlines()]
live = old = 0; top = used(main)
print(f"\nBranches with unmerged work from the last {DAYS:g} days:")
for t, ref in rows:
    if ref in (main, "origin", "origin/HEAD"): continue
    new = [c[2:] for c in git("cherry", main, ref, need=False).splitlines() if c.startswith("+")]   # ignores commits already on main, even if rebased
    if not new: continue
    if time.time() - int(t) > DAYS * 86400: old += 1; continue
    live += 1
    for k, n in used(ref).items(): top[k] = max(top.get(k, 0), n)
    files = git("diff", "--name-only", f"{main}...{ref}", need=False).splitlines()
    places = sorted({"/".join(f.split("/")[:3]) for f in files})
    print(f"\n  {ref.removeprefix('origin/')}{'  (this branch)' if ref == f'origin/{here}' else ''}: {len(new)} new commits, last one {ago(t)}")
    if marked_active(ref) - on_main: print("    claims:", ", ".join(sorted(marked_active(ref) - on_main)))
    for c in new[-3:][::-1]: print("    commit:", git("log", "-1", "--format=%s", c))
    print("    touches:", ", ".join(places[:8]) + (f" and {len(places) - 8} more" if len(places) > 8 else ""))
if not live: print("  none")

# Where the effort went, so we notice if one narrow line takes over. A commit counts once for each line it touches.
effort, seen = {}, set()
for l in git("log", "--remotes=origin", "--no-merges", f"--since={DAYS * 24:g} hours ago", "--name-only", "--format=tformat:@", "--", "explorations", "papers/*/*/*", need=False).splitlines():
    if l == "@": seen = set(); continue
    parts = l.split("/")
    line = "/".join(parts[1:2] if parts[0] == "explorations" else parts[2:3])
    if len(parts) < 3 or line in seen: continue
    seen.add(line); effort[line] = effort.get(line, 0) + 1
print(f"\nWhere the last {DAYS:g} days of commits went:", ", ".join(f"{k} {n}" for k, n in sorted(effort.items(), key=lambda x: -x[1])[:10]))
print("  Is the balance right? See 'Balancing big questions and small steps' in CLAUDE.md")
print("\nNext free numbers, counting every branch above:", ", ".join(f"{k}{n + 1:02d}" for k, n in sorted(top.items())))
if old: print(f"\n{old} older unmerged branch{'es' if old > 1 else ''} not shown. To see them: python tools/active.py 60")
