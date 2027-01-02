"""All cells of the disk feeding gamma c c* mubar W, and the disks feeding its partner rows.

A cell is a planar tree: one vertex carries the closed insertion Lam (if any) and k>=1 open legs, all others are open
vertices with >=3 legs.  Vertex moduli: k-1 with Lam, m-3 without; each propagator adds 1.  Pictures: NS open -1, R open
-1/2, Lam = cJ x Ybar-type -3/2; each vertex must total -2, each Ramond propagator carries one X0.
"""
from fractions import Fraction as Q
from itertools import permutations
from collections import Counter
R_, NS = 'R', 'NS'
class Leg:
    def __init__(s, name, sector, ends): s.name, s.sector, s.ends = name, sector, ends
def words(legs):
    """cyclic orders compatible with Chan-Paton ends, first leg fixed"""
    out = []
    for p in permutations(legs[1:]):
        w = (legs[0],) + p
        if all(w[i].ends[1] == w[(i + 1) % len(w)].ends[0] for i in range(len(w))): out.append(w)
    return out
def compositions(seq):
    """ordered splittings of a sequence into consecutive nonempty blocks"""
    if not seq: yield []; return
    for i in range(1, len(seq) + 1):
        for rest in compositions(seq[i:]): yield [seq[:i]] + rest
def sector(block): return R_ if sum(l.sector == R_ for l in block) % 2 else NS
def subtrees(block):
    """trees with one root leg and the legs of block in order; returns list of (dim, vertex PCOs, R props, description)"""
    if len(block) == 1: return [(0, 0, 0, block[0].name)]
    out = []
    for comp in compositions(block):
        if len(comp) < 2: continue
        m = len(comp) + 1; secs = [sector(b) for b in comp] + [sector(block)]
        pco = -2 - sum(Q(-1, 2) if s == R_ else Q(-1) for s in secs); acc = [(m - 3, pco, 0, [])]
        for b in comp:
            new = []
            for d, pc, r, ds in acc:
                for d2, p2, r2, n2 in subtrees(b):
                    prop = len(b) > 1
                    new.append((d + d2 + prop, pc + p2, r + r2 + (prop and sector(b) == R_), ds + [n2]))
            acc = new
        out += [(d, pc, r, "(" + " ".join(ds) + ")") for d, pc, r, ds in acc]
    return out
def cells_lam(word):
    """cells with one closed Lam; the Lam vertex splits the cyclic word into k blocks"""
    n = len(word); out = []; seen = set()
    for st in range(n):
        seq = word[st:] + word[:st]
        for comp in compositions(seq):
            # canonical: the block containing word[0] is listed first
            if not any(l is word[0] for l in comp[0]): continue
            key = tuple(tuple(l.name for l in b) for b in comp)
            if key in seen: continue
            seen.add(key); k = len(comp); secs = [sector(b) for b in comp]
            if k == 1: secs = [sector(comp[0])]            # node sector is the Ramond one: Lam is a spacetime fermion
            pco = -2 + Q(3, 2) - sum(Q(-1, 2) if s == R_ else Q(-1) for s in secs); acc = [(k - 1, pco, 0, [])]
            for b in comp:
                new = []
                for d, pc, r, ds in acc:
                    for d2, p2, r2, n2 in subtrees(b):
                        prop = len(b) > 1
                        new.append((d + d2 + prop, pc + p2, r + r2 + (prop and sector(b) == R_), ds + [n2]))
                acc = new
            out += [(k, comp, d, pc, r, "[Lam; " + " | ".join(ds) + "]") for d, pc, r, ds in acc]
    return out
def cells_open(word):
    """planar trees of an open disk: root at word[0]"""
    return [x for x in subtrees(word[1:])] if len(word) > 3 else [(0, 0, 0, "cubic")]
# ends: (left brane, right brane); consecutive right = left
D_, T_ = 'D', '3'
W = Leg('W', NS, (D_, T_)); Wb = Leg('Wb', NS, (T_, D_)); mub = Leg('mub', R_, (T_, D_)); mu = Leg('mu', R_, (D_, T_))
Y = Leg('Y', NS, (D_, D_)); Ds = Leg('D*', NS, (D_, D_)); Wst = Leg('W*', NS, (T_, D_)); lst = Leg('la*', R_, (D_, D_)); F_ = Leg('F', NS, (T_, T_)); W2 = Leg("W'", NS, (D_, T_))
mst = Leg('mu*', R_, (T_, D_))
row = [W, mub, Y, Ds]; ws = words(row)
print("row gamma c c* mubar W: cyclic words", [[l.name for l in w] for w in ws]); assert len(ws) == 2
tot = Counter()
for w in ws:
    cs = cells_lam(w); assert all(d == 3 and pc + r == 3 for _, _, d, pc, r, _ in cs)
    cat = Counter()
    for k, comp, d, pc, r, s in cs:
        bl = [tuple(l.name for l in b) for b in comp]; single = [b[0] for b in bl if len(b) == 1]
        if k == 4: c = "elementary [Lam; W mub Y D*], 3 moduli, 3 PCO"
        elif k == 1:
            # root vertex of the single block: is W or mub alone next to the node?
            c = "pure [Lam;B_R] x lower five-open trees"
        elif k == 2: c = f"upper [Lam,{single[0]};B] x lower four-open" if single else "upper [Lam;B1,B2] x two cubics"
        else: c = "upper [Lam,a,b;B] x one cubic"
        cat[c] += 1
    print("  word", "-".join(l.name for l in w), len(cs), "cells of top dimension"); 
    for c, m in sorted(cat.items()): print(f"     {m:3d}  {c}")
    tot += cat
    # D503's J_eff also contains the pure [Lam;B_R] sewn to the cubic (node, W) on either side of W
    jeff = [s for k, comp, d, pc, r, s in cs if k == 1]
    def root_has(s, x):
        # top-level items of the single subtree
        t = s[len("[Lam; ("):-2]; items = []; dep = 0; cur = ""
        for ch in t:
            if ch == '(' : dep += 1
            if ch == ')' : dep -= 1
            if ch == ' ' and dep == 0: items.append(cur); cur = ""
            else: cur += ch
        items.append(cur); return len(items) == 2 and x in items
    n6 = sum(root_has(s, 'W') for s in jeff); print("       of the pure uppers, sewn first to a cubic with W (the other half of D503's J_eff):", n6)
    assert len(cs) == 63 and cat["upper [Lam,W;B] x lower four-open"] == 3 and n6 == 6
    assert cat["pure [Lam;B_R] x lower five-open trees"] == 44
    for k, comp, d, pc, r, s in cs:
        if k <= 2 and "W |" in s or "| W]" in s:
            if k == 2: print("       D531 type:", s, f" vertex PCO {pc}, X0 {r}")
print("partner rows:")
def summary(name, legs, lam, ident=1):
    ws = words(legs); n = len(legs); dim = (n - 1 if lam == 1 else n - 3 if lam == 0 else 2 * lam + n - 3)
    pic = -Q(3, 2) * lam - sum(Q(1, 2) if l.sector == R_ else Q(1) for l in legs); pco = -2 - pic
    if lam <= 1:
        cs = [cells_lam(w) if lam else cells_open(w) for w in ws]; nc = [len(c) for c in cs]
        for c in cs:
            for x in c:
                d, pc, r = (x[2], x[3], x[4]) if lam else x[:3]; assert d == dim and pc + r == pco, (name, x)
    else: nc = ["-"]
    print(f"  {name:28s} opens {n}, Lam {lam}, words {len(ws)//ident}, moduli {dim}, PCO {pco}, cells per word {nc[0]}"); return len(ws) // ident, dim, pco
assert summary("gamma c c* mubar W", row, 1) == (2, 3, 3)
assert summary("w* c w w wbar  (X)", [Wst, W, Wb, W2, Y], 0, 2) == (2, 2, 3)
assert summary("w* F c w  (F row)", [Wst, W, F_, Y], 0) == (1, 1, 2)
assert summary("la* w* c w gamma  (L)", [Wst, W, lst, Y], 1) == (2, 3, 3)
assert summary("la* mu* c mu gamma", [mst, mu, lst, Y], 1) == (2, 3, 2)
chi_s = Leg('X*', NS, (D_, D_))
assert summary("X* c* c gamma gamma  (H)", [chi_s, Ds, Y], 2) == (2, 4, 4)
print("PASS")
