"""Search for a 0/1 map after splitting every right-hand term into unit copies, then check it exactly.

Coefficients are scaled to whole numbers first. A term of weight w is stored as a level 0..w, so level/w is the
value of a real map for the unsplit inequality. The search is greedy: map the string with fewest outputs left,
then drop every output of every other string that is now too far away. After a dead end the strings that ran out
get more priority, and it starts again. With a symmetry subgroup, whole orbits are mapped at once.
The inner loop is C, compiled on the fly with gcc. `check` doesn't depend on any of this.

Usage: python unit_map.py al be chi [A|C|none] [tries] [out.npz]
A or C means: look for maps symmetric under rotating the a_i or the c_j."""
import ctypes
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from math import lcm
import numpy as np

SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#define PC __builtin_popcount
static uint64_t s; static uint64_t rnd(){s^=s<<13;s^=s>>7;s^=s<<17;return s;}
static inline uint32_t pm(uint32_t c,const uint8_t*p,int B){uint32_t o=0;for(int i=0;i<B;i++)o|=((c>>i)&1u)<<p[i];return o;}
/* val, own: candidate outputs and the orbit each belongs to. repx[r]: string; img[r*G+g] = g(repx[r]);
   yp[g*B+i]: where g sends output bit i; wl: distance table; prio: priorities, raised at a dead end. */
long run(uint32_t*val,uint32_t*own,long n,const int32_t*wl,long R,const uint32_t*repx,const uint32_t*img,long G,
         const uint8_t*yp,int B,uint32_t*out,const uint32_t*py,long np,uint64_t seed,int random_value,
         const int32_t*near,double*prio){
  s=88172645463325252ULL^(seed*0x9E3779B97F4A7C15ULL); for(int i=0;i<9;i++)rnd();
  int32_t*cnt=calloc(R,4); char*done=calloc(R,1); long m=0,k=0;
  for(long i=0;i<n;i++){ long r=own[i]; int ok=1;      /* f(gx) = g f(x) must fit with itself */
    for(long g=0;g<G&&ok;g++) if(PC(val[i]^pm(val[i],yp+g*B,B))>wl[repx[r]^img[r*G+g]]) ok=0;
    if(ok){val[k]=val[i];own[k]=r;k++;} }
  n=k; for(long i=0;i<n;i++)cnt[own[i]]++;
  while(m<R){
    long x=-1,ties=0; int bc=1<<30; double bn=1e300;
    for(long y=0;y<R;y++) if(!done[y]){ int c=cnt[y];
      if(c<=1){ if(c<bc){bc=c;x=y;} continue; }
      if(bc<=1) continue;
      double q=(c+0.02*near[y])/prio[y];
      if(q<bn){bn=q;x=y;bc=c;ties=1;} else if(q==bn){ties++; if(rnd()%ties==0)x=y;} }
    if(bc==0) break;
    uint32_t v=0; int best=1<<30; long t2=0;
    for(long i=0;i<n;i++) if(own[i]==x){ int sc=0;
      if(!random_value) for(long p=0;p<np;p++) sc+=PC(val[i]^py[p]);
      if(sc<best){best=sc;v=val[i];t2=1;} else if(sc==best){t2++; if(rnd()%t2==0)v=val[i];} }
    out[x]=v; done[x]=1; m++;
    uint32_t iv[256]; for(long g=0;g<G;g++) iv[g]=pm(v,yp+g*B,B);
    k=0;
    for(long i=0;i<n;i++){ uint32_t o=own[i]; if(o==x)continue; int ok=1;
      for(long g=0;g<G;g++) if(PC(val[i]^iv[g])>wl[repx[o]^img[x*G+g]]){ok=0;break;}
      if(ok){val[k]=val[i];own[k]=o;k++;} else cnt[o]--; }
    n=k;
  }
  for(long y=0;y<R;y++) if(!done[y]&&cnt[y]==0) prio[y]+=1.0;
  free(cnt);free(done);return m;}
"""


def lib():
    d = tempfile.mkdtemp()
    with open(os.path.join(d, "g.c"), "w") as fh:
        fh.write(SRC)
    subprocess.run(["gcc", "-O3", "-mpopcnt", "-shared", "-fPIC", "-o", d + "/g.so", d + "/g.c"], check=True)
    L = ctypes.CDLL(d + "/g.so")
    L.run.restype = ctypes.c_long
    return L


def popcount(v):
    v = v - ((v >> 1) & 0x55555555)
    v = (v & 0x33333333) + ((v >> 2) & 0x33333333)
    return (((v + (v >> 4)) & 0x0F0F0F0F) * 0x01010101 & 0xFFFFFFFF) >> 24


def scaled(q):
    D = lcm(*[c.denominator for c in q.a + q.b])
    return [int(c * D) for c in q.a], [int(c * D) for c in q.b]


def search(q, tries=20, gens=(), say=False, seed0=0):
    """q: rcm.Ineq; gens: party permutations the map should respect. Returns levels[x][n], or None."""
    a, b = scaled(q)
    st, N = np.cumsum([0] + b), 1 << q.L
    B = int(st[-1])
    assert B <= 31
    wl = np.zeros(N, np.int32)
    for i in range(q.L):
        wl[1 << i:2 << i] = wl[:1 << i] + a[i]
    codes = np.zeros(1, np.int64)
    for n in range(q.R):
        codes = np.concatenate([codes | (((1 << k) - 1) << int(st[n])) for k in range(b[n] + 1)])
    px = [q.x[p] for p in q.parties]
    py = [int(sum(((1 << b[n]) - 1) << int(st[n]) for n in range(q.R) if q.y[p][n])) for p in q.parties]
    dist = [popcount(codes ^ y) for y in py]

    def bits(gy):
        o = np.zeros(B, np.uint8)
        for i, j in enumerate(gy):
            for k in range(b[i]):
                o[st[i] + k] = st[j] + k
        return o

    def perm(gy, c):
        o = np.zeros_like(c)
        for i, j in enumerate(bits(gy)):
            o |= ((c >> i) & 1) << int(j)
        return o
    frep, fvia, freps, _ = q.orbits()
    dom = {}
    for r in freps:
        ok = np.ones(len(codes), bool)
        for u, d in zip(px, dist):
            ok &= d <= wl[int(r) ^ u]
        dom[int(r)] = codes[ok]
        if not ok.any():
            return None
    H = q._group(gens)
    xs = np.arange(N, dtype=np.int64)
    allimg = np.stack([q.act(h[0], xs) for h in H], 1)
    reps = xs[allimg.min(1) == xs]
    img, yp = allimg[reps].astype(np.uint32), np.stack([bits(h[1]) for h in H])
    ds = [perm(q.group[fvia[r]][1], dom[int(frep[r])]).astype(np.uint32) for r in reps]
    val0, own0 = np.concatenate(ds), np.repeat(np.arange(len(reps), dtype=np.uint32), [len(d) for d in ds])
    near = np.min([wl[reps ^ u] for u in px], 0).astype(np.int32)
    rx, pyy, prio = reps.astype(np.uint32), np.array(py, np.uint32), np.ones(len(reps))
    L, P, I = lib(), (lambda z: z.ctypes.data_as(ctypes.c_void_p)), ctypes.c_long
    for t in range(tries):
        val, own, out = val0.copy(), own0.copy(), np.zeros(len(reps), np.uint32)
        m = L.run(P(val), P(own), I(len(val)), P(wl), I(len(reps)), P(rx), P(img), I(len(H)), P(yp), ctypes.c_int(B), P(out),
                  P(pyy), I(len(py)), ctypes.c_uint64(seed0 + t + 1), ctypes.c_int(t % 2), P(near), P(prio))
        if say:
            print("try", t, "outputs", len(val0), "mapped", m, "of", len(reps), flush=True)
        if m == len(reps):
            full = np.zeros(N, np.int64)
            for g, h in enumerate(H):
                full[img[:, g].astype(np.int64)] = perm(h[1], out.astype(np.int64))
            return np.stack([popcount((full >> int(st[n])) & ((1 << b[n]) - 1)) for n in range(q.R)], 1)
    return None


def check(q, lev):
    """Exact, in whole numbers, independent of the search: boundary conditions and every cube edge."""
    a, b = scaled(q)
    lev = np.asarray(lev, np.int64)
    if lev.shape != (1 << q.L, q.R) or lev.min() < 0 or (lev > np.array(b)).any():
        return False
    if any(list(lev[q.x[p]]) != [y * w for y, w in zip(q.y[p], b)] for p in q.parties):
        return False
    xs = np.arange(1 << q.L)
    for k in range(q.L):
        u = xs[(xs >> k) & 1 == 0]
        if np.abs(lev[u] - lev[u | (1 << k)]).sum(1).max() > a[k]:
            return False
    return True


if __name__ == "__main__":
    from rcm import balanced, dihedral
    al, be, chi = int(sys.argv[1]), int(sys.argv[2]), F(sys.argv[3])
    q = balanced(al, be, chi)
    g = {"A": dihedral(q.parties[:al])[:1], "C": dihedral(q.parties[al:al + be])[:1], "none": []}[sys.argv[4] if len(sys.argv) > 4 else "none"]
    lev = search(q, int(sys.argv[5]) if len(sys.argv) > 5 else 20, g, True)
    print((al, be), "chi", chi, "no map found" if lev is None else "map holds on all %d edges: %s" % (q.L << (q.L - 1), check(q, lev)))
    if lev is not None and len(sys.argv) > 6:
        np.savez_compressed(sys.argv[6], levels=lev.astype(np.uint8))
