#!/usr/bin/env python3
"""Referee's test of the undeformed k=2 integral (4.22), using the comment's matrix model and sampler (quick_mc.py)
but (i) other seeds, (ii) an optional wider start in the separations a, to look for weight at large distance, and
(iii) the photon factors: SWY (4.20) says inserting (sum_c (Tr W^c)^2)^p multiplies Z by 24k (p=1) and 960k^2 (p=2), C=1.
Run: python3 ref_mc_photons.py seed N T wide threads   (from any folder)"""
import sys, os, math, time
here = os.path.dirname(os.path.abspath(__file__)); seed, N, T = map(int, sys.argv[1:4]); wide = float(sys.argv[4]); thr = sys.argv[5]
sys.argv = ['quick_mc.py', '1', '8', '2', '1', '1', thr]      # imports the sampler; its own tiny k=1 run is ignored
sys.path.insert(0, os.path.join(here, '..')); sys.dont_write_bytecode = True
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): import quick_mc as q
import torch
k = 2; s2 = q.var(k); s2[:12] *= wide; t = time.time()
lw, ph, acc, B, m = q.run(k, N, T, 5, seed, s2); a, chi, w = m.split(B)
from mm import tau
W2 = (torch.einsum('xai,cab,xbi->xc', w.conj(), tau, w).real**2).sum(1); r = (a**2).sum((1, 2)).sqrt()
f = (lw-q.ref(k)).exp()*ph.real
st = lambda v: f'{v.mean():.3f}+-{v.std()/math.sqrt(N):.3f}'
print(f'seed {seed} N {N} T {T} start width^2 x{wide}: X_2 = {st(f)}; with 2 photon factors {st(f*W2/(24*k))}; with 4 {st(f*W2**2/(960*k*k))}; '
      f'part from |a|>2: {st(f*(r>2))}, |a|>3: {st(f*(r>3))}; largest |a| {r.max():.1f}; ESS {f.sum()**2/(f**2).sum():.0f}; acc {acc:.2f}; {time.time()-t:.0f}s', flush=True)
