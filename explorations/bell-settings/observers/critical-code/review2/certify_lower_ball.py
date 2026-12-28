"""Rigorous lower bound for E_k S_k, one square wave of period L per axis (ball-arithmetic version; needs `pip install python-flint`).
Entries in ball arithmetic; trace norm bounded below by tr(M W)/||W|| with W = sign(M) from float eigh,
all floating-point errors bounded a posteriori with gamma_n = n u/(1-n u)."""
import os; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys, time, math
import numpy as np
from flint import arb, ctx
ctx.prec = 120
U = 2.0**-53
gam = lambda n: n*U/(1 - n*U)
PI = arb.pi()

def psi(t):  # integral of Phi: t Phi(t) + phi(t)
    return t*(1 + (t/arb(2).sqrt()).erf())/2 + (-(t*t)/2).exp()/(2*PI).sqrt()

def boxwave(q, L, v):
    """balls for the mean of f_v over cells of width L/q centred at x_j = j L/q (j mod q, centred), f = square wave +1 on |x|<L/4"""
    sig = arb(v).sqrt(); h = arb(L)/q; out = []
    for j in range(q // 2 + 1):           # f is even: f_j = f_{-j}
        x = arb(L)*j/q; tot = arb(0)
        for m in range(-3, 4):
            for a, sg in ((arb(L)/4, 1), (-arb(L)/4, -1)):
                c = x + a - m*arb(L)
                tot += sg*(psi((c + h/2)/sig) - psi((c - h/2)/sig))
        val = -1 + 2*sig*tot/h
        out.append(val.add_error(arb(1e-200)) if False else val)
    full = [out[min(j, q - j)] for j in range(q)]
    return full

_costab = {}
def costab(q):
    if q not in _costab:
        t = [(2*PI*r/q).cos() for r in range(q)]
        mid = np.array([float(x.mid()) for x in t]); err = max(float(abs(x - float(x.mid())).upper()) for x in t)
        _costab[q] = (mid, err)
    return _costab[q]

def lb_sector(L, p, q, v):
    """rigorous lower bound (float, rounded down) of S_k(noise v) at k = p L^2/(2 pi q)"""
    fb = boxwave(q, L, v)
    f = np.array([float(x.mid()) for x in fb]); ef = max(float(abs(x - float(x.mid())).upper()) for x in fb)
    ct, ec = costab(q); j = np.arange(q)
    C = ct[np.outer(j, j) % q]                      # cos(2 pi j m / q), exact table lookup
    c = (C @ f)/q                                   # c_m, circulant first column
    ec_m = (ef + ec + gam(q + 2)*np.abs(f).max()*1.0)  # |c_m error| <= (1/q) sum(...) <= this
    G = c[(j[:, None] - j[None, :]) % q]
    M = G.copy(); M[j, j] += f[(p*j) % q]
    eM = ec_m + ef + 4*U*2                           # entry error bound (|entries| <= 2)
    lam, V = np.linalg.eigh(M)
    W = (V*np.sign(lam)) @ V.T
    W = (W + W.T)/2
    prod = M*W
    T = prod.sum(); absprod = np.abs(prod).sum(); absW = np.abs(W).sum()
    trMW = T - gam(q*q + 3)*absprod*1.01 - eM*absW*1.01
    P = W.T @ W; P[j, j] -= 1
    nPF = math.sqrt((P*P).sum())*1.01; nWF2 = (W*W).sum()*1.01
    beta2 = 1 + nPF + gam(q + 2)*nWF2
    if trMW <= 0: return 0.0, None
    lb = trMW/math.sqrt(beta2)*(1 - 1e-14)
    return 2*lb/q*(1 - 1e-14), dict(est=2*np.abs(lam).sum()/q, beta2m1=beta2 - 1, eM=eM)

if __name__ == "__main__":
    L = 42; u = L*L/2/math.pi
    for (p, q) in ((1, 211), (3, 211), (1, 61)):
        t = time.time(); r = lb_sector(L, p, q, 1.0); print(p, q, round(u*p/q, 4), r, time.time() - t)
