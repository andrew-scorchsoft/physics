#!/usr/bin/env python3
"""Amplitudes on the cylinder with every theta and lambda on its own closed line. bare = photon 1 undressed; one/four/tt = photon 1 (or both) dressed by theta, with one or four theta on the D(-1) edge."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cyl_engine import *
import cyl_engine
cyl_engine.ghost.__defaults__ = (4, .004)
from math import factorial

P4 = (0, 1, 2, 3); AMP = .9
L8 = [(0, 1), (1, 1), (2, 1), (3, 1), (0, -1), (1, -1), (2, -1), (3, -1)]
TH = [(0, 1), (1, 1), (2, 1), (3, 1), (1, -1)]
KT = 1.3; k1one = V((0, -1, KT))


def cm(terms): return [(c*eps(E8(c=1), q), q+E8(c=1), i, t) for c, q, i, t in terms]
GA1 = cm(lam(0, -1)); GA3 = lam(1, 1); K1 = -np.exp(.25j*np.pi)


def raiseK(terms, k):
    out = raiseR(terms)
    for c, q, ins, _ in terms:
        for i, s in PS:
            x = k[i, 0 if s > 0 else 1]; p = psi(i, s, 1)
            if abs(x) > 1e-13: assert abs(dot(p, q)-1) < 1e-9; out.append((c*PX*(-1j*AL)*x*eps(p, q), p+q, ins, ''))
    return out


def gl(a, b, n): x, w = np.polynomial.legendre.leggauss(n); return (a+b)/2+(b-a)/2*x, (b-a)/2*w
def nodes(segs): L = [gl(*s) for s in segs]; return np.concatenate([a for a, _ in L]), np.concatenate([b for _, b in L])
def parity(p): return (-1)**sum(p[j] > p[i] for i in range(len(p)) for j in range(i))


GEN = {(7, 16001): 6885, (8, 16001): 13445, (9, 16001): 12224, (8, 64007): 51524, (9, 64007): 532}
def lattice(n, N, rng):
    """randomly shifted rank-1 (Korobov) lattice"""
    a = GEN.get((n, N)) or {1009: 76, 2003: 286, 4001: 722, 8009: 1206, 16001: 2833, 32003: 6229, 64007: 12543}[N]
    return (np.outer(np.arange(N), np.array([pow(a, j, N) for j in range(n)]))/N+rng.random(n)) % 1


def place(n, first, inn=.4, E=1.2):
    w = np.array([E]+[inn if (i+first) % 2 == 0 else 1. for i in range(n-1)]+[E]); return np.cumsum(w/w.sum())[:-1]


def amp(X, hs, order, N, seed, V1, k1=None, photon2=None, S=2., first=0, pics=None, pos=None, chi=None, sector=None):
    """closed-trace amplitude: order = [('t',i) or ('l',i)], integrated over all line times (and photon 2); one value for each h in hs"""
    n = len(order); T = X/2/np.pi; rng = np.random.default_rng(seed); two = photon2 is not None
    pics = pics or ''.join('-+'[(i+first) % 2] for i in range(n)); pos = place(n, first) if pos is None else pos
    x = lattice(n+two, N, rng); z1 = np.asarray(0j); k1 = k1of(S) if k1 is None else k1; w = np.full(N, 1/N)
    if two: v = x[:, 0]; y = 1j*T*v*v*(3-2*v); w = w*6*v*(1-v)*T; tb = (y+1j*T)/2+.031
    else: tb = np.asarray(.5j*T+.03)
    ops = [(B, tb), (V1, z1)]+([(photon2, y)] if two else [])
    for (c, j), p, q, t in zip(order, pics, pos, x.T[two:]):
        u = lam(*L8[j]) if c == 'l' else theta(*TH[j]); ops.append((raiseR(u) if p == '+' else u, q+1j*T*t))
    geo = ({}, {}, {}); out = []; nt = sum(c == 't' for c, _ in order)
    for h in hs:
        cy = Cyl(X, h, [(k1, z1)]+([(k2, y)] if two else []), chi=chi_of(h) if chi is None else chi)
        f = corr(cy, ops, .123+.05j, per=True, geo=geo)
        out.append(sum(s*np.sum(g*w) for s, g, c in zip(cy.sg, f, CH) if sector is None or c[1] == sector))
    return np.array(out)*parity([j+10*(c == 'l') for c, j in order])*(2*T)**n/(2*np.pi)**nt


ls = lambda lo: [('l', i) for i in lo]
V2 = lambda a=0.: ph0(V((1, -1, 1.), (0, 1, a)), k2)
def lr(th_, mid):
    o = [mid]
    for t in th_: o = [q for m in o for q in ([t]+m, m+[t])]
    return o


def bottom1(X, hs, lo, N, seed=1, **k): return amp(X, hs, ls(lo), N, seed, ph0(B1, k1one, 1), k1one, **k)
def top1(X, hs, lo, N, seed=1, **k): return np.mean([amp(X, hs, o, N, seed, ph0(T1, k1one, 1), k1one, **k) for o in lr([('t', i) for i in range(4)], ls(lo))], axis=0)/(-1j*KT**2)
def bottom2(X, hs, lo, N, seed=1, S=2., a=0., **k): return amp(X, hs, ls(lo), N, seed, ph0(B1, k1of(S), 1), photon2=V2(a), S=S, **k)
def one2(X, hs, lo, N, seed=1, S=2., a=0., **k): return np.mean([amp(X, hs, o, N, seed, GA1, photon2=V2(a), S=S, first=1, **k) for o in lr([('t', 0)], ls(lo))], axis=0)/K1
def four2(X, hs, lo, N, seed=1, S=2., a=0., **k): return np.mean([amp(X, hs, o, N, seed, ph0(T1, k1of(S), 1), photon2=V2(a), S=S, **k) for o in lr([('t', i) for i in range(4)], ls(lo))], axis=0)/(-1j*(S/(AL*KB))**2)
def tt2(X, hs, lo, N, seed=1, S=2., **k): return np.mean([amp(X, hs, o, N, seed, GA1, photon2=raiseK(GA3, k2), S=S, **k) for o in lr([('t', 0), ('t', 4)], ls(lo))], axis=0)/(-1j)


def sym(minus): return [tuple(q[1] for q in o) for o in lr(ls(minus), ls(P4))]

ORA = (4, 5, 0, 1, 2, 3, 6, 7); ORB = P4+(4, 5, 6, 7)
