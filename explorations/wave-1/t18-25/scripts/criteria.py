"""Published stability criteria (transcribed) and direct minimisation of the quartic
potentials. Each model has: names of couplings, a sampler, `crit` (the published yes/no) and
`red(l, Y)` which evaluates V4/(total field strength)^2 for many field directions Y in [0,1]^k."""
import numpy as np
from math import sqrt
pi = np.pi
sq = lambda x: sqrt(x) if x >= 0 else float('nan')

def cop3(A, eps=0.0):
    """Copositivity of a symmetric 3x3 matrix (Hadeler; Chang and Sederberg)."""
    a, b, c = A[0][0], A[1][1], A[2][2]
    if min(a, b, c) < 0: return False
    p, q, r = A[0][1] + sqrt(a*b), A[0][2] + sqrt(a*c), A[1][2] + sqrt(b*c)
    if min(p, q, r) < 0: return False
    return sqrt(a*b*c) + A[0][1]*sqrt(c) + A[0][2]*sqrt(b) + A[1][2]*sqrt(a) + sqrt(2*p*q*r) >= 0

def simplex(u, v):          # two uniform numbers -> point on a+b+c=1, edges included
    s = np.sqrt(u); return 1 - s, s*(1 - v), s*v

# ---- 1. CP-conserving 2HDM, 2203.11462 Theorem 1 -------------------------------------------
def crit_2hdm(l):
    L1, L2, L3, L4, L5, L6, L7 = l
    if L1 <= 0 or L2 <= 0: return False
    s = sqrt(L1*L2); T = L3 + L4 + L5
    if L6 == 0 and L7 == 0: return L3 + 2*s >= 0 and L3 + L4 - abs(L5) + 2*s >= 0
    D = 4*(12*L1*L2 - 12*L6*L7 + T**2)**3 - (72*L1*L2*T + 36*L6*L7*T - 2*T**3 - 108*L1*L7**2 - 108*L6**2*L2)**2
    if not (D >= 0 and L3 + 2*s >= 0 and L3 + L4 - L5 + 2*s >= 0): return False
    if L1*L2*T + 2*L1*L2*s < 0: return False
    if abs(L6*sqrt(L2) - L7*sqrt(L1)) > 2*sqrt(L1*L2*T + 2*L1*L2*s): return False
    if -2*s <= T <= 6*s: return True
    return T > 6*s and abs(L6*sqrt(L2) + L7*sqrt(L1)) <= 2*sqrt(L1*L2*T - 2*L1*L2*s)
def red_2hdm(l, Y):
    L1, L2, L3, L4, L5, L6, L7 = l
    a = Y[0]; b = 1 - a; rho = Y[1]; c = np.cos(pi*Y[2]); r = np.sqrt(a*b)*rho
    return L1*a*a + L2*b*b + L3*a*b + L4*r*r + L5*r*r*(2*c*c - 1) + 2*(L6*a + L7*b)*r*c

# ---- Gram models: N=3 fields in the fundamental. V = sum lam_i r_i^2 + lam_ij r_i r_j + zeta_ij r_i r_j g_ij
def red_gram(l, Y, dim):
    l1, l2, l3, l12, l13, l23, z12, z13, z23 = l
    r1, r2, r3 = simplex(Y[0], Y[1])
    a2, a3 = pi*Y[2], pi*Y[3]
    b3 = pi*(Y[4] - .5) if dim >= 3 else pi/2*np.ones_like(a2)
    d = 2*pi*Y[5]
    g12, g13 = np.cos(a2)**2, np.cos(a3)**2
    x = np.sin(a2)*np.sin(a3)*np.sin(b3); y = np.cos(a2)*np.cos(a3)
    g23 = x*x + y*y + 2*x*y*np.cos(d)
    return (l1*r1*r1 + l2*r2*r2 + l3*r3*r3 + (l12 + z12*g12)*r1*r2 + (l13 + z13*g13)*r1*r3
            + (l23 + z23*g23)*r2*r3)
def gram_mats(l):
    """V_R (all parallel) and zeta' = -zeta, as in 2001.08550 and 1907.01963."""
    l1, l2, l3, l12, l13, l23, z12, z13, z23 = l
    q = lambda a, b, c: [[l1, a/2, b/2], [a/2, l2, c/2], [b/2, c/2, l3]]
    return q, (l12 + z12, l13 + z13, l23 + z23), (-z12, -z13, -z23)
def nontriv(l):
    q, (p, s, t), (a, b, c) = gram_mats(l)          # a=z'12, b=z'13, c=z'23
    v = np.array([1/c, 1/b, 1/a]); A = np.array(q(p, s, t)) + a*b*c/4*np.outer(v, v)
    R = np.diag([abs(c), abs(b), abs(a)]) @ np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    return (R.T @ A @ R).tolist()
def crit_331(l, four=True):
    # M[0] is the matrix for aligned fields. The paper's last sentence names only the other matrices, but it
    # demands M[0] earlier, so we assume it is always meant. Read literally, the list fails on an open region.
    q, (p, s, t), (a, b, c) = gram_mats(l)
    M = [q(p, s, t), q(p + a, s, t + c), q(p, s + b, t + c), q(p + a, s + b, t)]
    if four: M.append(q(p + a, s + b, t + c))
    if not all(cop3(m) for m in M): return False
    return cop3(nontriv(l)) if a*b*c != 0 else True
def crit_3hdm(l):                                    # Faro-Ivanov steps 1-3
    q, (p, s, t), (a, b, c) = gram_mats(l)
    if not cop3(q(p, s, t)): return False
    if min(a, b, c) < 0 and not all(cop3(m) for m in
            [q(p + a, s, t + c), q(p, s + b, t + c), q(p + a, s + b, t)]): return False
    return cop3(nontriv(l)) if a*b*c < 0 else True
def crit_0904(l):                                    # control: each overlap minimised on its own
    q = gram_mats(l)[0]
    return cop3(q(*[l[3 + i] + min(0, l[6 + i]) for i in range(3)]))
def crit_341short(l):                                # 2206.05024 eq. (az)
    l1, l2, l3, l4, l5, l6, l7, l8, l9 = l
    return min(l1, l2, l3) > 0 and l4 + 2*sqrt(l1*l2) > 0 and l4 + l7 + 2*sqrt(l1*l2) > 0
def crit_341long(l):                                 # 2002.08758 eqs. (delenda6)-(delenda2)
    l1, l2, l3, l4, l5, l6, l7, l8, l9 = l
    if not crit_341short(l): return False
    if l5 >= 0 and l6 >= 0: return True
    A, B = 2*sqrt(l1*l3), 2*sqrt(l2*l3)
    if not (abs(l5) < A and abs(l6) < B and abs(l5 + l8) < A and abs(l6 + l9) < B): return False
    for a in (l4, l4 + l7):
        for b in (l5, l5 + l8):
            for c in (l6, l6 + l9):
                if 4*a*l3 - 2*b*c + 2*sqrt((4*l1*l3 - b*b)*(4*l2*l3 - c*c)) <= 0: return False
    return True

# ---- 3. triplet seesaw, 1508.02323 and the older 1105.1925; fields kept as components ------
def crit_bonilla(l, last=True):
    H, D, Dp, HD, HDp = l
    if min(H, D + Dp, D + Dp/2) <= 0: return False
    s = sqrt(H*(D + Dp))
    if min(HD + s, HD + HDp + s) <= 0: return False
    if not last: return True
    if Dp*sqrt(H) <= abs(HDp)*sqrt(D + Dp): return True
    return 2*HD + HDp + sqrt((2*H*Dp - HDp**2)*(2*D/Dp + 1)) > 0
def crit_arhrib(l):
    H, D, Dp, HD, HDp = l
    if min(H, D + Dp, D + Dp/2) <= 0: return False
    return all(HD + x + sqrt(H*(D + y)) > 0 for x in (0, HDp) for y in (Dp, Dp/2))
def red_typeII(l, Y):
    H, D, Dp, HD, HDp = l
    z = [2*y - 1 for y in Y[1:7]]
    n = np.sqrt(sum(x*x for x in z) + 1e-300); z = [x/n for x in z]
    dp, dpp, d0 = z[0] + 1j*z[1], z[2] + 1j*z[3], z[4] + 1j*z[5]
    M = np.array([[dp/sqrt(2), dpp], [d0, -dp/sqrt(2)]])
    P = np.einsum('ij...,kj...->ik...', M, M.conj())            # Delta Delta^dagger, trace 1
    zeta = np.einsum('ij...,ji...->...', P, P).real; xi = P[1, 1].real   # H = (0,h)
    a = Y[0]; b = 1 - a
    return H/2*a*a + (HD + HDp*xi)*a*b + (D + Dp*zeta)/2*b*b

# ---- 4. Georgi-Machacek, 1404.2640. X is a real 3x3 matrix in the Cartesian basis ----------
def crit_gm(l):
    l1, l2, l3, l4, l5 = l
    if l1 <= 0 or l4 <= (-l3/3 if l3 >= 0 else -l3): return False
    z = np.linspace(1/3, 1, 4001); B = np.sqrt(1.5*(z - 1/3)); B = np.minimum(B, 1)
    w = np.sqrt(2)/3*np.sqrt((1 - B)*(.5 + B)); wp, wm = (1 - B)/6 + w, (1 - B)/6 - w
    if l5 >= 0 and l3 >= 0: return l2 > l5/2 - 2*sqrt(l1*(l3/3 + l4))
    return bool(np.all(l2 > (wp if l5 >= 0 else wm)*l5 - 2*np.sqrt(l1*(z*l3 + l4))))
def red_gm(l, Y):
    l1, l2, l3, l4, l5 = l
    M = np.array([[2*Y[1 + 3*i + j] - 1 for j in range(3)] for i in range(3)])
    M = M/np.sqrt((M**2).sum(axis=(0, 1)) + 1e-300)
    P = np.einsum('ji...,jk...->ik...', M, M); zeta = np.einsum('ij...,ji...->...', P, P)
    tr = M[0, 0] + M[1, 1] + M[2, 2]; tr2 = np.einsum('ij...,ji...->...', M, M)
    om = (tr**2 - tr2)/4            # half of sum_a Tr(X^dag t_a X t_a)
    a = Y[0]; b = 1 - a
    return l1*a*a + (l2 - om*l5)*a*b + (l3*zeta + l4)*b*b

# ---- 5. left-right model, 1907.07153 boxed conditions (alpha2 = beta = 0) ------------------
def crit_lr(l):
    l1, l2, l3, l4, r1, r2, r3, r4, a1, a3 = l
    L = abs(l4); f2 = 2*l2 + l3 > L; f4 = 4*abs(l2) > L
    F2 = l1 - l4**2/(2*l2 + l3) if f2 else None
    F3 = l1 + l3 + 2*(l2 - L)
    F4 = l1 + l3 - 2*l2 - l4**2/(4*l2) if f4 else None
    G = [r1, r1 + r2, (r3 + 2*r1)/4, (r3 - 2*abs(r4) + 2*(r1 + r2))/4]
    if min([l1, F3] + [x for x in (F2, F4) if x is not None]) <= 0 or min(G) <= 0: return False
    c = []
    for g0, g1 in ((G[0], G[1]), (G[2], G[3])):
        c += [a1 + 2*sqrt(l1*g0), a1 + a3 + 2*sqrt(l1*g0), a1 + a3/2 + 2*sqrt(l1*g1)]
        if f2:
            s = sqrt(1 - l4**2/(2*l2 + l3)**2)
            c += [a1 + a3/2*(1 + e*s) + 2*sqrt(F2*g0) for e in (1, -1)] + [a1 + a3/2 + 2*sqrt(F2*g1)]
    if f4: c.append(a1 + a3/2 + 2*sqrt(F4*min(G)))
    c.append(a1 + a3/2 + 2*sqrt(F3*min(G)))
    return min(c) > 0
def red_lr(l, Y):
    l1, l2, l3, l4, r1, r2, r3, r4, a1, a3 = l
    x, a, b = simplex(Y[0], Y[1]); xi = np.sin(pi/2*Y[2]); c = np.cos(pi*Y[3]); u = np.cos(pi/2*Y[2])
    e1, e2 = np.sin(pi/2*Y[4]), np.sin(pi/2*Y[5]); s1, s2 = np.cos(pi/2*Y[4]), np.cos(pi/2*Y[5])
    f = l1 + 2*l2*xi**2*(2*c*c - 1) + l3*xi**2 + 2*l4*xi*c
    h = lambda s: a1 + a3/2 - abs(a3)/2*u*s
    return (f*x*x + x*(h(s1)*a + h(s2)*b) + (r1 + r2*e1**2)*a*a + (r1 + r2*e2**2)*b*b
            + (r3 - 2*abs(r4)*e1*e2)*a*b)

# ---- 6. alternative left-right model, 2111.08582 boxed conditions --------------------------
def crit_alr(l):
    l1, l2, r1, r2, a1, a2, a3 = l
    if min(l1, l1 + l2, r1, r1 + r2) <= 0: return False
    return all(a1 + a + sqrt(l1*g) > 0 for a in (a2, a3) for g in (r1, (r1 + r2)/2))
def crit_alr_fixed(l):                               # our Theorem 1, see PROOF.md
    l1, l2, r1, r2, a1, a2, a3 = l
    if min(l1, l1 + l2, r1, r1 + r2) <= 0: return False
    G = min(r1, (r1 + r2)/2); m = a1 + (a2 + a3)/2; d = abs(a2 - a3)/2
    if m - d + sqrt(l1*G) <= 0 or m + sqrt((l1 + l2)*G) <= 0: return False
    if l2 < 0 and d*d*l1 < G*l2*l2: return m + sqrt((l1 + l2)*(G + d*d/l2)) > 0
    return True
def red_alr(l, Y):
    l1, l2, r1, r2, a1, a2, a3 = l
    x, a, b = simplex(Y[0], Y[1]); u = Y[2]
    e1, e2 = (1 + u*(2*Y[3] - 1))/2, (1 + u*(2*Y[4] - 1))/2
    return ((l1 + l2*(1 - u*u))*x*x + r1*(a*a + b*b) + 2*r2*a*b
            + 2*x*((a1 + a2*e1 + a3*(1 - e1))*a + (a1 + a2*e2 + a3*(1 - e2))*b))

# ---- 9. scotogenic plus singlet, 2606.26752 ------------------------------------------------
def crit_scoto(l):
    l1, l2, l3, l4, l5, l6, l7, l8 = l
    if min(l1, l2, l6) <= 0: return False
    s = sqrt(l1*l2); la = .75*l6 + l3*l6/s + l7*sqrt(l6/l1) + l8*sqrt(l6/l2)
    return (l8 + sqrt(l2*l6)/2 > 0 and l7 + sqrt(l1*l6)/2 > 0 and l3 + s/2 > 0
            and l3 + l4 + s/2 > abs(l5)/2 and la*s/l6 + l4 > abs(l5)/2)
def red_scoto(l, Y):
    l1, l2, l3, l4, l5, l6, l7, l8 = l
    a, b, c = simplex(Y[0], Y[1])
    return (l1*a*a + l2*b*b + l6*c*c)/4 + (l3 + (l4 - abs(l5)/2)*Y[2])*a*b + l7*a*c + l8*b*c

# ---- 10. Higgs plus two real singlets, 2011.11262 final condition (>= version) --------------
def quart(a, b, c, d, e):                            # a t^4 + b t^3 + c t^2 + d t + e >= 0
    if min(a, e) <= 0: return False
    s = sqrt(a*e); D = 4*(12*a*e - 3*b*d + c*c)**3 - (72*a*c*e + 9*b*c*d - 2*c**3 - 27*a*d*d - 27*b*b*e)**2
    if D < 0 or a*c*e + 2*a*e*s < 0 or abs(b*sqrt(e) - d*sqrt(a)) > 4*sqrt(a*c*e + 2*a*e*s): return False
    if -2*s <= c <= 6*s: return True
    return c > 6*s and abs(b*sqrt(e) + d*sqrt(a)) <= 4*sqrt(a*c*e - 2*a*e*s)
def crit_sing(l):
    H, h20, h11, h02, l40, l31, l22, l13, l04 = l
    if min(H, l40, l04) <= 0: return False
    if h20 >= 0 and h02 >= 0 and 4*h20*h02 - h11**2 >= 0: return quart(l40, l31, l22, l13, l04)
    if h20 < 0 and h02 < 0 and 4*h20*h02 - h11**2 > 0:
        return quart(4*l40*H - h20**2, 4*H*l31 - 2*h20*h11, 4*H*l22 - 2*h20*h02 - h11**2,
                     4*H*l13 - 2*h02*h11, 4*l04*H - h02**2)
    return False
def red_sing(l, Y):
    H, h20, h11, h02, l40, l31, l22, l13, l04 = l
    h = Y[0]; r = np.sqrt(1 - h); p, q = r*np.cos(pi*Y[1]), r*np.sin(pi*Y[1])
    return (H*h*h + h*(h20*p*p + h11*p*q + h02*q*q) + l40*p**4 + l31*p**3*q + l22*p*p*q*q
            + l13*p*q**3 + l04*q**4)

U = lambda r, *b: [r.uniform(x, y) for x, y in b]
P, S = (0.2, 2), (-2, 2)
MODELS = {   # name: (criterion, reduced potential, number of direction variables, sampler)
 'control: triplet seesaw 1105.1925': (crit_arhrib, red_typeII, 7, lambda r: U(r, P, S, S, S, S)),
 'control: 3HDM 0904.2173': (crit_0904, lambda l, Y: red_gram(l, Y, 2), 6, lambda r: U(r, P, P, P, *[S]*6)),
 'control: 1508.02323 with last line deleted': (lambda l: crit_bonilla(l, False), red_typeII, 7, lambda r: U(r, P, S, S, S, S)),
 '1 2HDM 2203.11462': (crit_2hdm, red_2hdm, 3, lambda r: U(r, P, P, S, S, S, (-1, 1), (-1, 1))),
 '2 3HDM U(1)xU(1) 1907.01963': (crit_3hdm, lambda l, Y: red_gram(l, Y, 2), 6, lambda r: U(r, P, P, P, *[S]*6)),
 '3 triplet seesaw 1508.02323': (crit_bonilla, red_typeII, 7, lambda r: U(r, P, S, S, S, S)),
 '4 Georgi-Machacek 1404.2640': (crit_gm, red_gm, 10, lambda r: U(r, P, S, S, S, (-4, 4))),
 '5 left-right 1907.07153': (crit_lr, red_lr, 6, lambda r: U(r, P, (-.7, .7), S, (-.7, .7), P, (-1, 1), S, (-1, 1), S, S)),
 '6 alternative left-right 2111.08582': (crit_alr, red_alr, 5, lambda r: U(r, P, S, P, S, (-1, 1), (-1, 1), (-1, 1))),
 '7 331 2001.08550': (crit_331, lambda l, Y: red_gram(l, Y, 3), 6, lambda r: U(r, P, P, P, *[S]*6)),
 '8a 341 2206.05024': (crit_341short, lambda l, Y: red_gram(l, Y, 3), 6, lambda r: U(r, P, P, P, *[S]*6)),
 '8b 341 2002.08758': (crit_341long, lambda l, Y: red_gram(l, Y, 3), 6, lambda r: U(r, P, P, P, *[S]*6)),
 '9 scotogenic+singlet 2606.26752': (crit_scoto, red_scoto, 3, lambda r: U(r, P, P, (-1, 1), S, S, P, (-1, 1), (-1, 1))),
 '10 Higgs+2 singlets 2011.11262': (crit_sing, red_sing, 2, lambda r: U(r, P, S, S, S, P, (-1, 1), S, (-1, 1), P)),
 'ours: alternative left-right, Theorem 1': (crit_alr_fixed, red_alr, 5, lambda r: U(r, P, S, P, S, (-1, 1), (-1, 1), (-1, 1))),
}
