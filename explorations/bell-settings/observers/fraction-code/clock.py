# Independent check of the kept-block value (9 r - u)/4 with clock-and-shift matrices.
import numpy as np
from math import pi, sqrt
from scipy.special import erf
def T(th): th = np.mod(th + pi, 2*pi) - pi; return 1 - 2*np.abs(th)/pi
def fsm(x, s):  # E sign cos(x + sZ)
    x = np.mod(x, 2*pi)
    if s == 0: return np.where(np.cos(x) >= 0, 1.0, -1.0)
    out = -np.ones_like(x)
    for m in range(-6, 7):
        c0 = 2*pi*m
        out += erf((x - c0 + pi/2)/(s*sqrt(2))) - erf((x - c0 - pi/2)/(s*sqrt(2)))
    return out
def r_ser(S, K): return (8/pi**2*np.exp(-S**2*K**2/2)/K**2).sum()
def u_ser(h, S, K): return (8/pi**2*np.exp(-S**2*K**2/2)/K**2*T(K*h)).sum()
q = 401; K = np.arange(1, 200001, 2).astype(float)
j = np.arange(q)
Sft = np.roll(np.eye(q), 1, axis=0)
rng = np.random.default_rng(7)
for h_target in (2.0, 2.5, 3.0, pi, 3.6, 4.2):
    m = int(round(h_target*q/(2*pi))); h = 2*pi*m/q
    V = np.linalg.matrix_power(Sft, m)
    U = np.diag(np.exp(2j*pi*j/q))
    comm = np.angle((U@V@np.linalg.inv(U)@np.linalg.inv(V))[0,0] if False else np.trace(U@V@U.conj().T@V.conj().T)/q)
    w, vec = np.linalg.eig(V); zph = np.mod(np.angle(w), 2*pi)
    vec, _ = np.linalg.qr(vec)  # orthonormalise (eigenvalues distinct)
    for S in (0.0, 0.15, 0.4):
        vals = []; opt = []
        for rep in range(6):
            o1, o2, p1, p2 = rng.random(4)*2*pi
            x = 2*pi*j/q + o1; z = zph + o2
            gx = np.diag(fsm(x, S)); gz = (vec*fsm(z, S))@vec.conj().T
            A = np.diag(fsm(x + p1, 0)); B = (vec*fsm(z + p2, 0))@vec.conj().T
            # Bob's operators use the shifted arguments; Alice's are unshifted -> shift Alice too so that shifts must cancel:
            gx = np.diag(fsm(x + p1, S)); gz = (vec*fsm(z + p2, S))@vec.conj().T
            Cp, Cm = A + B, A - B
            Dp = 3*Cp/4 - Cp@Cp@Cp/16; Dm = 3*Cm/4 - Cm@Cm@Cm/16
            val = (np.trace(gx@(Dp + Dm)) + np.trace(gz@(Dp - Dm))).real/q
            vals.append(val)
            ev = lambda M: np.abs(np.linalg.eigvalsh((M + M.conj().T)/2)).sum()/q
            opt.append(ev(gx + gz) + ev(gx - gz))
        print(f"h={h:.4f} (phase {comm.real:+.3f}{comm.imag:+.3f}i) S={S}: matrices {np.mean(vals):.4f} +- {np.std(vals):.4f}; formula {(9*r_ser(S,K)-u_ser(h,S,K))/4:.4f}; Bob-optimal {np.mean(opt):.4f}")
