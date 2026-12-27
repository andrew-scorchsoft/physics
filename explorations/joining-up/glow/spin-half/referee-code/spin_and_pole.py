import numpy as np
from kicks import *
rng = np.random.default_rng(11)
def kick(M, lo=.3):
    while 1:
        p1 = np.r_[rng.normal() * M/2 + M/2, rng.normal(size=3) * M]; p2 = np.array([M, 0, 0, 0]) - p1
        if dot(p1, p1) < -lo and dot(p2, p2) < -lo: return p1, p2
mats = [('Dirac', Dirac(1.)), ('Dirac m=0.001', Dirac(1e-3)), ('light', Vector(0.)), ('Proca', Vector(1.))]
P = {True: JProj(True), False: JProj(False)}
P1 = JProj(True, 1); P3 = JProj(True, 3)
nrm = lambda X, w: np.sqrt(w @ (abs(X.reshape(len(w), -1))**2).sum(1))
print("2. Share of the amplitude with J >= 3")
for name, mat in mats:
    J = P[name[0] == 'D']; M = 3.1; p1, p2 = kick(M); n = J.n + 0j
    Xe = amp(mat, n, M, p1, p2, contact=False); Xc = amp(mat, n, M, p1, p2, exch=False)
    X = Xe + Xc; X3 = X - J.low(X); Xc3 = Xc - J.low(Xc); Xe3 = Xe - J.low(Xe)
    print(f"  {name}: whole {nrm(X3,J.w)/nrm(X,J.w):.2f}, contact term {nrm(Xc3,J.w)/nrm(Xc,J.w):.0e}, X3 with/without contact differ {nrm(X3-Xe3,J.w)/nrm(X3,J.w):.0e}")
    for leg in (1, 2):
        pa = p1 if leg == 1 else p2
        g = np.einsum('xab,zab->zx', basis, np.array([shift(pa, v) for v in np.eye(4)]))
        r = np.einsum('nstxy,z' + ('x' if leg == 1 else 'y') + '->nstz' + ('y' if leg == 1 else 'x'), X3, g)
        r0 = np.einsum('nstxy,z' + ('x' if leg == 1 else 'y') + '->nstz' + ('y' if leg == 1 else 'x'), X, g)
        print(f"     leg {leg}: shift on X {nrm(r0,J.w)/nrm(X,J.w):.1e}, on X3 {nrm(r,J.w)/nrm(X3,J.w):.1e}")
print("   Is J>=3 needed, or would J>=2 do? Dirac: shift on part with J>=2:", end=' ')
mat = mats[0][1]; X = amp(mat, P1.n + 0j, M, p1, p2); X2 = X - P1.low(X)
g = np.einsum('xab,zab->zx', basis, np.array([shift(p1, v) for v in np.eye(4)]))
print(f"{nrm(np.einsum('nstxy,zx->nstzy', X2, g), P1.w)/nrm(X2, P1.w):.1e}")
print("   Any local pair operator with one derivative at most: psibar G K_a psi, G = each of 16 gamma products")
G = [I4 + 0j, gam[0]@gam[1]@gam[2]@gam[3]] + list(gam) + [gam[a]@gam[b] for a in range(4) for b in range(a)] + [g3[a] for a in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]]
J = P[True]; M = 3.1; k = np.sqrt(M*M/4-1); q = np.concatenate([np.full((len(J.n),1), M/2), k*J.n], -1)+0j; qp = q*np.array([1,-1,-1,-1])
O = np.einsum('nsi,gij,njt->nstg', mat.out1(q), np.array(G), mat.in2(qp)); O1 = np.einsum('nstg,na->nstga', O, (q-qp)/2)
O2 = np.einsum('nstga,nb->nstgab', O1, (q-qp)/2)
for lab, o in [('0', O), ('1', O1), ('2', O2)]: print(f"     {lab} derivatives, J>=3 share {nrm(o-J.low(o),J.w)/nrm(o,J.w):.0e}")

print("3. Double pole, mean round a circle of (d1)^2 t, divided by the prediction")
def A(name, x, m, f2, f0):
    if name[0] == 'D': return (4*m*m+x)*((8*m*m-3*x)*f2-2*m*m*f0)/6
    return 2*x*x*f2
def pole(mat, M, p1, p2, f):
    # complex unit vector n with d1 = 0: n = c e + sqrt(1-c^2) v
    k = np.sqrt(M*M/4-mat.m**2); q0 = M/2; k1 = np.linalg.norm(p1[1:]); e = p1[1:]/k1
    v = np.cross(e, rng.normal(size=3)); v /= np.linalg.norm(v)
    # d1 = m^2-(q-p1)^2 = 2 q.p1 - p1^2 = 2 q0 p10 - 2 k k1 c - p1^2
    c0 = (2*q0*p1[0]-dot(p1,p1))/(2*k*k1); eps = 1e-2*min(1, abs(abs(c0)-1), abs((2*q0*p2[0]-dot(p2,p2))/(2*k*k1)+c0))
    c = c0 + eps*np.exp(2j*np.pi*(np.arange(32)+.5)/32)
    sq = np.sqrt(1-c0**2+0j)*np.sqrt((1-c*c)/(1-c0**2))
    n = c[:, None]*e + sq[:, None]*v
    d1 = 2*q0*p1[0]-2*k*k1*c-dot(p1,p1)
    X = amp(mat, n, M, p1, p2); Xb = amp(mat, n.conj(), M, p1, p2).conj()
    return np.mean(d1**2*tfun(X, Xb, Fmat(p1, *f[:2]), Fmat(p2, *f[2:])))
for name, mat in [('Dirac', Dirac(1.)), ('Dirac', Dirac(.4)), ('light', Vector(0.))]:
    for i in range(5):
        M = 2*mat.m + abs(rng.normal())*3+.3; p1, p2 = kick(M); f = rng.normal(size=4)
        x1, x2 = -dot(p1,p1), -dot(p2,p2); r = pole(mat, M, p1, p2, f)
        pred = A(name,x1,mat.m,f[0],f[1])*A(name,x2,mat.m,f[2],f[3])/(x1*x2)
        print(f"  {name} m={mat.m}: ratio {r/pred:.12f}")
print("   Proca: a, b formulas")
for i in range(6):
    M = 2+abs(rng.normal())*3+.1; p1, p2 = kick(M); f = rng.normal(size=4); x1, x2 = -dot(p1,p1), -dot(p2,p2)
    ab = lambda x,f2,f0: ((x*x-2*x+8/3)*f2-2/3*f0, -(x+x*x/4)*(10/3*f2+2/3*f0))
    a1,b1 = ab(x1,*f[:2]); a2,b2 = ab(x2,*f[2:])
    # directions of p1,p2 in the rest frame of the on-shell line l = q - p1. n.b. p_i.l fixed by shells
    # q=l+p1 on shell: 2 l.p1 = -p1^2 ; -q' = l - p2: 2 l.p2 = p2^2 ; spatial products = (l.p1)(l.p2) - p1.p2
    lp1, lp2 = x1/2, -x2/2; dotp = lp1*lp2-dot(p1,p2); cos2 = dotp**2/((lp1**2+x1)*(lp2**2+x2))
    pred = (3*a1*a2+a1*b2+b1*a2+b1*b2*cos2)/(x1*x2); r = pole(mats[3][1], M, p1, p2, f)
    print(f"  Proca: ratio {r/pred:.10f}")
