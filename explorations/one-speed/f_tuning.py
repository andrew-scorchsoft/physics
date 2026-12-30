"""D269 breaker. How exact must "equal steps" be? One-loop speeds in a Yukawa model (g phi psibar psi),
Wilson fermions r=1, space step 1, time step 1/xi, both species given the SAME bare speed.
Prints (c_boson-c_fermion)/g^2. Massless; grids use cubic cells in physical momentum so the
infrared logarithm cancels between directions."""
import numpy as np
def split(xi, N):
    N0 = round(N*xi); assert abs(N0-N*xi) < 1e-9 and N0 % 2 == 0
    k0 = 2*np.pi*(np.arange(N0)+.5)/N0-np.pi; k = 2*np.pi*(np.arange(N)+.5)/N-np.pi
    k0 = k0[k0 > 0]; k = k[k > 0]                     # even integrands: positive octant only
    a0, a1, a2, a3 = np.meshgrid(k0, k, k, k, indexing="ij", sparse=True)
    def ab(q0, q1):
        s = [xi*np.sin(q0), np.sin(q1), np.sin(a2), np.sin(a3)]
        W = xi*(1-np.cos(q0))+(1-np.cos(q1))+(1-np.cos(a2))+(1-np.cos(a3))
        d = sum(x*x for x in s)+W*W
        return [x/d for x in s], W/d
    Db = 1/(4*xi**2*np.sin(a0/2)**2+4*np.sin(a1/2)**2+4*np.sin(a2/2)**2+4*np.sin(a3/2)**2)
    h = 1e-4; w = xi*16/(N0*N**3); ZB = []; ZF = []       # w = xi * int d^4k/(2pi)^4, times 16 octants
    for mu in (0, 1):
        dq = (h, 0) if mu == 0 else (0, h); u = 1/(2*h)/(xi if mu == 0 else 1)
        ap, bp = ab(a0+dq[0], a1+dq[1]); am, bm = ab(a0-dq[0], a1-dq[1])
        da = [(x-y)*u for x, y in zip(ap, am)]; db = (bp-bm)*u
        ZB.append(-0.5*w*np.sum(4*(db**2-sum(x*x for x in da)))); ZF.append(w*np.sum(da[mu]*Db))
    return 0.5*(ZB[1]-ZB[0])-(ZF[1]-ZF[0])
for xi in (1, 1.05, 1.1, 1.25, 1.5, 2, 4, 8):
    r = [split(xi, N) for N in (40, 80)] if xi < 4 else [split(xi, N) for N in (20, 40)]
    x = r[1]+(r[1]-r[0])/3
    print(f"xi={xi:<5} (c_B-c_F)/g^2 = {x:+.3e}  (grids {r[0]:+.2e} {r[1]:+.2e})" + (f"   per unit (xi-1): {x/(xi-1):+.3e}" if xi != 1 else ""))
