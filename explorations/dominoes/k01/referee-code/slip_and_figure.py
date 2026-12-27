"""Where does the closed form of 2309.07236 go wrong?  And which signs did the figure use?
y = 2 pi Omega t.  Inner frequency integral: int_1^inf sin(yx)/x^4 dx
   = sin(y)/3 + y cos(y)/6 - y^2 sin(y)/6 + y^3 Ci(y)/6.
Time integral over the loop needs X(Y)=int_0^Y of this; cosh piece = -X(2pi), cos(phi) sinh piece = (X(4pi)-2X(2pi))/2,
in units where 1 <-> (pi^2/6).  Hypothesis: the term y^2 sin y was replaced by y^2 * y."""
import mpmath as mp
pi = mp.pi; u = pi**2/6
exact = lambda y: mp.sin(y)/3+y*mp.cos(y)/6-y**2*mp.sin(y)/6+y**3*mp.ci(y)/6 if y else mp.mpf(0)
slip = lambda y: mp.sin(y)/3+y*mp.cos(y)/6-y**3/6+y**3*mp.ci(y)/6 if y else mp.mpf(0)
def pieces(g):
    X = lambda Y: mp.quad(g, mp.linspace(0, Y, 9))
    a, b = X(2*pi), X(4*pi); return -a/u, (b-2*a)/2/u
c1, c2 = mp.ci(2*pi), mp.ci(4*pi)
print('exact  (cosh, cos):', [mp.nstr(v, 9) for v in pieces(exact)], ' closed:', mp.nstr(-(1+4*pi**2*c1), 9), mp.nstr(1-4*pi**2*(c1-8*c2), 9))
print('slip   (cosh, cos):', [mp.nstr(v, 9) for v in pieces(slip)])
print('printed(cosh, cos):', mp.nstr(-(3-4*pi**2*(-1+c1)), 9), mp.nstr(3-4*pi**2*(-7-c1+8*c2), 9))
# figure (angle plot, r=2) read by pixel: values at 0, pi/2, pi, 3pi/2
import sys
if len(sys.argv) > 1:
    from PIL import Image; import numpy as np
    im = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int); H, W = im.shape[:2]; s = W/2380
    # axis calibration from tick labels (displayed coords): phi=pi/2 at 822, pi at 1326; Gamma=.06 at 151, -.06 at 1246
    y2g = lambda y: 0.06-(y/s-151)*0.12/(1246-151); x2p = lambda x: (x/s-318)/(1326-318)*np.pi
    for name, rgb, r in (('r=2', (235, 98, 53), 2), ('r=1', (94, 129, 181), 1)):
        m = (np.abs(im-np.array(rgb)).sum(2) < 40); m[int(1020*s):int(1290*s), int(1490*s):int(2320*s)] = False
        ys, xs = np.nonzero(m); p = x2p(xs); g = y2g(ys)
        A = np.c_[np.ones_like(p)*np.cosh(2*r), np.sinh(2*r)*np.cos(p), np.sinh(2*r)*np.sin(p)]
        k = np.linalg.lstsq(A, g, rcond=None)[0]
        print(name, 'fit (cosh, sinh cos, sinh sin) =', k, ' scaled to sin=-7.865:', k/k[2]*-7.865, ' rms', np.std(A@k-g))
    print('printed: -0.904, +5.841, -7.865')
# the vertices with the paper's own spinors, eq (psi, chi): diag gamma^x q_x elements for the two branches
import numpy as np
sx = np.array([[0, 1], [1, 0]]); Z = np.zeros((2, 2)); g0 = np.diag([1, 1, -1, -1]); gx = np.block([[Z, sx], [-sx, Z]])
m, v = 1., 1e-3
chi = lambda r, q: np.array([1, 0, 0, q/2/m]) if r == 1 else np.array([0, 1, q/2/m, 0])
q = {1: m*v, 2: -m*v}
V = np.array([[chi(a, q[a])@g0@gx@chi(b, q[b]) for b in (1, 2)] for a in (1, 2)])
print('chibar gamma^x chi =', V.tolist(), ' times own momentum: ', V[0, 0]*q[1], V[1, 1]*q[2], ' difference =', V[0, 0]*q[1]-V[1, 1]*q[2])
print('with ONE common k = mv for both branches: difference/(m v^2) =', (V[0, 0]-V[1, 1])*m*v/(m*v*v))
# size of the overstatement for the curve actually plotted (cosh and cos signs reversed from the printed formula)
ex = lambda r: 0.0022779328*np.cosh(2*r)-0.00084612962*np.sinh(2*r)      # -pi*Gamma at phi = pi/2
pr = lambda r: 0.90352243*np.cosh(2*r)+7.8654001*np.sinh(2*r)
fg = lambda r: -0.90352243*np.cosh(2*r)+7.8654001*np.sinh(2*r)
from scipy.optimize import brentq
print('r=1.2: printed/exact', pr(1.2)/ex(1.2), ' plotted/exact', fg(1.2)/ex(1.2))
print('same loss as at r=1.2: printed ->', brentq(lambda r: ex(r)-pr(1.2), 1, 9), ' plotted ->', brentq(lambda r: ex(r)-fg(1.2), 1, 9))
print('plotted, 1.5/1 and 2/1:', fg(1.5)/fg(1), fg(2)/fg(1), ' read off the figure: 2.77, 7.53')
