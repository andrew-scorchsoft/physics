"""Conditional Maxwell test with O(2) Wilson-Fisher Matsubara conductivities.

Run python conductivity.py to regenerate conductivity.csv (standard library).
Optional pixel check with Pillow: python conductivity.py page12.png, where
the input is a 144 dpi RGB rendering of the whole page including margins.

The seven open red circles in Fig. 1, p. 12 of E. Katz, S. Sachdev,
E. S. Sørensen and W. Witczak-Krempa, Phys. Rev. B 90, 245109 (2014),
https://arxiv.org/pdf/1409.3841v2 , are extrapolated Villain-model QMC
results at zero chemical potential. The authors reanalyse simulations from
https://arxiv.org/abs/1309.2941 , taking infinite size then the low-T
scaling limit at fixed Matsubara index n. We take n=1,...,7, their preferred
fit range. The input is a digitisation of these markers, not raw samples.
The caption fit and the rounded coefficients of Eqs. (24),(29) are checks
on scale and trend only. They use the same data. No real-time continuation.

Pixel protocol. Use zero-based coordinates from the top left of a 1224 by
1584 image. Take the centroid in y with weight max(0,R-max(G,B)) in each
marker window specified in read_pixels below. The second lower y cut removes
the legend. Calibrate against the 0.40 and 0.36 ticks with darkness-weighted
centroids at x=385. Pixel fractions below make the arithmetic reproducible,
not the QMC precise to six decimals. The box test moves each plotted value
by up to 0.001 (7.6 pixels, beyond a marker radius) in the adverse direction
for each bound separately. It is neither a confidence interval nor a bound
on shared extrapolation errors. No covariance matrix is assumed.

Theory. At zero density, zero spatial momentum and positive Euclidean
frequency p=2 pi n T, use a decoupled two-derivative Maxwell field with
smooth positive bounded coupling Z in optical depth z, bounded away from
zero, regular endpoints and no added boundary contact terms. For background
on self-duality see https://arxiv.org/abs/hep-th/0701036 and for other
ways to break it see https://arxiv.org/abs/1010.0443 . Set the common
normalisation to one. With A(0)=1, A(infinity)=0 and (ZA')'=p^2 ZA,

  sigma = -Z(0)A'(0)/p = min integral Z(x/p) [a_x^2 + a^2] dx, x=pz.

Constant Z gives a=exp(-x) and flat sigma. Comparing the minima gives
sigma_i/sigma_j <= sup_z Z(z)/Z(zi/j) for i<j. Thus the ratio bounds the
coupling contrast from below and its log divided by log(j/i) bounds
m=sup s from below, where s=d log Z/d log z. No monotonicity assumed.

Stronger test. Write L=sup |s|, B=-ZA'/p, w=p(ZA^2+B^2/Z)/sigma. This
weight integrates to one in z. Differentiating the minimum at fixed x
gives rho=d log sigma/d log p=-integral s w dz. At fixed z the derivative
instead gives the difference of the two positive energy fractions. Hence
|rho|<=min(1,L). Both A and B/sigma decrease pointwise with p by the
maximum principle, since B obeys the dual equation with coupling 1/Z
and B(0)=sigma. For h>=min(1,L), p^(-h) sigma and p^(-h)/sigma decrease
as well. Consequently w/p^(1+h) and its integral against m-s>=0 decrease.
The latter is (m+rho)/p^(1+h). Equivalently log sigma + m log p is
concave in p^(1+h). For D the first minus second consecutive secant slope
in n^(1+h), D[log n]>0, so m>=-D[log sigma]/D[log n] when h=1.
At fixed h=0.15 the same test holds if L<=h. Otherwise L>h already.
Thus min(h,-D[log sigma]/D[log n]) is always a lower bound on L.
These are necessary conditions on an effective model, not a determination
of Z, of monotonicity, or of a gravitational dual of the O(2) theory.
"""
import csv
from itertools import combinations
from math import isclose, log, pi
from pathlib import Path
import sys


N = range(1, 8)
Y40, Y36 = 212.372596, 516.310096
Y = (187.069797, 382.081881, 440.149125, 464.989833,
     479.288527, 486.950416, 492.194592)
BOX = .001
H = .15


def read_pixels(path):
    """Optional independent rendering check. This does not change CSV inputs."""
    from PIL import Image
    with Image.open(path) as page:
        assert page.size == (1224, 1584)
        rgb = page.convert('RGB').load()

    def centroid(pixels):
        yw = list(pixels)
        return sum(y*w for y, w in yw)/sum(w for _, w in yw)

    def marker(n):
        x0 = int(379+27.1*n)
        return centroid((y, max(0, r-max(g, b)))
                        for y in range(154 if n == 1 else 280, 522)
                        for x in range(x0-8, x0+8)
                        for r, g, b in [rgb[x, y]])

    def tick(row):
        return centroid((y, 255-rgb[385, y][0]) for y in range(row-4, row+5))

    measured = (tick(213), tick(517), *(marker(n) for n in N))
    drift = max(abs(a-b) for a, b in zip(measured, (Y40, Y36, *Y)))
    print('Re-read pixel centres', measured, 'maximum shift', drift)
    assert drift < 2, 'Check the rendering and calibration'


def secant_bound(sigma, i, j, k, h, error):
    """Smallest lower bound on this triple within independent absolute boxes."""
    left = j**(1+h)-i**(1+h)
    right = k**(1+h)-j**(1+h)
    den = log(j/i)/left - log(k/j)/right
    assert den > 0
    mid = sigma[j]+error
    return (log((sigma[i]-error)/mid)/left +
            log((sigma[k]-error)/mid)/right)/den


def calculate(sigma, error):
    rows = {}
    for n in N:
        ratio = (sigma[1]-error)/(sigma[n]+error) if n > 1 else None
        pair = log((sigma[n-1]-error)/(sigma[n]+error))/log(n/(n-1)) if n > 1 else None
        m = secant_bound(sigma, 1, 2, n, 1., error) if n > 2 else None
        norm = min(H, secant_bound(sigma, 1, 2, n, H, error)) if n > 2 else None
        rows[n] = (ratio, pair, m, norm)
    best = [max(x for x in col if x is not None) for col in zip(*rows.values())]
    # Verify that the reported families contain the strongest pairs and
    # triples here. The inequality itself holds for any ordered subset.
    for i, j in combinations(N, 2):
        q = (sigma[i]-error)/(sigma[j]+error)
        assert q <= best[0] and log(q)/log(j/i) <= best[1]
    for i, j, k in combinations(N, 3):
        assert secant_bound(sigma, i, j, k, 1., error) <= best[2]
        assert min(H, secant_bound(sigma, i, j, k, H, error)) <= best[3]
    print(f'box={error:g}   contrast, pair m, triple m, triple L',
          *(f'{x:.7f}' for x in best))
    return rows


def main():
    if len(sys.argv) == 2:
        read_pixels(sys.argv[1])
    sigma = {n: .36+.04*(Y36-y)/(Y36-Y40) for n, y in zip(N, Y)}
    caption = {n: .3605+.054/n**1.533-.01/n**3 for n in N}
    eq29 = {n: .3605+2*pi*(.143/(2*pi*n)**(3-1/.68)-.4/(2*pi*n)**3) for n in N}
    for fit in (caption, eq29):
        assert max(abs(sigma[n]-fit[n]) for n in N) < .0012
        assert all(fit[i] > fit[j] for i, j in combinations(N, 2))
    assert all(sigma[i] > sigma[j] for i, j in combinations(N, 2))
    pure = calculate(sigma, 0)
    moved = calculate(sigma, BOX)
    assert moved[7][0] > 1.10 and moved[3][2] > .10
    assert isclose(secant_bound({n: n**(-.1) for n in N}, 1, 2, 3, 1., 0), .1)
    labels = ['contrast_1_n', 'm_adjacent', 'm_triple_1_2_n', 'L_triple_1_2_n']
    with Path(__file__).with_suffix('.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['n', 'marker_y_px', 'digitised_2pi_sigma_over_sigmaQ',
                      'caption_fit', 'eq29_rounded', 'box_half_width',
                      *labels, *(s+'_box' for s in labels)])
        for n in N:
            vals = [n, Y[n-1], sigma[n], caption[n], eq29[n], BOX,
                    *pure[n], *moved[n]]
            out.writerow(['' if x is None else f'{x:.12g}' for x in vals])


if __name__ == '__main__':
    main()
