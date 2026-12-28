# D117. Trying to cancel the intermediate energy

**Kill test, before the computation.** Try a local mass counterterm, a pulse
with reversed sign and a third field with an independent rotation. Look for
decay of the *total* energy per logarithmic momentum interval while a spatially
varying rotation or a mass coupling is on. Cancellation in one species, at
one momentum, or after the switch goes off would not suffice. Also test a
local momentum shear compensated to undo all scattering. It is a control for
the distinction between intermediate and final energy.

These are finite-mode experiments. They cannot rule out a coupling in the
continuum.

## Numerical experiment

**NUMERICAL.** None of the six controls below removed the high-momentum
tail of the intermediate energy. One counterterm gave a convincing
cancellation in a selected channel. Summing over both species reversed
the conclusion.

Run **python explorations/joining-up/d117/attack.py** from the repository
root with NumPy and SciPy. The fields have mass one. We add the local
quadratic density $p^T C q + q^T V q/2$ to the free Hamiltonian, with
$V$ symmetric. The coefficients are periodic in $z$, uniform transversely
and smooth in time. We compute the energy per volume for a periodic
medium, with a continuum of incident momenta. This tests mode mixing
without modelling a compact receiver.

Let $J_{ab}=e_b e_a^T-e_a e_b^T$, $S_{ab}=|J_{ab}|$ entrywise,
$A=J_{12}\cos z$, $B=S_{12}\sin z$, $D=J_{23}\cos z$ and
$H=S_{12}\cos z/2$. Write $f(t)=\exp(1-1/(1-(2t-1)^2))$ on $(0,1)$,
zero otherwise. We test the full evolution, including repeated scattering.
The sign reversal changes the earlier pulse while matching the rotation
at $t=1/2$. The helper couples through a second rotation which does not
commute with the first.

For each incident wavevector $k$, $r=|k|$, $\mu=k_z/r$, retain
$k+j e_z$ for $-6\le j\le 6$ and
$w_j^2=1+r^2+2r\mu j+j^2$. Evolve the three incoming negative-frequency
columns using $\dot q=p+Cq$ and $\dot p=-w^2 q-C^\dagger p-Vq$ in this
Fourier basis. Initially $q_0=I/\sqrt{2w_0}$, $p_0=iw_0 q_0$, all other
entries zero. Read out $\beta_j=(w_j q_j+i p_j)/\sqrt{2w_j}$. Our shell
statistic is

$$
Q(r,t)=r^3\int_{-1}^1\frac{d\mu}{2}
\sum_j w_j\,\mathrm{tr}(\beta_j^\dagger\beta_j).
$$

This bins by **input** momentum, while the energy weights use the
**output** frequency. The energy density per $d\log r$ carries an
additional factor $1/(2\pi^2)$. A nonzero plateau extending indefinitely
would imply a logarithmic divergence. We do not infer that limit from
a finite sample.

| Test | $C$ | $V$ | $Q(32,1/2)$ | $Q(64,1/2)$ | $Q(128,1/2)$ | $Q(128,1)$ |
|---|---|---|---:|---:|---:|---:|
| Rotation | $fA$ | 0 | 0.02090 | 0.02072 | 0.02084 | $7.47\,10^{-10}$ |
| Mass mixing | 0 | $fB$ | 0.06277 | 0.06218 | 0.06252 | $2.30\,10^{-9}$ |
| Counterterm | $fA$ | $fB$ | 0.08370 | 0.08293 | 0.08336 | $3.02\,10^{-9}$ |
| Sign reversal | $fA\cos(4\pi t)$ | 0 | 0.02312 | 0.02112 | 0.02094 | $8.76\,10^{-10}$ |
| Helper | $f(A+2tD)$ | 0 | 0.04167 | 0.04156 | 0.04168 | $2.07\,10^{-9}$ |
| Compensated shear | $fH$ | $\dot f H+f^2H^2$ | 63.97 | 255.97 | 1023.97 | $<10^{-18}$ |

## Where the cancellation went

The sine profile in $V$ supplies a relative phase between the two
nearest sidebands. On the positive $z$ axis, using the same $r^3 w_j$
weights, the counterterm gives the following entries at $t=1/2$.
The arrows label the lower input and upper output blocks, with the
momentum convention of [CAUSAL](../d100/CAUSAL.md). The total includes
the diagonal species entries too.

| $r$ | $1\to2$ | $2\to1$ | Total at $\mu=1$ |
|---:|---:|---:|---:|
| 32 | $3.67\,10^{-7}$ | 0.12250 | 0.12546 |
| 64 | $8.58\,10^{-8}$ | 0.12152 | 0.12445 |
| 128 | $2.11\,10^{-8}$ | 0.12212 | 0.12504 |

The other direction in species space carries most of the energy.
Even in this favourable spatial direction, the small entry alone
gives a misleading answer. The all-angle counterterm result at 128
is close to the **sum** of the rotation and mass results.

## Checks and limits

* Increasing the sideband range to $|j|\le9$ and the Gauss–Legendre
  grid from four angles to eight changed each mid-pulse total at
  $r=64$ by less than $7\,10^{-9}$ relatively.
* A separate calculation of the axial counterterm at $r=64$ alternates
  exact free propagation in momentum space with rotations and momentum
  kicks on a 25-point spatial grid. Richardson extrapolation of the
  symmetric splitting with 1024 and 2048 steps agrees with the adaptive
  DOP853 calculation to within $3\,10^{-8}$ relatively on all four
  active species entries.
* The compensated shear is a calibration. Its target trajectory has
  $q=q_{\rm free}$ and $p=p_{\rm free}-fHq_{\rm free}$. The two adjacent
  sidebands give $Q(r,1/2)=r^3/(16\sqrt{1+r^2})$, reproduced to relative
  error below $10^{-8}$. The code squares the compressed $H$ so that
  the same compensation applies right at the truncation boundary.
  This control has no final scattering despite the large transient.

**Left open.** These periodic tests do not exclude other quadratic
couplings or yield a continuum bound. They say nothing about storing
the code, collecting a distributed probe or interactions outside this
class.
