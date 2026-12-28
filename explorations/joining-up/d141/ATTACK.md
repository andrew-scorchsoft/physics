# D141. Trying to transfer through a moving shell

**Failure test set before running.** Look for non-decaying transfer of a fixed
low oscillator to a probe with bounded **total**, vacuum-subtracted energy
throughout. Try a static derivative grating with a virtual excursion, a travelling
grating tuned to the difference frequency, an exact cancellation of squeezing
for the chosen oscillator, and a grating grazing the diameter of the cutoff ball.
A bounded-energy high-frequency mixer would challenge an argument discarding
all controls outright. It only challenges the receiver conjecture if it also
transfers a fixed input. The tests below use a three-dimensional periodic box
as a diagnostic, so even a success would need a compactly supported version.

**NUMERICAL.** None of these tests passed. The strongest false positive was a
travelling grating giving a fixed return and no vacuum excitation at all in
the selected block. At cutoff 64 the *other* blocks cost over 700,000 mass
units on average. A second grating near twice the cutoff mixed high modes
almost for free, but could not reach the fixed input.

## Model and readout

Run `python attack.py` in this directory with NumPy and SciPy. Take six real
unit-mass fields in a periodic cube of side $2\pi$, grouping them into three
complex pairs $S,P,X$ (real and imaginary parts are separate canonical
fields). Couple $Q=(S+P)/\sqrt2$ to $X$. The difference $(S-P)/\sqrt2$
propagates freely. The perturbation in Fourier space is

$$
f(t)\sum_{k,\ell}\operatorname{Re}\left[
 e^{-i\nu t}(h\,p_{X,\ell}^*p_{Q,k}+v\,X_\ell^*Q_k)\right],
\qquad \ell=k+d e_z,\quad |k|,|\ell|\le L .
$$

Use orthonormal Fourier modes. These are local density controls before
projection. The shift comes from $e^{idz}$, the factor $\ell_z$ from
$i(\partial_z X)^*$, and $k_j\ell_j$ from a derivative on each field.
All raw coefficients stay bounded. Complex notation lets the grating shift
in one direction with its adjoint reversing the move. Each retained pair
gives a closed block. Unmatched modes are free. The script sums all blocks,
including both circular polarisations, counting transverse degeneracies.

Let $a=\sqrt{1+|k|^2}$, $b=\sqrt{1+|\ell|^2}$. In scaled variables the
kinetic and potential couplings are $h\sqrt{ab}$ and $v/\sqrt{ab}$. Count
the squared moduli of both off-diagonal frequency blocks weighted by the
output frequencies for the vacuum energy. Measure return at $t=1$ by
$|\alpha_{QQ}(0,0)-e^{-i}|/2$, the positive-frequency amplitude reaching
the same low oscillator in $P$ from $S$. It is one transfer diagnostic.
It does not determine the full probe channel.

## Attacks

Set $d=L$, $w=\sqrt{1+d^2}$ and $r^2=k_x^2+k_y^2$, except for the last test.

* **static** uses $g=0.6$, $v=g\ell_z$, $h=\nu=0$. The derivative allows a
  low input to visit a high mode and return through the same coupling.
* **tuned** uses $g=0.6/\sqrt{w}$, $v=g\ell_z$, $h=gd/w$,
  $\nu=w-1$. This puts the selected pair on difference-frequency resonance
  while matching its two scaled couplings to suppress vacuum excitation.
* **axial** adds $h(r^2-k_z\ell_z)$ to the tuned $v$ to compensate the
  kinetic term for nearly opposite axial momenta.
* **/E** reduces all perturbation coefficients of static by $L$ and of
  tuned and axial by $L^2$. These are trial scalings, without optimisation.
* **fast** changes only the static frequency to $\nu=L^3$.
* **graze** uses $d=2L-4$, $h=0.6$, $v=h(1+r^2-k_z\ell_z)$ and $\nu=0$.
  The two shifted balls intersect only near opposite poles. On the central
  plane of this intersection $v=hab$. This favours nearly passive mixing.

With a rectangular pulse of duration one, the script removes the drive
phase by rotating $X,p_X$ by $e^{i\nu t}$. It diagonalises the constant
four by four generator, integrates the squared exponential sums over the
pulse and estimates a ceiling on energy at **every** time using the triangle
inequality on each sum. The ceiling can be loose. Values are floating-point
estimates. At $L=8$ a separate DOP853 integration of the unscaled lab-frame
Hamilton equations agreed on all final matrix entries and all block mean
energies to within $2\times10^{-11}$ in absolute value.

| Pulse | Mean energy, $L=8$ | $L=16$ | $L=32$ | $L=64$ | Energy ceiling, $L=64$ | Return, $L=8$ | Return, $L=64$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| static | 15.35 | 67.49 | 275.8 | 1119 | 2288 | .0870 | .0938 |
| static/E | .235 | .261 | .268 | .273 | .555 | .00131 | .0000218 |
| tuned | 239.8 | 3497 | 48938 | 713770 | 19761000 | .0860 | .0873 |
| tuned/E | .0535 | .0493 | .0423 | .0358 | .0971 | 2.16e-5 | 5.36e-9 |
| axial | 5.18 | 62.96 | 732 | 7940 | 16960 | .0860 | .0873 |
| axial/E | .00118 | .000896 | .000663 | .000457 | .000950 | 2.16e-5 | 5.36e-9 |
| fast | .00660 | .00175 | .000447 | .000113 | .000225 | 2.04e-5 | 5.34e-9 |
| graze | .0294 | .00110 | 4.78e-5 | 2.78e-6 | 8.18e-6 | 0 | 0 |

For graze the amplitude from $Q$ at $k=-de_z/2$ to $X$ at the opposite
pole was one to numerical precision at $t=\pi/(2ha)$ for each cutoff.
The input momentum here moves with the cutoff. The exact low mode has
no partner. This test warns against trying to show that **all** high-mode
mixing becomes weak.

## Smooth switching and limitations

To check whether the square edges drove the rising costs, repeat with
$f(t)=\exp(1-1/[4t(1-t)])$ inside $(0,1)$ and zero outside, integrating
directly in the lab frame. At $L=8,16,32$ the mean energies were
6.94, 20.2, 70.7 (static), 144, 1898, 23396 (tuned) and 2.68, 38.2, 406
(axial). Corresponding returns at 32 were .0456, .0324 and .0324. The
selected block alone cost less than $10^{-25}$ in both resonant tests.
Graze gave mean energies .0158, .000261 and .00000943 with zero return.

These examples do not test a sequence of gratings routing a low mode
through several intermediate scales. Nor do they implement compact spatial
support on $\mathbb R^3$. The question left by the numerics is whether
the cost across the full angular range controls the *first* transition out
of low modes even when the receiver can then mix high modes cheaply.
