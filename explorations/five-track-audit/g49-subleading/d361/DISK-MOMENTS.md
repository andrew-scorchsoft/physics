# D361: disk spectral calibration and a protected-moment diagnostic

31 December 2026. Conditional dispersion comparison, not a calculation of the physical instanton half order.

## Exact forward tree benchmark

In SWY [2602.21281v1 §5 (5.3)](https://arxiv.org/html/2602.21281v1#S5), set \(a=\alpha' s,b=\alpha' t,c=-a-b\), with all three expressed in consistent Einstein-frame units (so \(a=\sqrt y s/M_{pl}^2\)). The scalar ordered sum is
\[
B(a,b)+B(a,c)+B(b,c),\quad B(z,w)=\Gamma(-z)\Gamma(-w)/\Gamma(1-z-w).
\]
Take \(b\to0\) AFTER adding the three terms. The first and last have opposite simple poles. Their finite parts sum to \(1/a^2+[\psi(1-a)-\psi(1+a)]/a\). The middle is \(-\pi/(a\sin \pi a)\). The digamma reflection and recurrence reduce the sum to \(-\pi\tan(\pi a/2)/a\). The disk normalised by its leading F4 coefficient is therefore
\[
f(a)=\frac{\tan(\pi a/2)}{\pi a/2}
=\sum_{n\ge1,\;n\;\mathrm{odd}}\frac{8}{\pi^2 n^2}\frac{1}{1-a^2/n^2}.
\]
The second equality is the usual partial-fraction expansion of tangent; the alternating even-level residue is absent in the Abelian forward sum. Its moment measure is a probability distribution \(w_n=8/(\pi^2 n^2)\), \(X_n=R/n^2\) where \(R=y/M_{pl}^4\). It gives
\[
M_j=R^j\frac{8}{\pi^2}(1-2^{-2j-2})\zeta(2j+2),\quad
M_0=1,\quad M_1=\pi^2 R/12,\quad M_2=\pi^4 R^2/120.
\]
This is the actual **perturbative tree** SWY forward moment; it has broad positive support, not a one-mass spectrum saturating Cauchy–Schwarz. In particular \(M_0 M_2-M_1^2=\pi^4 R^2/720>0\). A positivity argument claiming lower F4 and higher D8F4 tree data force D4F4 by saturation fails even at this benchmark.

The coefficient predicted by the corrected log-eta model of D358 in the same forward ratio is \(\pi E_0(\tau)/2\), with charge-one complex Fourier coefficient \(\pi e^{-2\pi y}/2\) in Planck units. Its tree term is exactly \(\pi^2 y/12\), independently of the one-loop matching.

## A sharp signed charged-moment test

Assume an absorptive spectral representation of a crossing-even forward amplitude with a common cutoff/subtraction, whose protected lowest moment is independent of the axion over the full period, and that the Fourier moments converge. Use a nonnegative axion-average measure \(\nu_0(dx)\) in the variable \(x=s'^{-2}\) and its charge-one complex Fourier signed measure \(\nu_1\). Positivity at each axion gives \(|d\nu_1|\le d\nu_0\). Protected lowest charge-one moment gives \(\int d\nu_1=0\). For every real \(b\),
\[
|\int x\,d\nu_1|=|\int (x-b)\,d\nu_1|\le\int |x-b|\,d\nu_0.
\]
The strongest bound from these two relaxed constraints is the minimum over b (a median of \(\nu_0\)). For a real signed measure it is sharp: choose sign(x-b) on either side and a suitable coefficient in [-1,1] on the median atom to balance the total mass. A positive **full** axion-dependent measure with only Fourier pair ±1 requires the stricter \(|\nu_1|\le\nu_0/2\), so the construction saturates half the relaxed bound in that class. The relaxed bound need not be saturated by a positive density with specified higher Fourier data.

At the *tree* normalised benchmark the median is \(R\) since the first pole carries \(8/\pi^2>1/2\) of the F4 moment. Hence the relaxed charged bound is \(R-M_1=(1-\pi^2/12)R\). A signed first Fourier contribution with nonzero higher moment and vanishing lowest moment demands compensating positive and negative pieces in the dispersive measure. Any calculation assuming an independently nonnegative charge-one absorptive measure would force \(\nu_1=0\) and contradict the observed nonzero leading local coefficient, **if** this common dispersion representation is valid. This is a useful diagnostic of missing interference or subtraction, not a positivity proof of the physical coefficient.

More generally if charged moments \(\int x^j d\nu_1=0\) for selected protected j, subtract any polynomial in those powers to bound the unknown moment by the L1 approximation error against \(\nu_0\). A saturated bound requires special support or exact equality, not merely known perturbative asymptotics.

## Scope

The actual D3 four-open amplitude has massless open and bulk intermediate states. D358 OPEN-THRESHOLD gives the neutral open and reducible bulk logs at p8 from the protected lowest couplings. A charge projection can eliminate those logs under a common axion-independent physical scale, if all contributing massless channels are exhausted. Arbitrary finite, axion-dependent matching or high-energy arc terms can shift a local coefficient without a dispersive moment; positivity for a hard-subtracted Wilsonian coefficient does not follow automatically. The tree delta poles model is not an assumption of a nonperturbatively stable string spectrum. The estimate grows as y, so does not force vanishing of an exponentially small sqrt(g) correction. It supplies a calibrated falsification test and a concrete measure of why global positivity alone is unlikely to decide the half order.

Reproduce exact zeta/moment identities, finite b cancellation and sharp signed example with check_disk_moments.py. The tangent partial fraction, classical moment inequalities and median argument are known elementary mathematics; this is their specialised forward D3 diagnostic, not a priority claim or experimental result.

Cold audit (independent Dot reviewer): the tree gamma cancellation, zeta moments, positive variance, median extremiser and factor-of-two caveat were reproduced. The F4 charge-one moment requires the **separate** vanishing or known value of the order-s² arc; convergence of the order-s⁴ dispersion is weaker. In the actual massless neutral continuum, ρ₀∼s⁴ means the positive envelope ∫x dν₀ diverges logarithmically even though the signed charged moment can converge. Thus a finite median bound requires a genuine gapped/cut-off positive residual and a matched removal of the low-energy part, or an additional infrared-aware bound on |ν₁|. No finite bound on the actual instanton coefficient follows from the tree median alone.
