# D345 independent analytic check of dynamical-oscillator trace asymptotics

31 December 2026. The annulus investigator derives a connected geometric λ⁸ oscillator trace at J=0 from the type-IIB light-cone boundary-state dynamical supercharges, with the odd winding sum below. This note checks the exact trace's asymptotics by an independent modular method. The physical assignment, normalization, and quantum BV transfer are separate questions; see the annulus report. No human specialist review.

Consider (t here is **closed cylinder length**, not √g)

    O(t)=Σ_{n,m≥1} n² m³ [1−(−1)^m] exp(−2πtnm).

Let E2 denote the ordinary Eisenstein series and D=q d/dq, q=exp(−2πt). Because n²m³=(nm)²m and the odd-m divisor sum is 2Σ_{m odd}m q^m/(1−q^m),

    O(t)=2 D² F(t),
    F(t)=Σ_{m odd} m q^m/(1−q^m)
        =[2E2(2it)−E2(it)−1]/24.

The exact modular anomaly E2(it)=−t⁻² E2(i/t)+6/(πt) cancels between the two terms. Thus

    F(t)=[t⁻²(E2(i/t)−½ E2(i/(2t)))−1]/24.

As t↓0, F(t)=1/(48t²)−1/24+O(t⁻² exp(−π/t)), with derivative bounds from the absolutely convergent dual q-series. Since D²=(2π)⁻² d²/dt²,

    O(t)=1/(16π²t⁴)+O(t⁻⁶ exp(−π/t)).

All intervening power terms, including t⁻³, are absent. Independently the Mellin transform for Re s>4 equals

    ∫ t^(s−1)O(t)dt =
      2 Γ(s) (2π)^(-s) ζ(s−2)(1−2^(3−s))ζ(s−3).

At s=4 its residue 1/(16π²) matches the modular result. The potential s=3 pole from ζ(s−2) is removable: with the (2π)^(-s) factor stripped, its value is −2 ln2. This is a known Eisenstein-series identity applied to the proposed physical spin trace. It is stronger than a finite-level numerical fit.

For a six-transverse closed massless heat kernel, the separated position integral multiplies the closed-cylinder trace by t⁻³ exp(−a h/t) with fixed positive a in the physical separation convention. The leading t⁻⁴ term gives Γ(6)/(a h)^6 up to the known overall coefficient; a t⁻³ term would give h⁻⁵. The exponential modular remainder is integrable and analytic throughout a neighbourhood of h=0 after splitting at t=1; the large t trace is exponentially suppressed and its derivatives in h are bounded. Thus **if** the physical connected all-eight source reduces to this dynamical trace with this measure, its relative h correction is zero, not merely small. The geometric cylinder's disconnected lower-spin products and neutral normalization also have to be kept, and conversion to the physical common projected SWY source and joined subtraction remains necessary.

The companion check_odd_mellin.py uses the independently summed odd-winding trace and exact modular differentiation at six t values and checks the removable Mellin pole at both sides. It is a check of the trace expression, not an independent proof of the physical supercharge insertion.
