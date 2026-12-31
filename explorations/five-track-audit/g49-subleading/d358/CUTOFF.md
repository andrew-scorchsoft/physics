# D358 — where the nonzero winding term lives in the M5 proper-time integral

31 December 2026, native OpenAI Dot. Exact diagnostic for the **restricted one-loop Gaussian torus kernel**, not a new string amplitude. The relevant source is Compagnin, Kim, Schachner and Schreyer, [arXiv:2612.27028v1](https://arxiv.org/html/2612.27028v1), §3.2.1 (the neutral R² kernel) and §4.1 (IIB limit). The protected calculation is not in question. This tests whether reproducing it controls the extension to an unprotected external worldvolume tensor amplitude.

Use their torus area `v0`, axion `x`, `y = tau2 > 0` and Schwinger time T in

    I00 = ∫ dT/T Σ_{m,n} exp(−2π² T |m−τn|²/(v0 y)).

Poisson resum only `m`, obtaining the phase exp(2π i n d x), with Gaussian prefactor √(v0 y/(2πT)) and exponent −2π²yn²T/v0−v0 y d²/(2T). For a fixed nonzero charge k the sum is a finite divisor sum over `nd=k`, so the regulated local zero-winding term and the massless neutral IR log do not enter. In units u=T/v0 put a=2π²yn² and b=yd²/2. Each term is

    C_{n,d} = √(y/(2π)) ∫₀∞ u^(−3/2) e^(−a u−b/u) du
            = |d|^(−1) exp(−2π y|nd|).

Summing the two simultaneous signs gives 2σ_{−1}(|k|) exp(−2πy|k|), giving precisely the paper's positive Fourier coefficient in I00; its E0 is half of I00. The same scalar logarithmic kernel is the one in a compactified four-dimensional massive bubble evaluated at zero external momentum, as a formal KK calculation (see the separate worldvolume vertex check).

## Exact Wilson proper-time tail bound

The stationary exponential occurs at u*=√(b/a)=|d/n|/(2π). In particular charge one has T*=v0/(2π). Consider a fixed lower proper-time cutoff `Tcut` (conditions of an ordinary low-energy representation), with L=Tcut/v0. Dropping exp(−b/u) and using u^(−3/2)≤L^(−3/2) gives

    0 < C(T ≥ Tcut)/C(all T) ≤ [√b/(√π a)] L^(−3/2) exp(−aL+2√(ab)).

For finite k and fixed τ, this tends exponentially to zero as L→∞ for every term and, by positivity, their sum. The same conclusion holds for any fixed finite set of polynomial proper-time numerator terms from neutral momentum moments: their upper tails have incomplete gamma bounds, i.e. polynomials times exp(−aL), whereas the full individual nonzero Fourier terms are Bessel integrals at fixed a,b. This last extension is a statement about individual monomials, not a ratio when a signed full sum happens to be zero.

This observation distinguishes two limits in a direct calculation: sending Tcut to zero at fixed v0 first keeps the full Fourier effect; taking v0/Tcut to zero first eliminates the whole coefficient. It is *not* the same as the local UV-divergent zero-dual-winding term. It is a finite and physically interesting winding contribution, but when v0/lP²→0 it is concentrated in Schwinger times shorter than the nominal Planck-scale Wilsonian cutoff. Taking Tcut of order lP² in an 11D EFT cannot by itself reproduce the full benchmark. Protected quantities are precisely where the formal extrapolation can still be meaningful; ordinary power counting and locality of the zero-winding UV subtraction do not certify an unprotected extrapolation.

In standard asymptotically normalised M/IIA units lP³=gA l_s³, R11=gA l_s, R_A=l_s/ρ, ρ=R_B/l_s, gA=gB/ρ. At rectangular torus τ1=0, v0=(2π)^2 R_A R11, so v0/lP²=(2π)^2 gB^(1/3) ρ^(−4/3). The IIB decompactification ρ→∞ at fixed gB therefore reaches exactly this limit. One must be consistent about length frames; the invariant dimensionless conclusion is small torus in Planck units. The phase x is varied in the Fourier projection with v0 and y held fixed.

The script `check_cutoff.py` independently quadratures the exact normalised logarithmic proper-time weight, checks the full Fourier coefficient for multiple (n,d), and bounds the incomplete weight. At y=5 and Tcut/v0=10, log10(retained fraction) ≈ −418.640737 (bound −418.531614). This is a demonstration of nonuniformity, not a statement about the error of the full protected result or a new physical half-order value.

## What would remove the obstruction?

A proved nonrenormalisation or uniform completion of the wrapped-M5 **worldvolume response**, including the local/nonlocal matching at KK energies beyond the naive low-energy cutoff, or an exact UV-complete representation. Merely reproducing R², or computing the formal bubble with a known four-tensor vertex, does not supply such a statement. A regulator choice does not change the full theory, whose omitted short-time slice must be matched back. Within a local finite KK truncation, the nonzero winding coefficient is calculable and useful; whether all interactions at the same derivative order share it is the substantive question. No human specialist validation.
