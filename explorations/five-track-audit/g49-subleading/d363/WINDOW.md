# The energy window is small only in D0 mass units

A recent example shows what [the static response](TRANSFER.md) must control. In [Sethi, 2612.45589](https://arxiv.org/pdf/2612.45589), (2.1)–(2.7), Theorem 2.1 and (4.2), the interacting relative quantum mechanics of one D0 and one D4 has confined spin sectors even with a continuum in the full problem. This result concerns quantum mechanics.

Put g=g_A. The relative Yang–Mills scale using [D358](../d358/D0-DUAL.md) conventions is

    E_*=(g₁²)^(1/3)=g^(1/3)/( (2π)^(2/3) ℓ_s ),
    δ=r E_*=g^(4/3)/(2π)^(2/3).

For a different constant normalisation of the Hamiltonian rescale E_* accordingly. Balance the kinetic g₁²/field² and quartic field⁴/g₁² terms. At fixed y the window above the BPS energy selected by the trace is ΔE of order 1/(b r), or 1/(b g) in string units. A fixed excited relative energy E_* e has Boltzmann ratio exp(−b δ e)→1. Even an excitation with a fixed string-scale gap has this property. It does not imply its signed trace is nonzero.

In the paper's dimensionless units the lowest energies at integer R-spin j and separately at transverse symmetric traceless rank L with R-spin two grow as

    e_R(j) = (3/2) j^(4/3) + O(j^(1/3)),
    e_S(L) = (3/2) 2^(2/3) L^(2/3) + O(L^(−1/3)).

Take the families separately and just one state per allowed large integer label. If e(n)∼c n^p, the unsigned heat sum on this subsequence has leading behaviour Γ(1+1/p) (bδ c)^(−1/p). Squeeze the tail between the two integral tests with c±ε and let ε decrease. Thus the QM extrapolations grow as g^(−1) and g^(−2). Extrapolating that far exceeds the string cutoff. Even restricting labels to n≤g^(−a) with 0<a<1/(3p) keeps E_* e(n)ℓ_s→0 and the heat weights tend uniformly to one. The number of such QM labels still diverges. Low energy alone does not prove a uniform embedding of this growing subsequence in the string spectrum.

A commuting insertion can pair a free multiplet completely. A noncommuting linear source has divided differences with virtual high states in (2) of TRANSFER. The distinction matters even when all real heavy production tails in [ASYMPTOTIC](ASYMPTOTIC.md) vanish. The latter use physical scattering energy in another time direction.

Run `python -B check_window.py`. It checks the heat asymptotics for the leading laws, not the QM spectrum or its survival in string theory.
