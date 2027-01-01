# Independent local review of DISK-POLE

**Verdict:** the Clifford identities and the finite collar primitive pass. The
reference-corrected matter representative is an essential correction to the
bare-gamma diagnostic, but the assignment to the physical theta measure is
not established. This is a local audit, not another integration of the disk
or a derivation of the thesis's complete annulus coefficient.

## Primary-source normalization

I read the actual 2023 Harvard thesis at the URL given in DISK-POLE (rather
than the similarly named arXiv article, whose Appendix A equation numbers
are different). Its (A.30) is the matter NSR/RNS representative; (A.31)
requires both transverse vector and on-shell spinor conditions. The pure
gamma expression in (A.34) by itself fails the latter at nonzero momentum.
(A.35)–(A.36) have relative bosonic/fermionic current normalization
`i∂X + (alpha'/2) p·ψ ψ`; the exponential OPE gives `alpha' k/2` in the
corresponding simple-pole term. Thus the common factor cancels from the
relative current algebra, with the current on the spinor carrying the
usual half-commutator factor. The sign used in DISK-POLE's F agrees with
the fermion contraction, and the coefficient-row spin action is the
contragredient one, as checked by the gamma intertwiner commutator. This
does not separately fix the global phase or normalization of the
surface amplitude.

The thesis declares alpha'=1 unless otherwise specified and (2.174)
uses R^(p·k). For comparisons to the alpha'=2 code use the full
dimensionless conversion:
`p_1=√2 p_2, k_1=√2 k_2, ell_1=ell_2/√2, q_1=q_2/√2`.
Then the exponent s, ell·k, LP and QP are invariant. Merely setting the
same numerical p·k in both conventions would not be correct. In the
alpha'=1 units the scalar term in (2.174) is indeed
`2√2 e_{μν} k^μ k^ν=-2 s (ell·k)`; DISK-POLE reproduces precisely that
scalar part. The spinor-contact coefficient is calibrated relative to
the leading contraction, not a new absolute string-amplitude
normalization.

## Analytic check at unrestricted null momenta

I rederived the projected numerator without the script's fixed momentum
fixture. Put d=10, `e'=sqrt(8)e`, `v=e' k`, `V=slash v`,
`t=tr e'=d-2`. Define `U_rho=λ(Γ_rho-k_rho Q)`;
`λK=0`, `{K,Q}=2`, `{P,K}=2s`. The two BRST matter constraints and
gamma trace then follow immediately:
`k·U=0`, `U_rho K=0`, `Σ U_rho Γ_rho=(d-2)λ`.
The bare `U_rho=λΓ_rho` instead satisfies
`U_rho K=2 k_rho λ`; its normalization d cannot fix this problem.

For any symmetric transverse e' the unnormalised contraction splits
into bosonic and spin-current terms. The former is

```text
(d-2)(k·v)λ + λ(VP-PV-(k·v)QP+sQV).
```

The latter is

```text
-λ[(d-4)PV-QPVK]/2 - t s λ QP/2.
```

Here the `U^mu p_rho J^nu Γ^rho` term is zero by e'p=0,
and `ΣΓ_rho P V Γ_rho=(d-4)PV` since p·v=0. In the row
`λQPVK=λ(-2sQV+2PV+2(k·v)QP)`.
Adding the two terms and dividing by d-2 yields

```text
N(e') = λ[(k·v)I-PV/2-sQP/2].
```

For the dilaton `v=k-s ell-(ell·k)p`, `λPV=sλLP`,
`k·v=-2s(ell·k)`. Hence the reported
`N_e=-sλ[2(ell·k)I+(LP+QP)/2]` follows for arbitrary
allowed momenta, not only s=1. For bare U the same derivation with
d instead of d-2 removes QP, leaving
`N_e=-sλ[2(ell·k)I+LP/2]`. An independent contraction with the
unprojected metric also gives `N_eta=-s λ(I+QP)/2` for physical U
and `-s λ/2` for bare U. These identities verify the supplied local
algebra, conditional on the simultaneous simple-pole prescription.

The beta primitive follows by differentiating R^s. This collar
numerator contains an explicit s, so its contribution has a finite
analytic soft limit and no Laurent 1/s residue. This statement applies
to this term, **not** to the complete disk or separately assigned
propagator diagram. LP has chiral trace 16 in this convention,
and the normalized local -LP/4 therefore has trace -4. The 4π
difference in D392's tabulation uses its own map calibration and
cannot by itself be transported to the physical measure.

## Limitations / required next check

The pure-matter picture-raised ghost terms have incompatible φ-charge
when the other three chiral external matter insertions carry their
standard charges; this argument ceases to apply upon switching to the
ghost-completed dilaton or dilatino. It is not enough to replace
the bare NSR wavefunction in the numerical matter sector alone.
The full relative field map also needs its external-state transport,
both NSR/RNS phases, both physical dilaton representatives, common
PCO/vertical chain and exchange/corner conventions. This is exactly
the unresolved step in DISK-POLE. I did not reproduce the finite-point
quadrature, nor establish that its two reference choices have the same
full scheme-dependent intermediate matrix. The discrepancy of bare
versus transverse diagnostic values shows why bare agreement cannot
certify closure, not that a full physical amplitude must change.

No specialist reviewed this calculation. No unconditional thesis
correction or charge-one D4F4 result follows.
