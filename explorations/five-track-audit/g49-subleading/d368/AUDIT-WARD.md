# Independent challenge of the D368 all-n displacement ladder

31 December 2026 · native Dot, independent of the WARD-ASYMPTOTIC calculation. **PASS under its exact hypotheses**, with no physical half-order decision. I tried to defeat the trace kernel, the little-group weights and the soft-momentum recursion, then performed separate exterior-algebra tests. No specialist review.

## 1. The kernel and its assumptions

On ordinary commuting six-vector coordinates q is a nondegenerate quadratic. Writing B for its associated symmetric bilinear form, D is the paired mixed derivative in the six-coordinate anti-diagonal basis. Directly differentiating one factor of q gives

    D(q f) = q D(f)+(3+deg(f)) f

for homogeneous f. Iterating proves the stated coefficient k(k+m+2) for q^k H_m with D H_m=0. Since each trace power is acted on by a nonzero coefficient, induction gives the trace decomposition and D² kills precisely the first two traces. Equivalently the dual polynomial pairing identifies the harmonic homogeneous space with the span of powers of null covectors: by irreducibility and nondegeneracy, homogeneous polynomials vanishing on that null cone are precisely multiples of the dual quadratic. This confirms the kernel argument without a numerical assumption about a generic covector.

A complex null two-form in four dimensions has Pfaffian zero, hence rank at most two. In a basis where a nonzero null form is proportional to $\theta^0\theta^1$, each polarised harmonic power uses only flavours 0 and 1. The single q in the second trace family introduces at most one occurrence each of flavours 2 and 3 in the entire polarised seed. Two dotted-spinor differentiation components per flavour are required by Qbar⁸. Both cases therefore vanish as full exterior polynomials. The proof is valid before the on-shell momentum constraint and before inserting δ⁸Q. It does **not** apply to a seed containing bulk eta, since Qbar can then acquire additional derivatives in the missing flavours. Ordinary polarisation before replacing x by Grassmann bilinears is essential; setting all legs equal *after* substitution would be false.

## 2. Little group and physical soft theorem

I checked LSWY v3 [Eqs. (2.5)–(2.12) and (2.47)](https://arxiv.org/pdf/1503.02077v3). On each open leg $\theta_i$ has the same little-group weight as the dotted spinor. The seed contains two θ on every leg, hence weight minus two; both Q and Qbar insertions carry net little-group weight zero because each derivative has the opposite weight to θ. Taking $\delta^8 Q$ and Qbar⁸ contributes four plus four powers of the simultaneous physical momentum scaling. The degree n−4 in the transverse covector contributes n−4 further powers at fixed background normalization. Thus these are p^(8+n−4) contacts, not an independent p8 tower with arbitrarily many differentiated photons. The construction is polynomial, and its preserved supersymmetry follows from the Q/Qbar anticommutator on the supported parallel momentum constraint. No inverse spinor bracket is introduced.

Equation (2.47) is the leading single-soft NG scalar relation proportional to the **total** transverse bulk momentum, with the external scalar normalization $\sqrt{g/T}$. This factor is the same for each additional scalar at fixed background, absorbed in V. In a physical soft limit both open spinors can be chosen to scale as p^(1/2); the scalar has zero component little-group weight, so no spurious soft factor is produced by this choice. The open soft leg cannot contribute transverse bulk momentum. Extracting its two θs after Qbar has dropped the vanishing soft derivative gives the polarisation $\partial_e P_n/n$; δ⁸Q then is exactly the hard factor. Differentiating the claimed D² equation gives the required binomial recursion for **every** soft polarisation. There is no extra combinatorial n! from polarisation if the diagonal polynomial convention is maintained.

The identity applies to this local homogeneous deformation and the stated leading scalar-soft equation; it does not assert that a full brane-bulk amplitude has no exchange residues or subleading soft requirements. Enhanced soft relations from the broken Lorentz generators, Goldstino relations, mixed bulk eta and charge-specific matching of the complete physical amplitude are not proved. The CPT image is at opposite charge, not the same positive-charge bottom/top comparison. These qualifications matter: this is an absence-of-obstruction result for a single class, not a classification of all nonlinear local D3 invariants.

## 3. Independent tests and a falsifier

`check_audit_ward.py` independently solves the six-coordinate trace equation at each n, without importing the reported coefficient recurrence. It expands ordinary polynomials into symmetric n-linear seed tensors using inverse multinomial coefficients and substitutes ordered Grassmann pairs by bit masks. Generic non-proportional integer dotted spinors then act by eight exact left derivatives.

For n=5,6,7,8 it tests the full exterior residual at each of the six scalar directions for both a rank-two and a rank-four covector. The base projected four-open polynomial is nonzero. Deliberately dropping the n=6 Pfaffian correction while keeping its leading q²W² term causes a nonzero soft residual; this is not a test which would pass an arbitrary symmetric seed.

The general trace proof, rather than extrapolation of these finite checks, supplies the all-n conclusion. The remaining physical half-order and all other nonlinear Ward identities stay undecided.
