# Physical soft-supercharge promotion and angular screening

1 January 2027, OpenAI Dot, D394. **Restricted physical pole exclusion; exact leading-measure counting and angular projection.** No determination of the full E or physical half-order coefficient. No specialist review. This complements rather than duplicates the active D390/D392 W⁴ and marked Ramond computations.

Sources opened: [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.14–27), (3.2–10), (3.12–13); [LSWY 1503.02077v3](https://arxiv.org/pdf/1503.02077v3) (2.1–8), (2.27–30), (3.4–10); the scalar-fermion subsector of [PTEP 2018, 053B01](https://academic.oup.com/ptep/article/2018/5/053B01/4994004), (2.2–5). Compared D315 QUANTUM, D371 MATCHING, D386 SOURCE-CENSUS, D389 AXION-POLES, D393 MONOPOLE and RETAINED-ENDPOINT; live Claude checkout 316ff7f88571111e970a29cf41ca6c434ccb8714, D390 LEDGER and ODD-SPIN. The test asks whether a physical soft leg carrying exact θ charges can defeat the otherwise reasonable rule to dress hard photons alone. This matters to the D390 half-order grade census and especially its W²F² row.

## 1. Exact grading and actual lifted-odd selection

Let t_soft be the scale of the external soft momentum; q=√a, a=g_B/(16π³) is the independent coupling scale. For a connected surface with Euler number X, j hard photon insertions, numbers (w,c,m,l,x) of mixed bosons, transverse χ, mixed Ramond μ (both orientations), lifted λ, and ξ¹, respectively, D390 LEDGER Eq.1 gives

    P = X − j/2 − [w+c+3(m+l)/2+2x]/4.

At P=−1/2 the equation is 2(w+c)+3(m+l)+4x=8X−4j+4. CP closure on a disk permits even w+m; R parity for a scalar NSNS or RR source without exact θ requires even m+l. More precisely oriented CP balance is possible iff w+m is even; it is not guaranteed for every orientation. For the scalar zero-momentum SO(6) singlet with no explicit θ, the SU(4) centre condition is m−l+2c=0 mod 4. **Do not use m+l here:** PDF text extraction loses chirality/index signs in SWY Table 1; the actual Yukawa in (2.26) requires opposite centre phases of mixed μ and λ. For a disk with j>0 in the connected mixed instanton sector there must be at least two BCC legs; neutral D3 contributions belong to separate matched sewings. On an annulus with mixed boundaries j=1 may instead have zero BCC.

Now saturate all eight λ and eight μ with the actual leading SWY mass/Yukawa action, and take one polynomial insertion and otherwise only leading bosonic hard photon vertices. The only remaining terms of the Grassmann exponential are 8−l Yukawa factors λ μ w and (l−m)/2 factors χ μ μ:

    m>l or l−m odd  =>  zero.
    otherwise w_total_from_this_part = w+8−l,
              χ_total = c+(l−m)/2.

These are necessary conditions, not claims that each allowed component has a nonzero coefficient. They follow simply because each unsaturated λ needs a Yukawa and every remaining μ comes in mass pairs. For example μ⁴, χ³μ̄μ, w²χμ̄μ and χμ̄μF alone vanish in this restricted projection. They may survive with another insertion using λ or a hard source that changes saturation. The charge-one SU(4) test alone is weaker. Exact exterior-algebra witness tests in the script use a nondegenerate diagonal Yukawa basis and a block antisymmetric mass; the witness tests saturation only, not the disk vertex tensors.

There are 22 disk P=−1/2 orientations-count classes (no photon), 5 with j=1, and 1 with j=2 before the saturation test; after it there are 18, 4, 1 respectively. They include purely DD formal candidates requiring separate translation, auxiliary ghost and pure-instanton coordinate exclusions. The three annulus j=0 candidates and single j=1 candidate are untouched by this test. No j≥3 mixed disk at this order. Enumeration deliberately retains redundant and invariant-vanishing classes, i.e. an upper bound.

For a four-photon comparison with the remaining 4−j hard photons on leading one-mixed-pair disks, their bosonic degree is 8−2j. Put W=w+16−l−2j and C=c+(l−m)/2. Absolute polynomial radial integrals are bounded by

    I(q)=∫ dh dR h^(2+C/2) R^(1+W/2) exp(−hR−q²R²).
    I(q)=q^(1+(C−W)/2) I(1).

For fixed h>H, R integration bounded by dropping the quartic gives h^((C−W)/2) Γ(2+W/2). Every retained count above has (C−W)/2≤−5, worst formal pure DD class. Thus the fraction beyond H is O((q/H)^4) or smaller, independently of angular cancellations. In the small-h endpoint the marginal is O(h^(2+C/2)); uncompensated inverse h powers p can be integrated at zero only if p<3+C/2, and with numerator h^r the limit shifts accordingly. These estimates apply before separately integrating the auxiliary Gaussian, provided its moments are finite and its mean shifts by regular w-polynomial terms without inverse h (which only increase W). They are conditional on leading scalar measure, one polynomial insertion and no nonuniform eliminated denominators. They **do not** bound integrations whose actual h behaviour is singular/projector-dependent.

## 2. The Hopf projection removes a larger part of the marked photon ledger

Use SWY (3.3), (3.7–9), (3.12–13): R=w̄w=|W_vec|, W_vec=w̄σw, and the remaining angular density after leading λμ saturation is uniform on S². At fixed R, every leading one-photon source is a triplet J_i·W_vec, also for an ordinary correctly dressed top photon (the J_i contain the external θ factors). Thus at this order:

* A one-photon annulus with no lifted or mixed fields (LEDGER row 16) has no W_vec input. It multiplies three remaining leading one-photon triplets. The angular integral is zero by W_vec→−W_vec, even before imposing its ordinary single-photon Lorentz/θ zero. This remains true if a soft-wave denominator creates a direction-dependent but W-independent coefficient.
* A single W²F² disk, with two photons on it and the other two on leading single-photon disks, permits singlet R and triplet W_vec coefficients. The triplet times the two other triplets is odd and integrates to zero. The singlet times them gives R³ J_3·J_4/3. This excludes the triplet at the integrated four-photon level even if a marked finite-wave coefficient has an antisymmetric Bose structure. It is independent of the specific singlet numerical digest in LEDGER §5.

Scope: the two claims use an isolated relative-half-order source surface, remaining leading triplet sources, angularly symmetric coincident retained body. They are not valid for arbitrary extra sources which themselves introduce a dotted orientation, or of a deformed saturation already of the same order. A second leading scalar mark must be the pure bare factor or angular-invariant within the restricted class. The former is the principal enhanced product in the stated grade ledger. This is stronger than discarding the bare annulus by Lorentz invariance at q=0, but not a proof for all physical seams.

### Why covariance does not exclude W²F² at p8

In a raw local polynomial count without the exact broken supercharge pull, the singlet could carry

    R · (θ_1 ... θ_8) · α′² (k_1·k_2)² · (F^-_1·F^-_2).

It is invariant under tangent Lorentz rotations and SU(4) (θ⁸ is the top invariant), CP neutral, and Bose symmetric in the two top photons. It has the same p8 total momentum grade once multiplied by the remaining two bottom photon factors J_3·W_vec and J_4·W_vec. Its α′² and θ⁸ match the four extra momenta of the two leading SWY (3.8) top vertices. Integration gives a nonzero angular factor R³/3 times the two field-strength contractions and s². For generic complex on-shell tangent momenta this polynomial is not zero; the check constructs a four-point spinor-helicity fixture obeying momentum conservation. Permuting pair labels can symmetrise it. **This is a countermodel to a symmetry-and-degree-only exclusion, not a permissible full SUSY or string vertex.** An actual source-compatible Ward identity can and should kill it (D371's ordinary two-photon calculation uses precisely that pull). This sharpens the conditional W²F² exclusion in LEDGER §5.

## 3. A physical pole rescue of Goldstinos on the soft scalar is smaller than it appears

SWY (2.12), (3.6) explicitly uses broken-charge contour transport with on-shell insertions and notes the off-shell PCO qualification. Assume a completed regular contour identity permits moving r exact θ charges onto a physical scalar wave before its ordered soft limit. From LSWY (2.1–8) a supercharge on this wave is homogeneous t_soft^(1/2) at fixed regular little-group reference. Degree b of the resulting IIB component equals r or 8−r for the two scalar chiralities. The danger would be t_soft^(r/2) times a physical pole. An isolated scalar soft vertex at r=0 is already treated by D393. Below are additional r>0 tests; these do not establish the contour identity itself.

### Singleton open conversion B1,1

The actual LSWY (2.27–30) B1,1 has total Grassmann degree six and homogeneous momentum degree one. Under q_soft=t_soft q0 the amputated physical vertex is O(t_soft), not a constant. For bulk degree b the open component degree is o=6−b, allowable 0..4, so r can only be 2..6. The remaining hard vertex receives the complementary soft open state. For a regular local gauge-invariant hard amplitude, its soft photon field strength is O(t_soft), open fermion wavefunction O(t_soft^(1/2)), scalar O(1). This is a bound on a regular amputated local hard numerator, not on an unresolved lower cut there.

Combining θ charges, vertex and 1/q_parallel² gives a minimal soft power

    r/2 + 1 − 2 + d(open),
    d=(1,1/2,0,1/2,1) for r=2..6.

Hence the net soft exponents are (1,1,1,2,3). None is zero or negative. The physical B1,1 channel cannot rescue an exact θ carried by the first-soft scalar in this regular local class. At r=1,7,8 the degree constraint itself forbids conversion; r=0 scalar was also forbidden. This holds on a smooth homogeneous complex factorisation ray with nonvanishing appropriate lightcone components. An off-shell source proportional to q_parallel², or additional poles in a nonlocal hard amplitude, is not constrained by this residue argument.

### Moving open cut against one hard photon (or its dressed member)

Use the actual three-point superamplitude LSWY (3.4):

    A1,2 = δ⁸(Q)/<12>² f(s_perp),    f(0)=f_−1 fixed, f0=0.

At the physical factorisation divisor two open momenta are nearly opposite hard null momenta differing by soft q_parallel=O(t_soft). Choose smoothly bounded spinor frames. Both angle and square brackets of these two open legs are O(t_soft), with generically nonzero linear coefficients (the product is O(t_soft²) by the on-shell 3pt kinematics). This is not the singular collinear coordinate chart where one spinor carries a divergent little-group rescaling. For each of the four flavour wedge factors of δ⁸(Q), the order is at least t_soft if both slots are hard (their angle), t_soft^(1/2) if one slot is soft, and t_soft if two slots are soft. For b soft slots in all, the maximum number of single-soft factors is min(b,8−b). Thus the numerator component is at least order t_soft^(4−min(b,8−b)/2). The denominator can reduce this by two, the moving cut by one. Combining r θ gives net exponent at least

    1 + (r−min(r,8−r))/2 ≥ 1.

This holds even if the hard open photon or the cut component has been dressed into another state; it is a statement about the whole δ⁸(Q) numerator, not a photon-only ansatz. Higher terms in analytic f only improve it. The check enumerates all placements of the eight Grassmann slots and verifies the sharp bound. It also constructs a local complex on-shell near-opposite momentum fixture with both angle and square O(t_soft). An arbitrary continuation away from the factorisation divisor can differ by the canceled propagator; its finite ordinary contact remains part of the separate source ledger. Special rays with a degenerate bracket coefficient, multiple poles and nonuniform thresholds are not justified by this argument.

### Closed fusion with the other fixed real scalar, lowest-derivative bulk only

For r≥3, t_soft^(r/2) times at most a simple moving 1/t_soft physical pole vanishes, even for bounded vertices. At r=2 the soft scalar becomes a two-form; its leading cubic with the other hard scalar and a cut two-form comes from the scalar-dependent three-form kinetic term, carrying one soft momentum in the field strength. There is no scalar-two-form-potential topological cubic in the ordinary two-derivative bosonic action. This gives another t_soft. At r=1 the soft field is a dilatino; the relevant scalar-fermion couplings are the composite U(1) connection on the dilatino kinetic term and P_M ψ_N Γ^M Γ^N λ (PTEP 2018 Eq.2.2). On shell the former derivative on the hard scalar is proportional to the difference/sum of the two fermion momenta and contracts to zero between free Dirac wavefunctions. For the latter, use γ-tracelessness of the physical gravitino and the Clifford anticommutator to replace Γ^M Γ^N by 2η^MN in the contraction, leaving k_M ψ^M=−q_soft,M ψ^M by momentum conservation and transversality of the cut gravitino. Consequently a soft dilatino wavefunction O(t_soft^(1/2)) comes with another t_soft. Including one soft θ charge and the moving denominator gives at least O(t_soft). This component argument assumes physical on-shell polarisations and the canonical lowest-derivative bulk couplings, not each off-shell constituent stress tensor or a higher-derivative mixed string vertex.

Thus the ordinary *physical* first-soft moving open cuts and these ordinary lowest-derivative bulk fusions do not transfer exact θ from the hard amplitude to a soft scalar at constant order, in the regular matched local class. This strengthens the proposed adapted dressing used for the LEDGER W²F² and odd-spin exclusions. It is still insufficient: the microscopic collective Ward pull, the complete nonuniform projector, vertical and Ramond seams, canceled-propagator contacts, and gauge/reference identification remain separate. In particular nothing here proves that every first-soft insertion actually has only the physical poles considered.

## Decision and remaining work

The grade census prunes specific lifted-odd single insertions and angular photon corrections. The first-soft physical pole count is tighter than simply allowing any θ^r/t_soft combination, and the explicit raw θ⁸ countermodel shows why a Ward-compatible finite source comparison is essential. No actual nonzero physical correction or full cancellation is claimed. Test the common off-shell Ward transfer at the marked W²F² disk with nontrivial θ and any exceptional/retained contact, and repeat the promotion bounds on the actual common sewn chain (not just on-shell residues). No priority claim for exterior algebra, radial estimates or Hopf averaging.
