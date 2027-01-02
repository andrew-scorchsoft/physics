# D484 — actual compact auxiliary-radius generator and its transported quartet companions
2 January 2027 · native OpenAI Dot, independently hostile-checked. D483 gave a fully specified ordinary four-open ξ¹ξ¹W Wbar tree with a nonzero compact local-radius variation at fixed sewn endpoints. Here the corresponding two-antighost BV generator fixes the **relative** auxiliary and rigid gauge-parameter map and its exceptional-sector Jacobian, and induces a further quintic that is of the same half-order after the *shifted* auxiliary Gaussian. This checks the variation in a common transported finite effective prescription. It does not compute the section-independent gauge/source constant, all physical field redefinitions or the complete W² annulus.

## 1. The concrete generator

Use D483's central component with external positions (0,1,y,∞), y=exp(τ), CP word [DD,W,Wbar,DD], two PCOs attached to the mixed punctures, and equal auxiliary log-radius variation δa=δa′=δS/2 compactly supported inside this component. The actual ordinary action variation is

    δv = (1/16) ∫ coth(τ/2) dδS
       = (1/8) ∫ I(τ) δS dτ,
    I(τ)=y/(y−1)² = 1/(4 sinh²(τ/2)).

Both endpoint germs and PCO sewing data are untouched. The bare ξ²W Wbar one-vertical correlator vanishes by φ charge, but the auxiliary is not BRST-closed. The contraction of the geometric interpolation with the four-point form of degree **two** (one base antighost and one log-radius antighost) is the quartic classical BV generator F4, not the degree-one bare vertical PCO difference. External total worldsheet ghost number for its matrix entries is 5, so two antighosts leave 3. See SWY 2602.21281v1 A.22–40, B.1–4; Sen 1408.0571v4 §§2–3 and MSV 1907.10632v2 §2 for the forms/sewing/BRST identity; Sen–Zwiebach hep-th/9301097v2 for the analogous closed-string geometric canonical deformation. We use the **local descent** and assume the finite higher-cell family is transported compatibly; we do not import a global open-closed quantum background-independence theorem.

At coincident pure DD use D452 oscillator convention A=Y=c∂ξ e^-2φ (gh0), B=c0Y=−c∂c∂ξ e^-2φ (gh1), C=cη (gh2), D=c0C (gh3). All are weight-zero picture −1; b0B=A, b0D=C, b0A=b0C=0, QB=−C/2. Ordinary BPZ reversed-order pairings ⟨C,B⟩=−1, ⟨D,A⟩=+1, with common disk norm C_D. Signs follow the explicit zero-level calculation in D452, not a proposed mass cancellation. The auxiliary coefficient x can be given either of the consistent literal B/ξ signs, with κ transformed accordingly. In e^(−S) use S2=−C_D x²/4 and S3=κxu, u=bar w w, |κ|=1/4 by SWY B.2, B.4.

To read an output B or A use the test state C or D, respectively, first in the ordered correlator. In F4(C,W,Wbar,B) only δ at the B puncture ∞ survives and bδ B→A. In F4(D,W,Wbar,A) only δ at D=0 survives and bδ D→C. Both Wick correlators reduce to **the identical** remaining one-b correlator on (C,W_m,Wbar_m,A) with the same δa=δa′. The conjugate orientation gives the same ratio. The two ghost-only raised mixed branches of D483's action correlator cannot contribute here: bare φ from the DD pair is −2; both raised mixed legs must be the φ=0 **matter** parts W_m=cH_m, not ηe^φ H. Their free matter two-point has the (y−1)^−2 descendant kernel (the relative coefficient is fixed by SWY B.3). The Schiffer b on the moving Wbar removes c with a factor dy=y dτ. After placing A at Z→∞, the relative bcηξ factor is, up to the common orientation, −(0−1)(0−Z)(1−Z)/(0−Z)²→+1. Thus the local remaining kernel is I(τ), the same kernel in δv.

The sign comparison is independent of an overall form convention: with the radius b before the base b in both forms, moving it to B at infinity crosses the base b, C even and two odd W_m entries; moving it to D at 0 crosses just the base b. Both signs agree, and b0B=A and b0D=C agree. For the odd A coefficient any exterior crossing of the odd D and the two W entries is the same as its crossing of D in the BPZ test and cancels in the normalized map. Dividing by ⟨C,B⟩ and ⟨D,A⟩ therefore gives **opposite** map coefficients. In other words the infinitesimal old/new field map in this projected quartet has

    x_old=(1+s_B u)x_new,   c_raw,old=(1+s_A u)c_raw,new,
    s_A=−s_B.

The absolute s_B is fixed without guessing the ghost sign. The BRST descent δS4={S2,F4} with QB=−C/2 is the classical x-map variation of the quadratic: S2((1+s_Bu)x)−S2(x)=−C_D s_B x²u/2. Comparing D483's independently derived +δv x²u thus gives

    s_B=−2δv/C_D,     s_A=+2δv/C_D.

Here c_raw denotes the degree+1 string-field ghost coefficient of the gh0 state A, or its corresponding raw classical gauge parameter. This is the explicit BPZ version of the earlier pure-radius relation δz=−2δg in D390 BLIND-GAUGE, not a new claim of that relation. D390 XI-WALL's ghost/auxiliary/gauge-volume table and D394's detached source warning are important prior controls. The point is to attach them to the actual complete D483 central chart, with no seam radius change and no bare vertical wall.

## 2. The induced marked lower gauge-source response

In a *co-transported* finite effective tree, the variation at degree five is {S3,F4}+{S2,F5}, since the three-point section remains fixed and the compact four-point generator has no lower-degree component. The five ordered spectator/gauge probes s*,s,A,W,Wbar at coincident momenta are Qclosed (s* ordinary physical dual; all in the retained space). The latter bracket therefore vanishes on this probe. The former is not generally zero: it carries induced lower-cell contacts, including the raw A-map term above.

For the actual projected two-DD/two-mixed F4, the possible retained cubic sewings can be accounted for by CP and ghost number. If both mixed legs are already external in F4, the third external s*, s or A respectively forces ghost number 1,2 or3 on its internal DD state. A scalar exceptional B or C with a lone spectator physical vector has zero one-vector/mixed-pair coefficient by SO(4)×SO(6); the remaining physical vector/dual cubic with A is the leading rigid CP action on that spectator slot. Third external A forces D, paired with A, precisely the gauge-map row in §1. If one mixed leg is external, the two remaining s*,s allow a mixed gh1 internal slot: its cubic with A is the rigid CP action on the mixed slot and must be included, not silently discarded. The alternative combinations A,s* or A,s require respectively a mixed gh2 state paired onto a one-vector/mixed cubic (zero at coincidence) or a mixed gh3 state (absent at retained level). Three pure DD external probes cannot all lie on a two-mixed F4 vertex. These statements are about the projected finite retained tree, not arbitrary massive intermediate states.

The leading CP gauge variation acts on the complete F4 colour trace; the sum of its spectator and mixed-slot actions is zero by the trace commutator identity. Thus the relative change of the **raw normalized spectator gauge-parameter row** in this transported tree is s_A u. A higher generator can add other terms away from coincident Qclosed probes; this argument neither computes an independent absolute charge-map constant nor reproduces D469's complete finite five-cell integral in a different chart. The restriction to a common effective vertex family is essential.

## 3. The exceptional-sector semidensity and a required same-order quintic

The even auxiliary x and odd raw ghost c form independent field coordinates in the quartet, with their canonical antifields on the odd cotangent space. The induced canonical transformation's semidensity factor on these coordinates is the field Berezinian (the full odd cotangent Berezinian is its square):

    J_quartet = (1+s_B u)/(1+s_A u)
              = 1−4δv u/C_D+O((δS)^2).

This is a concrete BV field-coordinate semidensity **variation**, conditional on the quantum geometric action/measure being carried by the corresponding canonical transport. It applies when that same transported semidensity is carried into the SWY alternate quotient before deleting the rigid ghost; it is not a theorem that the ratio is the induced Jacobian on an arbitrary Lagrangian where c was already removed or replaced by c*. Moving antighost constraints has its own pullback, and no ratio should be counted twice. It is not an independent direct annulus evaluation or an assumption about an untransported original gauge measure. The negative sign does not come from requiring cancellation. On the alternate slice which retains x and divides by the rigid gauge volume, the old/new raw gauge parameter rescaling means the physical fixed Haar angle corresponds to a new raw interval smaller by (1+s_Au)^{-1}; inverse raw volume thus gains +s_Au in the log density. With no source this and the normalized auxiliary Gaussian each gain +2δv u/C_D, canceling the semidensity's −4δv u/C_D.

But the physical leading auxiliary integral **does have** the SWY mixed cubic κxu. Its normalized imaginary-contour mean and variance are (D452)

    m=2κu/C_D,     Var(x)=−2/C_D,
    Zξ(u)/Zξ(0)=exp(−κ²u²/C_D).

Consequently the isolated ordinary action δv x²u gives a log-density change

    −δv u ⟨x²⟩ = +2δv u/C_D − 4κ²δv u³/C_D².

The second term is of the **same** relative half-order: u∼ε^-2, C_D∼ε^-4, ε=g_B^(1/4). It is not enough to include just the covariance or to quote a free Gaussian Jacobian. The same actual x-map in §1 necessarily changes S3 by the quintic

    δS5 = κ s_B x u² = −2κδv x u²/C_D,

with expectation in e^(−S) equal to +4κ²δv u³/C_D². This is precisely the missing term from the induced classical bracket on the body's auxiliary cubic, independently of the sign of κ. Summing the four stated exceptional-sector rows in log-density units gives zero:

    (−4δv u/C_D) + (+2δv u/C_D)
    + (2δv u/C_D−4κ²δv u³/C_D²)
    + (+4κ²δv u³/C_D²) = 0.

Equivalently, for a finite test scaling a>0,b>0, the x Gaussian with entire quadratic **and source** evaluated at a x has integral 1/a times its original value. The inverse raw parameter period gains b and the transported quartet Jacobian is a/b, an exact identity. The actual worldsheet derivation above fixes the infinitesimal a,b for the given bump; this finite algebraic check is not a proof of a finite global string-field chart map.

A further F4 row W*W x² can exist, but its fractional W map is O(x²)=O(ε⁴) (including the shifted mean), not the targeted independent ε² density term. A diagonal retained mixed-field generator with both pure relative Siegel inputs instead has zero log-radius insertion, since b0 on both is zero; with one x and another ordinary pure physical χ the fractional term scales ε³. General physical DD scalar/R, off-diagonal and higher source maps, heavy/loop transport and prescribed common measure remain outside this isolated quartet result. In particular one cannot replace the actual full annulus by J_quartet or infer that its full constant vanishes. The D483 finite v itself may vary; this result accounts for its specific compact variation together with the required gauge, peripheral induced action and semidensity rows in a compatible family.

## Reproduction and limits

The executable checks the ghost residue and ordered b crossings, BPZ ratio, compact I identity, exact normalized shifted Gaussian action and induced quintic, and the canonical semidensity plus inverse period algebra. The quartet map signs and projected five-leg CP/cubic ledger were independently rederived; the shifted Gaussian correction and ε grade were checked again. The finite geometric/string-field theorem is used only in the stated co-transported prescription, not as evidence of actual global source/measure identification. Primary literature and earlier D390, D394, D452, D463, D466, D469, D477 and D483 are credited. No specialist review, priority or physical half-order result.
