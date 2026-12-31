# D312: cyclic PCO horizontal/vertical fixture, FP descent and quantum BV normalization

## Decision
Explicit numerical evaluation of the five-open contact vertical term in a common cyclic **cubic midpoint PCO** scheme and the relevant ξ¹ four-ghost auxiliary complement was carried out. The standard −1 zero-state sewing sectors were reduced, a removed FP outer residue was computed by BRST descent, and an exact quantum-canonical ghost rescaling relation to the action was obtained. A universal physical finite β or q−f has not been demonstrated. The fixture's auxiliary complement grows logarithmically with stub scale, making it incorrect to read the finite contact part as a physical coefficient.

No repo edits.

## 1. Standard-picture projector classification
The cyclic first arc carries A^3,x^1,y^1,G^0,s^0 (ghost number superscripts). Inner cubic leg ghost number is 3−sum(pair), complementary four-vertex leg is sum(pair)−1; the propagator pairs ghost numbers summing 2, not a BPZ pair of sum 3. The SWY zero spectra (arXiv:2602.21281v1 §§2.1–2.2) therefore give:
- A+x: (−1,3) ND absent at L0=0.
- x+y: (1,1) pure DD. SO(4)×SO(6) forbids physical x^M coupling to w†w; sole coupling is auxiliary ξ¹, SWY B.2 amplitude −¼ε and propagator −2/C (C=C_D²=π³/t).
- y+G: (2,0) ND absent (no ghost0 ND h0 state).
- G+s: (3,−1) spectator-DD absent.
- s+A: (0,2) pure DD Y/ξ1 is genuine removed Siegel h0 ghost pair.
Second arc G,x,y,s,A has x+y ξ¹; s+A and A+G removed pure-DD/spectator-DD FP pairs; G+x and y+s ND (2,0) absent.
This eliminates spurious channels inferred from considering only one sewing leg's BPZ dual. A complete exclusion of any nonstandard negative-weight modes must still be paired with the actual GSO/standard-picture scheme; no claim about picture0/−2 unphysical tachyon sectors.

## 2. Complementary auxiliary four-ghost exact forms
For x+y→ξ¹, remaining four external G,s,A,ξ¹ are pure ghost. Their total φ−6 means both PCOs must supply e²φ ghost terms. In section X on both Y ghosts, replace each by I/4, fix A=0, gauge identities at1,∞, ξ¹=u. Ghost determinant rows c_A,∂c_A,c_u,∂c_u with one b and η_A∂ξ_u factor gives Ω₄=(1/16)dlog(a_A a_ξ/u²) up to common orientation/normalization. This is an exact horizontal boundary primitive. Codim-1 vertical term is φ-forbidden (only one remaining X cannot supply φ+4), but ξ¹ is BRST nonclosed, so changing PCO still changes its horizontal off-shell action vertex.
check_four_ghost.py evaluates generic PCO positions exactly rationally. For u=1/3, p=1/6,q=2/3, coefficients of (dlog a_A,du,dlog a_ξ) are (−517/864,467/192,1/16); p=1/9,q=7/9 gives (−1153/2016,401/224,1/16). All 9 tested rational positions yield PCO-independent ξ¹ scale coefficient 1/16 but other two vary. p→1,q→∞ limit converges to (1/16,−2/(16u),1/16), validating the exact horizontal primitive. Attempted broader symbolic rational simplification was stopped without result.

## 3. Removed FP propagator and BRST descent
Using SWY A.25, Q_B c=c∂c−¼e²φ η∂η. Y=c∂ξ e^-2φ is BRST closed. ξ¹=c∂c∂ξe^-2φ=−∂c·Y, hence Q_B ξ¹=−(Q_B∂c)Y. Its nonzero local normal product comes from z⁴ e²φ·e^-2φ and ∂η(z)∂ξ(0)∼−2/z³. Differentiating gives magnitude Q_B ξ¹=±½ cη=±½ ξ1 (overall phase follows oscillator/state ordering). This agrees with the nonzero leading auxiliary kinetic term and establishes ξ1 BRST exact. Thus complementary four-point vertex with external ξ1,G,w,wbar descends to endpoints of zero form with ξ¹,G,w,wbar, plus matched PCO paths. In section X on G and either w, only w ghost −¼ηe^φO_w survives and simple bc/ηξ/φ/BCC factors cancel every modulus dependence; first-w and second-w choices have opposite signs. check_fp_descent.py confirms exact limits +1/16 and −1/16 numerically.

In the real-conjugate midpoint cubic scheme, explicit rational zero-form endpoint differences for six relevant cyclic placements all have real parts tending to zero as α^-2. Examples:
- ξ¹,x,y,G placement real Δ=−.00545321,−.00164947,−.000428718,−.000108177 at α=3,6,12,24.
- worst tested cyclic placement real Δ=−.0578011,−.0126839,−.00307079,−.000761577.
Imaginary endpoint pieces cancel under conjugate PCO averaging. Conditional on complete BRST descent with boundary paths and standard-picture projection, this removed FP complementary four-contact residue therefore tends to zero in the midpoint scheme. No other retained ghost channel of the specified external pairing survives the dual-leg count.

## 4. Cyclic midpoint PCO fixture and computed five-contact term
The symmetric midpoint z_c=(1+i√3)/2 is fixed by the cyclic Möbius map z→1/(1−z). Use this cubic PCO position (real part under conjugate averaging) with SWY B.1 cubic local maps. A genuinely cyclic choice at cubic level; at q=1 inner PCO active in sewn coordinate η=(z_c−1/2)/α, exactly. Outer four-contact uses same endpoint-matched tapered Möbius local patches as D311, with two PCO paths interpolating inherited left/right cubic positions (one arch to avoid near-external punctures). This four-contact interpolation is explicit but not a separately proved fully cyclic quantum SFT vertex.

Choose reference five section PCOs on G,s,x. Horizontal form vanishes by φ charge when both Y ghosts map to identity. At each sewn edge move x→inner inherited PCO, then s→outer-near inherited PCO, then G→outer-other inherited PCO. Codim-2 vertical φ-forbidden; each codim-1 evaluated via D311 rational ηξ/bc determinant and X ghost differential operators. Remaining PCO collision limits approximated by complex regulator 10^-7, mp 55 digits, Gaussian quadrature concentrated at endpoints. Calibration:
- Generic V with both remaining PCOs on Y agrees with independent simplified vertical formula to <10^-15 relative at regulator 10^-8.
- Generic V with X on gauge Y and one w agrees with independent simplified formula to ~6×10^-8 combining regulator 10^-8 and spectator at 10^8.

check_cyclic_vertical.py computes both cyclic orders and all five sewn edges. Real sum over three vertical moves after conjugate average (unscaled common C/cocycle sign):
| α | quadrature per subinterval | first CP arc | second CP arc | combined |
| 3 | 24 | .779035842295 | .676118399166 | 1.45515424146 |
| 6 | 24 | .758231914269 | −.389187986492 | .369043927777 |
| 12 | 32 | .825208372595 | −.433003597608 | .392204774986 |
α12 N16 agrees with N32 to ~3e−9. Individual first/second moves contain large cancellations (α12 first CP move real 636.912 / −636.593, second CP −1282.455 / +1260.829); full summed vertical integral is stable to quadrature in tested values. Need α24 extended verification before asserting limit. Both cyclic words preserve relative cyclic parity of the three Grassmann-odd physical/antifield states (Y ghosts even), so relative same orientation sign is plausible. Common cubic magnitude from SWY scaled XY normal product is 1/4; normalized five-contact ratio magnitude is 4 times this combined real integral times t r/π³, but the complete amplitude sign and projected finite terms must be fixed together.

## 5. Auxiliary exchange in same fixture
check_cyclic_aux4.py evaluates all-ghost four-contact using same cyclic inherited PCO endpoints, exact rational determinant, and finite stub integration. Real Γ4 first CP arc α3 .648304244111, α6 .875454320066, α12 1.13101074522, α24 1.38978944596. Second CP arc real zero under conjugate averaging to numeric precision. Thus this off-shell auxiliary complement grows logarithmically with α (approximately 0.375 log α), while five-contact combined real terms appear finite. The actual auxiliary exchange, if Γ4 is normalized by C, is SWY A3×P=+1/(2C) times Γ4/T0 ratio, so magnitude 2Γ4·t r/π³ for T0 magnitude1/4; actual relative sign requires orientation and antifield field normalization. A finite physical β cannot be read off by ignoring this off-shell logarithm or applying arbitrary independent stub subtraction.

## 6. Exact quantum BV compensating action/measure relation
Let c be the single odd gauge ghost and c* its even antifield. At t order change to c′=(1+t b r)c, c′*=(1−t b r)c* and shift w* as required by the odd canonical generator t b r c*c (w fixed). The full forward Berezinian is (1−t b r)/(1+t b r)=1−2t b r; on semidensity it gives inverse factor 1+t b r when old coordinates are expressed in new. Therefore the quantum action on retained Lagrangian shifts S′=S−t b r. Meanwhile the gauge coefficient shifts q′=q−b because old c=c′/(1+t b r), and local mass coefficient f′=f−b. Hence q′−f′=q−f exactly at this order. A canonical rigid-phase ghost convention β′=0 transfers the unknown Jacobian to quantum local action f rather than proving it zero. This gives the concrete compensation required for any gauge-normalization/PCO canonical transformation; assigning the off-shell complement's logarithm to q alone is not invariant.

## Conclusion
The actual cyclic-cubic vertical contact and auxiliary complement are evaluated numerically in an explicit fixture, standard projector channels narrowed to auxiliary ξ¹ and BRST-exact removed FP pairs, and the latter residue computed to tend to zero after reality averaging. Remaining gap: consistent cyclic contact vertices and explicit quantum BV local-action shift accompanying off-shell ξ¹/PCO/ghost coordinate transformations. Without that, the real finite q−f in a canonical physical scheme is not determined. No physical nonrenormalization or β=0 claim.

**Final extended stub check:** α24, N24 gives first CP real contact 0.927041334139, second −0.350106131468, combined +0.576935202671. The earlier α6→12 near plateau is therefore not enough to infer a finite limiting constant; regulator and further stub checks would be needed. This strengthens the report's negative conclusion that no physical finite β has been established.
