<!-- Working report from one AI agent, kept as written. It covers the text before its eleven corrections were made. Its scripts are in geometry/final/. -->
# Referee Z on PROOF.md (md5 03a83499372f412f185c852cc6b8fbee), 31 Dec 2026
Written without opening reviews/, README.md, REVIEW.md or earlier referee reports. PHASE.md was read only after the maths was done.

## Verdict
No step is fatally wrong; Theorem A and Theorem B stand after repairs. Two statements are false or ambiguous as written (H1 constants; dependence/notation of C), one source is misquoted in a way that matters (Carron's regions), four short arguments are missing. All repairable in a few lines.

## Line by line
A1 VALID. A2 VALID (Kummer formula, k^4 torsion, log-generating function all checked).
A3 input: GAP/misquote. Carron's C_p has the FIXED separation constant sqrt(2/(n(n-1)))|v| and cluster size <2 eps|v|; as printed these regions do not cover (n=4, collinear 0, .1, 1, 1.001). His section 4.3 proof works for any separation constant if tau is small relative to it.
A3 derivatives: VALID (local ddbar + Evans-Krylov + linear Schauder gives C^4 of u = two derivatives of g). All-order bounds also follow from Carron Thm B + Joyce.
A3 iteration: VALID incl. q_v>2 and dimensions.
A3 transgression: conclusion VALID; reason incomplete: row a of Christoffel contains -nabla_a h_{bc} with b,c core, not a row-a entry of h. It is O(s_a^-2) because model metric is e_a-invariant.  "Choose D_1 large" is not what is needed (tree threshold > D_k is).
A4 VALID; the log remark is VALID.
B0 VALID; opposite-sign zero exhibited: B1=sigma3/2,B2=E12,I=e1,J=e2^T.
B1a VALID; "For k=1 V0 is a positive multiple of |w|^4" WRONG as written (misses |chi w|^2; only >=).
B1b VALID (k=1 near blocks with small w, large chi become (0,1) nodes).
B1c exponents VALID; weight table wrong inside far blocks (needs relative lambda-traces; q block traces would count the total twice); mu-mubar on far clusters missing from entry list (entry chi_ii ~ s_v or P/s_v, fits).
B2 VALID; rescaling power p=7k^2/2+2k-2; moments 4kC eta^2, 64k^2C^2, sign of (4.19) all check.
B4 VALID incl. injectivity; minor: L small on whole => L small on a block not stated; constants depend on |zeta|; C used for both coupling and constants.
B5 coercivity, 1/s, curvature VALID (e_a - T_a slope 2.0; L^{-1/2}C slope 3; needs also I_c l projections). Domination: zero-heavy entry P/s_a asserted without reason; quadratic-form coercivity alone gives only s^{-1/2}, which would leave a log divergence. True because k=L^{-1}N obeys s_u^2|k_u| <= C(|N|+|k|). Numerics slope 1.5.
B6 universality/sign/powers VALID; constant not derived in the text. Derivation: |R|=2 eps eps S; (4C*2pi/2)^2=16pi^2C^2 per block.
Section 4 VALID. Section 5: regulator formula VALID (exact residue); "At fixed eps" WRONG (need fixed eps1, eps2).
H1: GAP: "up to positive constants in each term" is incompatible with the exact prefactor of Theorem B.

## Scripts (this folder)
loc.py  fibre integral vs (16pi^2)^{k-1} e(g), k=2,3, own Gauss-O'Neill code: ratio 1 to 1e-14, sign +, 6 points
decay.py, decay2.py  exponents, k=3,4, s=10..160
jk2.py  k=2 residue, exact
misc.py  exponent sums, opposite-sign zero, Carron cover counterexample
eqnum.py  SWY equation numbers
By hand: k=1 integral 2^6 pi^{11/2} C^{3/2} from (C.3),(C.4) and footnote 5; sec(x,ix)=4q^2-2|p|^2=2|S|-type identity.
