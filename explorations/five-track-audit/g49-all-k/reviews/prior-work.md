<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# Literature search K: bulk Gauss-Bonnet integral on Hilb^k_0(C^2) and the k D(-1)/D3 matrix integral
Search date: 30 December 2026 (UTC). Sources were opened as PDF text unless marked otherwise.

## Verdicts
(a) PARTLY KNOWN. Value stated for all k in 2001 (DHK) from string duality/index input, not a geometric proof. k=2 known (3/2, Eguchi-Hanson). No proof for all k, no QALE Gauss-Bonnet formula and no generalised-Kummer argument found. One 23 Dec 2026 Zenodo preprint (Wuebben, 25582954) uses a very close method; full text NOT opened.
(b) PARTLY KNOWN. Same formula for the undeformed matrix integral stated in 2001; independence of g0 and zeta "argued". Direct evaluation only at k=2 (via Eguchi-Hanson) found.
(c) NO EARLIER EXAMPLE FOUND of a reply or correction. arXiv shows v1 only. INSPIRE: 4 citing papers; two (Dec 2026) repeat the SWY disagreement, two are passing citations.
(d) PARTLY KNOWN at physics level only (Q-exactness argument). No proof with convergence/boundary control found.

## Key quotations
### Dorey-Hollowood-Khoze, hep-th/0011247 (JHEP 03 (2001) 040)
- Eq (1.12): Zhat_{k,1}(zeta,infty) = sum_{d|k} 1/d. "The strategy [24] to calculate the bulk contribution to the L2-index, is to calculate the boundary contribution using a generalization of an argument due to Yi [22], and developed by Green and Gutperle [25], and then use the fact that the index is known to be 1." Footnote 3: index 1 "follows from the strong-weak coupling duality of the theory of a D4-brane in Type IIA string theory and the theory of an M5-brane".
- Eq (4.18): Zhat_{k,N}(zeta,g0,0) = Zhat_{k,N}(zeta,infty,0) = int e(T*M). "Notice that the resulting expression is independent of g0".
- Eq (4.23), zeta->0: "We strongly believe that there is no such discontinuity". Eq (4.24): "In that case, we argued [24]".
- Sec 1: "In this case the bulk contribution to the Witten index need not be independent of a deformation which alters the long-range behaviour of the potential." Mass/VEV deformations are said to change the value.
Level: physics argument.
### Dorey-Hollowood-Khoze, hep-th/0105090
- Eq (4.8): I_bulk(k,1) = sum_{d|k} 1/d, from "the result of Green and Gutperle (4.7), along with the Q-exactness argument". So it ASSUMES the conjecture SWY dispute; it cannot be used as independent support for it.
- Eq (4.9): I_boundary = 1 - sum 1/d. Eq (4.10): "a new (and non-zero) prediction for the boundary contribution to the Gauss-Bonnet theorem", delta chi_k = (number of partitions) - sum 1/d. "This can be checked explicitly for the k = 2 case": 3/2 + 1/2 = 2, citing Eguchi-Gilkey-Hanson.
- Sec 4 point 1: "allows one to argue a la Moore et al [29], that the resulting integral is independent of the gauge coupling g0"; "one can argue that with finite g0, one can take the FI couplings to zero, since in zero dimensions it is also Q-exact".
- App. A (A.18-A.20): external D3 sources = constant FI shift, "I_{k,1} does not depend on g0 and does not depend on zeta"; eq (A.24) uses "const denotes some numerical factor independent of k" (no k-power is derived).
### Hollowood, hep-th/0202197
- Eq (5.28): "While this integral has not been explicitly evaluated for all k, there are strong indirect arguments which give the general formula". Uses it to match the N=2* prepotential at O(m^2) relative order: consistency with Seiberg-Witten theory for all k.
### Bruzzo-Fucito-Morales-Tanzini, hep-th/0211108 (the source SWY cite for p(k))
- (3.34): Z_k = number of (coloured) partitions. (3.36): ln Z = sum q^k F_k, "one finds F_k = N sum_{d|k} 1/d. This result was already announced in [10] and motivated in [36] ... Here the result is recovered by a direct evaluation of the instanton contributions."
So the source separates the deformed Z_k = p(k) from its connected part. It identifies F_k with the DHK number but gives no proof that the UNDEFORMED CENTRED integral equals F_k.
### Lee-Yi, arXiv:1602.03530, sec 3.4
- (3.29) equivariant values 1,2,3,5,7,...; "nothing but the number of partitions for k, suggesting that each asymptotic sector with bound states ... also contribute 1 each". Plethystic log gives 1 for all k (3.33). "Of course this does not really explain why each partition of k contributes exactly unit; it merely offers an observation". No sum 1/d, no bulk integral. Lee-Yi 1702.01749 gives rational invariants for D-particles/orientifolds (sum 1/d^2 type), not U(1) ADHM.
### Keurentjes-Sethi, hep-th/0205162
- "Determining the index and the bulk terms for arbitrary numbers of D0 and D4-branes remains an outstanding question. It might be possible to compute the bulk terms using [12, 13]."
### Burgess, PhD thesis, Swansea 2004 (Cronfa 42939; opened, OCR text)
- Title: ADHM instantons and the Gauss-Bonnet integral on non-compact hyper-Kahler manifolds. Tests the DHK relation for ONE instanton: direct SU(3) integral and SU(N) Jacobian. Calls DHK's method "indirect, conjectural but much more general". No k>1 abelian evaluation found in keyword reading.
### Geometry
- Carron 0811.3870: Nakajima metric on Hilb^n_0(C^2) = Joyce's QALE metric (theorem). Carron math/0501290: L2 cohomology of QALE. Kottke-Rochon 2103.16655 Theorem B: Vafa-Witten conjecture on Hilb^n_0(C^2) for all n. Dimakis-Rochon 2410.15424: quiver varieties. These give the L2 index (middle-degree, one class) rigorously but contain no Gauss-Bonnet integral (keyword search of full texts).
- Wuebben, Zenodo 10.5281/zenodo.25582954 (23 Dec 2026), abstract only: "The proof compares an equivariant supertrace at two scales. At small scales it is a sum over fixed points. At large scales it is a sum over partitions of the points into groups whose centres move freely ... A compactness theorem excludes concentration at intermediate scales." Equivariant and about L2 kernels; the abstract states no bulk integral and no sum 1/d. MUST be read before any novelty statement. Related: 25612907, 25665484, 25664854.
### Scheinpflug-Wang-Yin 2602.21281 and citations
- (1.3),(4.24): coefficient p(k)/k. "Our calculation has thus ruled out the conjecture." Footnote 8 on FI: "one can deform this term away by the usual logic of supersymmetric localization". App. C before (C.15): "the (eps1,eps2,m) dependence will vanish when we take the limit m -> 0 in the end" (asserted). TeX has k^{-7/2} in the measure (4.14) and (4.17), k^{-3/2} in (4.21). SWY cite both DHK papers and BFMT but do not mention the sum 1/d results for the same matrix integral.
- Compagnin-Kim-Schachner-Schreyer 2612.27028 sec 1: "the multi-instanton sector does not [agree]. Hence, modular completion by itself is not sufficient". Compagnin-Schachner 2612.31208 sec 5: "We therefore leave the modular completion of (3.21) undetermined." Neither rechecks the matrix integral.
- 2603.29926 and 2606.06596: list citations only.
- No discussion of k^{-7/2} versus k^{-5/2} found. Sen 2104.15110 is the closed-string (no D3) analogue; its exponent matches Green-Gutperle R^4 with the MNS sum 1/d^2.
- Green-Gutperle hep-th/0002011 sec 1: "agrees with the leading N = 1 instanton term in the expansion (1.2) of the conjectured exact form": only one instanton computed.
### Moore-Nekrasov-Shatashvili hep-th/9803265
- (7.9) I_{D=10}(N) = sum 1/d^2. No fundamental matter; not this integral. Physics-level deformation argument.

## Not accessible / limits
- Wuebben full texts (Zenodo files not downloaded because this task allowed search queries only; no arXiv copy found).
- Eguchi-Gilkey-Hanson Phys. Rept. 66 (1980) 213 not opened: 3/2 quoted through DHK and Hollowood.
- Semantic Scholar rate-limited, then showed 1 citation; Zenodo rate-limited on several queries (429); CORE blocked, but the thesis was obtained from Cronfa. MathSciNet/zbMATH not searched.
- Burgess thesis is OCR; equations partly garbled.

## Search log (30 Dec 2026)
INSPIRE citations of 2602.21281, hep-th/0202197, 0011247, 0105090, 0002011, 1602.03530, Burgess; INSPIRE full text: "QALE"+"Gauss-Bonnet", "Gauss-Bonnet"+"Hilbert scheme of points"+"D-instanton", "Green-Gutperle conjecture", "D-instanton partition function", "Gauss-Bonnet-Chern"+"D0-D4", "bulk contribution"+"abelian instantons"+"Euler".
arXiv API: QALE; Gauss-Bonnet with Hilbert scheme / quasi-ALE / generalized Kummer / instanton moduli / corners / QAC / stratified / fibered boundary; D-instanton+D3; D0-D4 bound states / index; rational invariants+Witten index; ADHM+matrix integral; FI+matrix integral; Green-Gutperle.
OpenAlex: citations of Carron (both), Joyce QALE, Kottke-Rochon, Dimakis-Rochon; "centred Hilbert schemes"; Wuebben list; D3-brane+D-instanton since Feb 2026.
Zenodo record search: QALE, Scheinpflug, D-instanton, Gauss-Bonnet+Hilbert scheme, noncommutative instanton, D3-brane+instanton, instanton moduli, generalized Kummer, 2602.21281, sigma_1(k)/k and others.
Web search (11 queries): QALE Gauss-Bonnet, D0-D4 bulk index sum over divisors, generalised Kummer k^3 sigma, SWY follow-ups, Burgess thesis, Wuebben.
