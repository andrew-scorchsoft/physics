# Referee report: real coordinatisation of the 21-7 Kochen-Specker set (26 Dec 2026)

## Verdict
Proof HOLDS (checked by hand and with separate code). The result is NOT clear of prior work: it follows from
Theorem 5 of arXiv:2612.27917v1 (Bu, Wu, Xu, submitted 17 Dec 2026), though that paper does not state it.

## 1. Source
- arXiv:2108.00967v4 (Pavicic, Quantum 7, 953, 2023), sec. 5.7: "based on many other failed attempts to generate
  real coordinatization of 21-7, we conjecture that it might have only complex ones." It cites the 2014 set and says
  the triangular and star drawings are isomorphic. It also says 21-7 is recognised as equivalent to J(7,2).
- arXiv:1308.6012v2 (Lisonek, Badziag, Portillo, Cabello, PRA 89, 042101), sec. II: "The seven bases in (1) contain
  21 different vectors. Each vector belongs to two bases"; Fig. 1: "ij ... denotes the vector common to bases Bi and Bj".
  I checked by code on the printed vectors: 7 orthonormal bases of C^6, each pair sharing exactly one ray.
- Coordinatisation = assign a vector of the n-dim space to each vertex so that vertices in one hyperedge are orthogonal.
  Scale is irrelevant. Extra orthogonalities do not matter to the proof: zeros are allowed until step 2 excludes them.

## 2. Proof
1. OK. In basis e, v_ex survives only for x = f, h. So s = P_ef+P_eh = P_ef+P_fh = P_eh+P_fh, hence each is s/2.
   Complex order must be <ab|ef><ef|cd>; as written it is right.
2. OK for reals. x^2 = y^2 = z^2 = 2xyz, so all zero or all |1/2| with xyz > 0. (Magnitudes also hold over C.)
3. OK. Four terms x in {d,e,f,h}; the squares sum to 1 and each is 0 or 1/4. This also excludes coinciding rays.
4. OK. Three terms of +-1/4 cannot cancel. Over C they are 1/4 times the three cube roots of unity, so no contradiction there.
No use is made of the KS property, distinctness or non-orthogonality.

Code (code/test.py, code/test2.py):
- Steps 1-4 hold on the published complex set; every non-forced overlap has size exactly 1/2.
- Second route, not using step 4: the 105 triple-sign conditions have rank 85, so 2^20 sign solutions. Sign flips of the
  21 vectors also give 2^20, so all are the all-plus matrix up to flips. Its eigenvalues are 6 (x1), 3/2 (x14), -1 (x6):
  not positive semidefinite, so not a Gram matrix. A rank-6 one needs 7/2 (x6), 0 (x15).
- Third route, by hand: after step 3 the vectors, scaled by sqrt2, generate an irreducible rank-6 root lattice (A6, D6, E6).
  Only D6 has 6 mutually orthogonal roots, and two of its 15 frames share 0 or 2 lines, never 1.
- Numerical search with none of the steps: complex 40/40 starts solved, real 0/150 (smallest residual 1.01).
No Groebner basis was run.

## 3. Prior work
arXiv:2612.27917v1, Theorem 5: "Every 21-ray KS proof over C6 is equivalent to LBPC21 up to relabeling and a global
unitary transformation." Appendix E.4 ends: "up to a global unitary transformation, L(K7) has exactly two labeled
realizations in C6 and a single unlabeled realization, LBPC21." Its two solutions have |s|^2 = 1/21, Re s = 1/14, so s is not real.
Link to the conjecture (mine, not theirs): a real 21-7 would be a 21-ray KS proof in C^6, so unitarily equivalent to LBPC21.
But LBPC21 has <12|45><45|13><13|46><46|12> = (-1+sqrt3 i)/32, a unitary invariant that is not real. So no real one exists.
The paper does not cite 2108.00967 and says nothing about real vectors in dimension six. It is an unreviewed v1; I did not
check its computer search, but the L(K7) part (Apps A.2, E) needs only the Gram matrix and a short calculation.

Opened, and no statement found on real 21-7 (text searches, not full readings): 1612.02901 (S-Hadamard construction; real +-1 entries
fail its condition 3, but this only rules out that construction), 2407.21473 (J(N,2) representations over C), 2502.05136
(Lemma 6.6 uses the 2014 set), 2501.00409, 2501.11640, 2508.07335, 2512.10483, 2501.09637, 2305.08267, 2307.16339,
1905.01567, 2410.17470, 2608.18053, 2609.19862, 2608.25008, 2609.04677, Elford's SFU thesis, and the GitHub repositories
found under "kochen-specker" (4 cloned).
Citing lists: INSPIRE for 2108.00967 (18) and Semantic Scholar for 2108.00967, 1308.6012, 1612.02901; titles read, closest opened.
Not opened: Pavicic, "Engineering and Applying Quantum Contextuality" (2026), which cites all three. Google Scholar not searched directly.

## 4. Importance
Small. It settles a hedged side remark in a long review, for people who generate or classify KS sets. It explains why real
searches failed and says a test of this set needs complex amplitudes in dimension six. It does not show that quantum theory needs
complex numbers: real vectors in higher dimensions can reproduce the statistics. Best presented as a short elementary proof.

## 5. Rewording
- Say: "no 21 vectors in R^6 form seven orthonormal bases in which every two bases share exactly one vector".
- Do not say "first" or "open until now". Say it follows from Theorem 5 of 2612.27917 (not stated there); ours is a direct proof.
- Quote the conjecture with its hedge ("might have only complex ones").
- Say the claim is for dimension six only.
