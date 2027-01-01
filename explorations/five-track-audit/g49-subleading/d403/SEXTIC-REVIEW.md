# Independent review of SEXTIC: finite-cut overlap and finite outer Ramond diagnostic

1 January 2027. D403 spectrum lane. Read SEXTIC.md and check_sextic.py, D390 BI-TEST and its actual check_bi_test.py forms, D397 BI-ANALYTIC and D390 BLIND-GAUGE §3. This is a review of the supplied reduced free-current and ghost/PCO chain, not a fresh blind derivation of every microscopic correlator. **Pass for the supplied forms. Finite-stub physical closure remains unproved.** The two κ integrals had already been shown analytically equal in D397 BI-ANALYTIC; SEXTIC gives an independent rederivation and supplies the exact full finite-e overlap algebra and cyclic comparison.

## 1. Finite-e Wick subtraction

For the crossing pairing use u=x+y, v=y+z. Its exact positive domain is u,v≥e and 0<y<min(u,v), not a shared three-separation cutoff:

    p2 = ∫_e^∞du ∫_e^∞dv min(u,v)f(u)f(v)
       = 2∫_e^∞du u f(u) Q(u)
       = e Q(e)^2 + ∫_e^∞Q(u)^2du.

The second equality uses the two triangles u≤v and v≤u; the third integrates d(Q²)/du=−2fQ. Independently the nested contraction has outer length u≥y and remaining multiplicity u−y, so ∫_y^∞(u−y)f(u)du=∫_y^∞Q(u)du=−2log(1−exp(−y)). With D390's prescribed C(e) wall this is precisely SEXTIC's p3. The disjoint expression uses D390's prescribed common gluing lengths and its pair-wall subtractions; it is not a general consequence of Wick contraction before specifying those maps. Combining the integrals then gives exactly −z_c(e), independently confirmed below for a different smooth c(s)=3+s²/(1+s). The lost crossing rectangle has finite part −4 in eQ(e)^2=4/e−4+..., so merely changing its power-divergence counterterm cannot repair an omitted overlap. SEXTIC's sign of the lost term is correct.

## 2. NS/R shape and picture checks

The three pair-length domains inside x²+xy+y²<1 can be recovered directly: two axis pair intervals each have length (−s+√(4−3s²))/2 for 0<s<1; the diagonal pair r=s has length s for 0<s<1 and √(4−3s²) for 1<s<2/√3. Thus the sum L(s)=√(4−3s²) throughout its support is correct. My check computes the removed area by the direct substitution s=(2/√3)sin u before integration, giving −√3π after removing 4/e.

The actual D390 wall left of the diagonal uses P1=(0,1/2,1/2); in its original pair labeling this is the average of ω12 and ω13 in SEXTIC. Pull back from x=R(1−t), y=Rt. Its coefficient is A(t)(log R)'−1/t−1/(1−t)−1, A=2(1−t)/t+1−t/(1−t)−t. On R=1/√(1−t+t²), direct simplification gives the quoted −3/(1−t+t²)+1/[2(t−1)]. The wall integral is −2π/√3−ln 2, hence the NS finite value π/√3−ln 2.

For R the supplied bulk is the weighted pair expression [f(r)+f((1−t)r)]/2 on the left. Its measure is r dr dt, and its diagonal wall is indeed −[2C(r/2)−C(r)]dr/2 in the orientation of check_bi_test.py. Integrating the bulk at both endpoints gives exact cancellation of −3lnδ with the wall's +3lnδ. I also tested a genuinely asymmetric smooth logarithmic shape β=t²(1−t)²(1+3t), not the symmetric fixture of SEXTIC. The independent NS bounded-sliver difference and direct R angular/radial calculation agree; exact offset 17/96. The supplied asymmetric-shape formula and its sign pass. The equal cyclic shift is already supported by D390 BLIND-GAUGE's long-stub unique-vector factorisation. Contracting the extra wall forms with an arbitrary radial jet directly reproduces −(t²−t+1)/(2(1−t)²) on the left, so its integral doubles to ln2−3/2; no hidden R'(t) remains. This is not an independent physical derivation of all Ramond cyclic ghost insertions; the cited factorization supplies that additional identification.

## 3. New finite outer-cut diagnostic (two outer domains)

SEXTIC correctly distinguishes finite pair cutoff e in its reduced integrals from physical finite stubs. The R bulk integral extends to infinity whereas the diagonal vertical line stops at 4a. Its finite-end correction after adding +2a is

    δ_wall(T)=−4 ln(1−exp(−T/2))+ln(1−exp(−T)), T=4a.

That alone is O(exp(−2a)); importantly, it need not be the actual complete finite-stub correction. One can derive exact companion tails for two controlled finite geometries using the same reduced free kernels.

**A. Common radial outer cut r=T.** The omitted bulk beyond T (both half domains, weights included) is

    Tail_rad(T)= ∫_T^∞ dr ∫_0^(1/2)dt r[f(r)+f((1−t)r)]
               = [T Q(T)−2ln(1−exp(−T))]/2
                 + ∫_T^∞[Q(r/2)−Q(r)]dr
               = (T/2)Q(T)+δ_wall(T).

Thus truncating the same bulk at r=T and using the finite diagonal wall end T changes κ_R from its long-stub limit by exactly

    δ_cut,rad=−(T/2)Q(T)=−T/(exp(T)−1).

The leading exp(−T/2) pieces cancel between the wall and the bulk tail. This finite residual pertains to a deliberately truncated reduced kernel, not a physical nonzero coefficient.

**B. Square outer cut x,y≤L, L=2a.** This is closer to the central long-strip region in the code, but not the full string vertex. With x>y half-plane doubled, the omitted reduced baseline bulk is

    Tail_sq(L)= ∫_L^∞ dx ∫_0^xdy [f(x+y)+f(x)]
              = ∫_L^∞[Q(x)−Q(2x)+x f(x)]dx
              = L Q(L)+δ_wall(2L).

With the same diagonal wall end 2L, κ_R changes by exactly

    δ_cut,sq=−L Q(L)=−2L/(exp(L)−1).

At L=14 this is about −2.3283×10^(-5), on the scale of D390's observed long-stub residual. The radial and square cuts therefore differ at finite stub length despite the same interior and diagonal endpoint. A **missing** outer portion of the bulk cannot be assumed equivalent to a finite-end wall alone. Actual outside-square F2/X0 prescription, its additional walls, coordinates, and all physical oscillator contributions must be matched before equating the complete finite-stub terms. Neither cut is claimed to be that complete geometry.

The script independently integrates the two tails directly at three finite values, checks these exact differences, and checks the κ shape response and finite-e crossing identity. This reinforces the need to transport every partner from one common section. It does not turn κ equality in the reduced long-stub limit into a proof of arbitrary unequal weights or the full half-order cancellation.
