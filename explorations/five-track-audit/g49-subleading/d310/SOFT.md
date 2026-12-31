# D310 — Arbitrary-multiplicity soft-axiodilaton obstruction and related checks

## Main theorem (linearized, preserved supersymmetry)

Scheinpflug/Wang/Yin, https://arxiv.org/html/2602.21281v1 §5, point out a mixed two-soft-scalar D-term at eight derivatives as obstruction to the ordinary Laplace-equation argument. This extends to **every** number of soft axiodilatons, including unmixed and mixed sectors, so a higher-Taylor-derivative hierarchy does not rescue that method.

Follow the brane-bulk spinor-helicity conventions of Lin/Shao/Wang/Yin, https://arxiv.org/pdf/1503.02077, §§2.1 and 3.1. Four brane legs have θ_i^A, i=1…4, A=1…4, scaling θ_i→t_i^-1 θ_i. Bulk leg j has η_j^A' in the eight-dimensional spinor representation of its massless Spin(8) little group. The bottom and top exterior powers are the two axiodilaton states; top wedge η_j^8 is little-group invariant because the connected compact spin representation has determinant +1. Let a,b≥0, m=a+b. In the full superamplitude define
  B_ij = ε_ABCD θ_i^A θ_i^B θ_j^C θ_j^D,
  P = B12 B34 + B13 B24 + B14 B23,
  S_b = sum_{S ⊂ {5,...,4+m}, |S|=b} ∏_{j∈S} η_j^8,
  V_{a,b} = δ⁸(Q) Qbar⁸[P S_b].
The full distribution multiplies V by δ⁴(P_parallel). Q and Qbar include brane and bulk supercharges exactly as Lin et al eq (2.7). P has degree eight and each brane θ appears twice, giving required weight t_i^-2. The SU(4) singlet contractions and the three pairings make it Bose symmetric. S_b has degree 8b; each factor is even and the sum makes all bulk legs Bose symmetric. There are no poles; spinor powers from δ⁸(Q) and Qbar⁸ each contribute momentum degree four, making momentum degree exactly eight. Brane and bulk supercharges obey {Q,Qbar}=P_parallel, hence Q and Qbar annihilate the amplitude on the support of δ⁴(P_parallel). The product is a local D-term of correct derivative order at any m.

The simultaneous soft limit may be taken on genuine complexified on-shell kinematics. Choose initial 4-point momenta with linearly independent brane λ_1,λ_2. Let all bulk momenta be p_j=ε q_j with q_j any fixed 10-dimensional null vectors; choose spinor-helicity variables ξ_j,ξtilde_j scaling as √ε. Fix the brane λ_i, and solve uniquely for shifts of tildeλ_1 and tildeλ_2 from λ_1 δtildeλ_1+λ_2 δtildeλ_2=−ε∑_j q_{j,parallel}. Shifts are O(ε) and each brane momentum remains null. The stripped polynomial V_{a,b} therefore has the exact limit δ⁸(Q_brane) Qbar_brane⁸ P S_b; every term containing bulk ξ or ξtilde vanishes with strictly positive power of √ε. There are no singular denominators. The momentum-conserving distribution is common to all terms and must not be divided numerically at the limit; work with the stripped supervertex and impose conservation by the above path.

Nonvanishing: choose tildeλ1=tildeλ3=(1,0), tildeλ2=tildeλ4=(0,1), λ1=(1,0), λ2=(0,1), λ3=−λ1, λ4=−λ2. For Qbar⁸ P replace θ_i^A by tildeλ_i·ξ^A and extract all eight independent exterior coordinates. The three contributions are 96, 576, 96, total 768 up to common derivative orientation. For δ⁸(Q_brane), select θ1⁴ θ2⁴: coefficient det(λ1,λ2)^4=1 up to common orientation. Thus the full four-photon component has a nonzero coefficient times each designated S_b monomial. Distinct subsets S cannot cancel because they are linearly independent bulk Grassmann monomials. This proves nonzero for every a,b. Potential coincident soft momenta and special complex hard kinematics can be perturbed by continuity; the result is polynomial and nonzero on at least one physical complexified point.

**Consequence:** Every Taylor derivative ∂_τ^a∂_barτ^b h, including arbitrary unmixed and mixed orders, admits a local preserved-supercharge solution at eight momentum powers. There cannot be a new missing-supervertex equation for these derivatives purely by extending the low-multiplicity Ward argument to additional bulk scalar insertions. This does not prove arbitrary complete nonlinear SUSY/κ-symmetry realizations; nonlinear soft commutator constraints, broken supercharges, global consistency, full factorization and exact string dynamics might correlate a hierarchy. The bulk axiodilaton particles are not the brane's transverse translation Goldstones or its broken-SUSY Goldstinos, so pure brane Goldstone soft theorems do not directly fix these coefficients. No claim that full nonlinear constraints are absent.

## Reproducible exterior certificate (Python 3, no dependencies)

    from itertools import permutations, combinations
    from collections import defaultdict
    from math import comb

    def multiply(x, y):
        z = defaultdict(int)
        for a,u in x.items():
            for b,v in y.items():
                if a & b: continue
                n = sum((b & ((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i & 1)
                z[a|b] += (-1)**n*u*v
        return dict(z)

    # tildeλ1,3 selects coordinates 0..3; tildeλ2,4 selects 4..7
    off = [0,4,0,4]
    def B(i,j):
        z=defaultdict(int)
        for p in permutations(range(4)):
            sign=(-1)**sum(p[s]>p[t] for s in range(4) for t in range(s+1,4))
            term={0:sign}
            for t in range(4):
                term=multiply(term,{1<<(off[i if t<2 else j]+p[t]):1})
            for k,v in term.items(): z[k]+=v
        return z

    values=[multiply(B(i,j), B(k,l)).get(255,0)
            for i,j,k,l in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]]
    assert values == [96,576,96]
    qbar=sum(values)
    for a in range(4):
        for b in range(4):
            eta={sum(255<<(8+8*j) for j in s):1
                 for s in combinations(range(a+b), b)}
            # bit 0..7 represents the δQ photon component θ1⁴θ2⁴
            out=multiply({255:qbar},eta)
            assert len(out)==comb(a+b,b)
            assert set(out.values())=={768}
            print(a,b,len(out),768)

The exterior multiplication reproduces the three pairings and all sixteen tests a,b=0..3. The arbitrary-multiplicity conclusion follows symbolically, not by extrapolating finite tests.

## Independent fixed-background nonlinear symmetry check

Drummond/Kerstan, https://arxiv.org/pdf/hep-th/0407145, construct the κ-symmetric D9 ∂⁴F⁴ superembedding deformation, unique cubic-in-fields class at l⁴, explicitly not checked at higher field orders. This supports existence of homogeneous fixed-background deformation, not an arbitrary varying-τ completion for D3. Drummond/Heslop/Howe/Kerstan, https://arxiv.org/abs/hep-th/0305202, explicitly obtain abelian ∂⁴F⁴ by full superspace integral of a fourth power of field strength; F²/F⁴ are half-BPS, unlike this full-superspace invariant. Elvang et al https://arxiv.org/pdf/2006.08928 §§2.4,7.3 show dimensional oxidation of M2 U(1) duality is proved only at leading derivative order and identify higher-order failure candidates. Thus neither κ-symmetry of an explicitly constructed fixed-background operator, nor M2 oxidation of leading DBI, gives a nonrenormalization coefficient in this problem.

## Restricted all-order IR theorem (separate result)

Work with the isolated four-dimensional massless Abelian N=4 brane EFT in a fixed constant axiodilaton and Einstein canonical normalization, no dynamical bulk, dimensional regularization, mass-independent local subtraction. The quadratic sector is free and no dimension<8 interacting supervertex exists. At four-photon order p⁸, homogeneity gives the sum of coupling deficits Σ_v(Δ_v−4)=8 for a connected contributing graph (loop dimension/propagators are already accounted in canonical dimensional analysis). The only loops with nontrivial external-momentum dependence use two dimension-8 DBI vertices; a single dimension-12 vertex may contribute tree-level or scaleless self-contracted tadpoles only. The dimension-8 supervertex coefficient is exactly perturbative-constant under Lin et al §3.1 (eq (3.1) onward). Therefore the brane-only p⁸ logarithmic scale dependence has zero Fourier charge in τ: β_{D4F4,k}=0 for k≠0, to all orders in g_s within this isolated massless EFT. This does not imply a zero finite instanton threshold coefficient; it says no brane-only infrared renormalization can fix it. Green/Gutperle §2 and Elvang et al 2006.08928 provide the ordinary one-loop context. A full string/brane-bulk analogue needs include transverse-momentum integration on propagators connecting brane vertices; Lin et al §2.5 specifically describes this subtlety. Do not claim the restricted theorem as full physical amplitude.

## Exact localization comparison caveat

The usual S⁴ localization in N=4 U(1) SYM cannot determine a finite string-length D4F4 coefficient: in the decoupling limit α'→0 at fixed g_s, the dimension-12 coefficient ∝α'^4 times finite g_s function vanishes, and isolated U(1) SYM is free. A mapping from an exact observable with UV string-scale sensitivity is required. The useful recent heavy-heavy-light-light integrated correlators of giant gravitons, https://arxiv.org/abs/2508.15657, concern two bulk light operators on an AdS D3-brane and strong-coupling corrections; not a four-open-string photon correlator and no direct mapping established. A credible alternative future route is to identify a localized AdS correlator carrying four worldvolume gauge multiplet excitations and prove its flat-space limit selects the eight-derivative tensor independent of protected bulk couplings. No such result located in targeted primary search; no claim of impossibility.
