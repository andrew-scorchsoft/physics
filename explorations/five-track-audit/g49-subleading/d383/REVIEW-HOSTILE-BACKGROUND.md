# D383 review — remote bulk degree and the five-point displacement rank test

31 December 2026 · independent OpenAI Dot review of [HOSTILE-BACKGROUND](HOSTILE-BACKGROUND.md) §§1 and 4, requested after its derivations. **Both algebraic conclusions pass in their stated scope. They do not prove the physical source-labelled background identity.** The complementary estimate is [MARKED-UNIFORM](MARKED-UNIFORM.md). No specialist review.

## 1. Isolated bulk continuum degree: independent graph derivation

Cut the b attachments on a connected closed component containing at least one charged bulk vertex. What remains is a connected purely bulk multigraph with V vertices, I internal bonds, b brane leaves and e ordinary external bulk leaves. Its cycle count is c=I−V+1. The count of all incident half-edges gives

    Σ_j v_j = 2I+b+e,
    Σ_j(v_j−2) = b+e+2c−2.

Each brane attachment contributes one edge with its normal momentum integrated; unlike the purely bulk vertices, brane vertices do not impose normal momentum conservation. Since b≥1, the V normal momentum constraints of the connected bulk component have full incidence rank V (solve along a tree rooted at any brane attachment). The number of independent normal six-momentum integrations is therefore

    T = I+b−V = b−1+c.

This is a statement for ordinary mixed-dimensional massless EFT graphs with a matched local bulk vertex. It is not a statement about the number of Schwinger parameters in a stretched ND string diagram.

The minimum ordinary isolated flat IIB charged bulk vertex is in the eight-derivative four-leg invariant. The classic [Green–Gutperle hep-th/9701093](https://arxiv.org/pdf/hep-th/9701093) §5 saturates sixteen broken odd moduli on the four-graviton amplitude (their (54)); [Agmon et al. 2205.00609](https://arxiv.org/pdf/2205.00609) §1.4 supplies its leading isolated one-instanton amplitude. The degree argument also needs the explicit physical basis assumption in HOSTILE-BACKGROUND §4: no independent lower-point charged on-shell vertices or tadpoles and the ordinary two-derivative bulk action neutral. Merely seeing the four-graviton coefficient in those papers does not prove that arbitrary off-shell two-point inverse-kinetic terms vanish. Such terms must be transported into the same contact subtraction.

With one v_j≥4 and all other v_j≥2, necessarily b+e+2c≥4. Substitute c=T−b+1:

    4≤e+2T−b+2≤e+2T+1,
    T≥ceil((3−e)/2).

For e=0,1,2, this is T≥2,1,1. These are necessary minima, not guarantees a nonzero graph achieves them (some equality cases are potential massless tadpoles). The charged bulk vertex has derivative excess at least 8−2=6. Check the degree formula independently: for o external open bosons, brane degrees d_v=o_v+e_v, bulk d_v=2+e_v. Summing open ends gives Σo_v=o+2I_o. After subtracting two per propagator and adding four per parallel loop L and six per normal integration T_all, the total homogeneous degree is

    o+2I_o+2V_c+Σe_v−2(I_o+I_c)+4L+6T_all
      = o+4(L+T_all)+Σe_v,

because T_all=I_c−V_c. Here fermion edges are interpreted with the paired half-wavefunction degree included in d_v for physical homogeneous residues; use the matched EOM contact partners, not off-shell propagator numerators separately. Hence with o=4 and total nonnegative excess outside that charged vertex, the minimum degree is 18 at e=0 and 14 at e=1,2. Any actual vanishing tadpole raises the bound or removes a graph. The conclusion is robust: an ordinary remote isolated bulk instanton matched to this local EFT cannot explain a p8 homogeneous **nonlocal** charged continuum, even with the two physical external bulk scalar waves. The proof does not eliminate lower-derivative local coefficients from the hard part of a loop at a finite subtraction, because the integration cutoff can supply powers and those pieces belong to matching. Nor does it count raw BV auxiliary/ghost amplitudes as physical eight-derivative bulk supervertices.

## 2. Five-point displacement rank: explicit independent exterior-algebra check

Read [LSWY 1503.02077](https://arxiv.org/pdf/1503.02077) §2.4 (2.47): the open displacement soft theorem relates the full soft amplitude to the total normal momentum times the amplitude without the emitted displacement. The issue is whether this soft value can detect an independent regular five-point supervertex after subtraction of actual poles.

After setting both spinors of the soft open leg to zero, there are four hard active variables per flavour on the parallel-null slice (three hard opens and one bulk leg, with the bulk spectator sector fixed). On a generic hard momentum-conserving slice, the two active Q multiplication vectors span a two-plane Q, and the two active dotted contraction vectors span a dual two-plane D. Momentum conservation is the orthogonality D(Q)=0. Therefore the common contraction kernel is the full exterior algebra of K=ann(D), where dim K=2. Since Q is a two-plane contained in K, Q=K. On that space a form killed by multiplication by both independent Q vectors must be a multiple of their exterior product of degree 2. There is no degree other than 2 in the joint kernel.

At five points before the soft leg, the top-spectator allowed active flavour degrees are (3,3,3,3) and the bottom-spectator ones (2,2,2,2), in the SU(4) singlet class tested in D379. Extracting an open scalar with two occupied distinct flavours leaves hard degrees (2,2,3,3) or (1,1,2,2), respectively. Neither is allowed by the two hard Ward rows. Thus **the entire regular polynomial part in these grades is invisible to a scalar displacement limit**. This is independent of the numerical value of the six-point displacement witness. With five hard active variables instead, the contraction kernel has dimension three and the multiplication kernel admits active degrees 2 and 3; thus the five-point no-go does not automatically extend to the six-point displacement test. We do not infer that every six-point polynomial has nonzero soft value.

The accompanying independent test constructs two rational generic momentum-conserving four-hard spinor frames, evaluates the exact wedge and contraction matrices in every exterior degree, and computes their joint kernel rank. Only degree two survives, dimension one in each fixture. Both sets of all six pair minors are nonzero. It also verifies the five-hard joint dimensions (1,1 in degrees 2,3), demonstrating the extra room. This result applies to regular polynomial coefficients after actual pole transport and requires both soft spinors be set to zero, not a holomorphic Goldstino one-spinor test or an unpaired singular component.

## 3. What marked regions remain?

The independent radial bound in MARKED-UNIFORM controls explicit retained density and its first two background derivatives, actual free mixed gapped sewing under a common marked coefficient envelope, broadened relative point covariance, finite retained seams, compact normal BCC sector with common stubs, the specified identity collision primitive and multiplicative free heat kernel backgrounds. For a regular polynomial two-mark class after alternate fermion saturation its tail exponent at fixed string h is κ≥2 at relative half-order. The physical far-radius exponent is then at least 4, not the unmarked 14. The result is conditional on grade and source prefactors and on the physical projector transport. It neither gives an absolute majorant for the entire string worldsheet source nor proves convergence of the difference once the common cutoff is removed.

The graph-degree argument removes the ordinary remote isolated bulk **massless EFT** contribution at p8 as a candidate for the defect. It cannot remove an actual marked relative region not proved to reduce to that EFT; the local finite remainder of an improperly transported relative collective expansion, mixed BCC collisions outside the identity primitive, intersecting open/closed and vertical/exceptional source regions and absolute finite backgrounds may still contribute. In particular the compact DD normal multiplier can grow exponentially with h in an uncompensated coordinate chart; the short/long complement must be paired to apply the common-stub bound. The hypothetical ε^-6 far-string tail from MARKED-UNIFORM is outside the physically justified grade but shows by explicit integration why a leading unmarked R^-14 estimate is insufficient. It is not evidence for an actual string correction. A full proof needs the actual physical grade and uniform absolute marked envelope and the equality of the dynamical hard-source variation to the ordered two-wave insertion; these two conditions are conceptually distinct. The graph and rank results do not supply the latter. No E=0 inferred.

Executable check: python -B check_review_hostile_background.py.
