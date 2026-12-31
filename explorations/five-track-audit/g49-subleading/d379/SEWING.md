# What the displaced mixed ground strip induces

**PROVED for the specified retained integral.** In the charge-one light interactions of [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.14–26), (3.7), (B.2–11), moving a finite common strip into the vertices induces a two-lifted-fermion interaction, a two-photon contact and a marked exceptional term. Each matters at relative square-root order. Their complete short and long contributions cancel in every row, even at fixed displacement after the charged integration. This fixes the companions of this particular sewing. It gives no value for a separate finite string vertex.

[D315](../d315/POLES.md) tests the quadratic supermatrix, [D372](../d372/WORLDSHEET.md) the photon orderings, [D375](../d375/AFTER-199.md) the radial field redefinition and [D377](../d377/EOM-TRANSPORT.md) a different ordinary inverse-kinetic contact. Here we transport the **interacting** retained SWY exponent, including the contractions of the odd source, with the same [product collar](../d375/MATCH.md). The test would fail if keeping only the long endpoints reproduced the answer.

## Finite split and displaced Ramond seam

Use SWY's original fields. Write h=χ², R=w†w, C=π³/g_B, a=1/(16C), and z=w†Tw with T=J·σ the signed photon triplet in the exponent, unrelated to the projected current called J in SOURCE-TEST. Polarise J by substituting a sum of independent labels. Keep derivatives at zero. In particular the photon dependence is in the vertices, not also in the free strip. For a strip of length L in open L₀ units put

    D = exp(−Lh/2),   c = (1−D²)/h,   c(0)=L.

This is the covariance split of [Sen §4](https://arxiv.org/pdf/1609.00459). Charge and gauge volume occur once, with no extra determinant for the interacting Hessian. The free NS covariance is the sum D²/h+c. Every interaction end in the long integral carries D. The short Wick contraction is c. For instance before eliminating the exceptional variable put B=tI+T with t=i b/4 and weight exp(−Cb²/4). For independent even linear labels u,v, including even products of odd variables, the short Gaussian average of exp(w†Bw+w†v+uw), taking w to Dw plus the short variable, is

    det(G) exp[D² w†BGw + D(w†Gv+uGw) + c uGv],    G=(I−cB)⁻¹.

This follows by completing the two complex Gaussian squares. In particular each scalar eigenvalue b₀ gives G₀/(h−D² b₀ G₀)=1/(h−b₀), G₀=(1−c b₀)⁻¹. Work at h>0 and finite source derivatives before sending h to zero. Equivalently integrate b first at fixed combined w, giving the damped quartic. The displayed partial resummation needs no choice of contour beyond this leading integral.

For the odd sewing take H=2iχ·Σ and M=χ·Σbar/2. Then hH⁻¹=−iM. The BPZ tensor of [D375 RAMOND](../d375/RAMOND.md) has two placements

    K = Σ_A (P₊A ⊗ R₋ᴬ − R₊ᴬ ⊗ P₋A),     Rᴬ=i(M C_gh−E_gh/4)ᴬ.

The symbols with subscript gh are those of that note. On the second slot b₀ C_gh=−P and b₀ E_gh=0. Thus U=(1⊗b₀)K has P⊗P matrix −iM, the transpose of the coefficient for the reversed ordered numerator. With the graded differential, Q U=hK. This follows directly from QP=HR and antisymmetry of H. The ghost part of R is still present in Q U. The singularity-free short boundary and its displacement mark are

    Q(cU) = (1−D²)K,
    Q δ(cU) + (δQ)cU = (1−D²)δK + L D² δh K .

Here δ acts in the fixed free basis on the polynomial matrices and on the heat length factor at fixed L. The long boundary is D²K, whose derivative contains the opposite endpoint term. A moving L adds D²h δL and its negative. This handles the free differential on the seam in [MSV (5.5)](https://arxiv.org/pdf/1907.10632). It does not replace the BRST action on the attached vertices or a change of PCO section. In particular setting the raised ghost component to zero would spoil the relation in the E_gh output.

Now sew this strip **between the two actual Yukawa interactions**. Set m=(μbar,μ) and collect the eight λ in a column Λ. The exponent is

    mᵀAm/2 + mᵀXΛ,   A = [[0,H],[−Hᵀ,0]],
    X = −i [[w¹,w²],[−wbar₂,wbar₁]] ⊗ I₄

in a dotted epsilon frame (reversing the epsilon changes the corresponding row convention). The short exchange gives the additional exponent

    (1−D²) ΛᵀXᵀA⁻¹XΛ / 2.

The sign follows by shifting m by A⁻¹XΛ to complete the odd square. The two PCO orientations are already in A, with the 1/2 for the antisymmetric expression. This vertex is regular because (1−D²)A⁻¹=c h A⁻¹ is linear in χ times c. Keep w fixed in this step. The two long Ramond ends give D² times the same bilinear upon the remaining m integration. With all Λ integrated, the unsplit answer is proportional to det X=R⁴. The exact polynomial of short and long allocations relative to this answer is

    (D² + (1−D²))⁴.

In particular the induced short vertex contributes **+4Lh** and the long ends **−4Lh** at first order. The formula with Λ held fixed allows a common shift by an external dotted odd label before either contraction. Integrating both placements as additional loops on top of the R⁴ factor would double count. The argument first integrates the Ramond split for each value of the *combined* NS variable, then splits that remaining variable. It includes crossing short NS and R contractions. There is no assumption that the mass term itself survives the unsplit Λ saturation.

## Exact short NS vertex and the moving boundary

The exceptional Fourier variable has conditional moments ⟨t⟩=−2aR, ⟨t²⟩=4a²R²−2a. Work before the phase quotient with d⁴w divided by the constant compact Haar volume, in the leading gauge chart of [D375 QUOTIENT](../d375/QUOTIENT.md). The short NS contraction is L times the complex Laplacian Σ∂wᵢ∂wbarᵢ on R⁴ exp(tR+z), through first order. The kinetic exp(−hR) remains in the long measure. Divide by the undifferentiated interaction weight, then average t. Before and after this last step the density multipliers per L are

    20/R + 8(tR+z)/R + 2t + (t²+J²)R + 2tz,
    20/R − 22aR + 4a²R³ + 8z/R − 4aRz + J²R.                     (1)

In particular the first term contracts two Yukawa ends. The second line contains the induced two-photon contact J²R, the exceptional cross term −4aRz and the covariance contribution −2aR within −22aR. These are fixed relative to the same linear marks. There is no inverse R in the unsaturated vertex. In the long interaction the endpoint shift gives −h(4−2aR²+z) per L. Moving just the exceptional cubic or attaching stubs only to the photon ends misses finite terms.

Hopf averaging at source order 2n gives (J²R²)^n/(2n+1)! from exp z. The factors z and J²R in (1) therefore act by 2n and 2n(2n+1)/R respectively. Put p=4+2n, f=R^p exp(−aR²). The short and long terms, with the common radial measure stripped, are

    short = (Rf″+2f′)/f = p(p+1)/R −(4p+6)aR + 4a²R³,
    long  = −h Rf′/f.

Their sum times R exp(−hR) f equals ∂_R[exp(−hR)R² f′]. Both endpoints vanish for every h≥0. In fact after angular projection the exact finite split also cancels at each h>0 by Gaussian convolution, since Dw plus the short Gaussian has the original covariance. For the extension to zero use the combined integral with its quartic damping. No separate inverse at h=0 is required. The first derivative is integrable also after h² dh integration, where the worst origin power is R^(p−3).

Using the gamma moments of [D375 MATCH](../d375/MATCH.md), divide each row relative to its own unsplit leading coefficient by L√a m_n, m_n=Γ(n+2)/Γ(n+3/2). The resulting values are

| Contribution from the leading interaction | Row n | Second difference |
|---|---:|---:|
| NS short, all terms in (1) | 6/(n+1) | 2 |
| NS long endpoints | −6/(n+1) | −2 |
| Ramond short | 12/(n+1) | 4 |
| Ramond long endpoints | −12/(n+1) | −4 |

The J²R term alone has second difference 2/3. For n=2 the short pieces would give 6 L m₂/(4π^(3/2)) in relative √g_B units. Acting with the mixed scalar Laplacian on that spurious term would give an enhanced 2π times this coefficient. The partners cancel before this derivative, for every y. This establishes zero **change** in the constant-background scalar extraction due to this strip reassignment. It does not equate a propagating scalar experiment with that derivative.

Cut the long R integration at R_* and leave the split untransported. Integrating the boundary term in h and dividing by the *full* row as above leaves

    2 (p−2r_*²) r_*^(p−2) exp(−r_*²) / Γ(n+2),   r_*=√a R_*.

At r_*=1 the second difference is −2/e. The complementary interval supplies +2/e. This is a finite false result from retaining only part of the integration even when the induced vertices are correct. The finite split keeps the gauge orbit once. An additional nonconstant gauge conversion must travel inside the short average, so differentiating it can generate more vertices.

## One local charge and source representative of this transport

The explicit lift clarifies which part of a marked trace the calculation can fix. Eliminate the exceptional Gaussian once. Write Y=mᵀXΛ, I=−aR²+z+Y and log ρ=−hR+mᵀAm/2+I, suppressing factors independent of the charged variables. Define an even field change old=new+L V, with

    V_w=∂_{wbar} I/2,   V_wbar=∂_w I/2,   V_m=−h A⁻¹XΛ/2,

and zero on the other fields. Both orientations carry the conjugate gauge weights, so the change commutes with the compact gauge action. It is polynomial at coincidence. Its lift to the cotangent antifields is canonical, with the same source dependence. In the retained density the first-order change is

    sdiv V + V log ρ
    = Σᵢ (I_{wᵢ wbarᵢ} + I_{wᵢ} I_{wbarᵢ}) − (h/2) Euler_w I
      − h Y/2 + (h/2) ΛᵀXᵀ A⁻¹XΛ.

Here Euler_w counts both orientations. V_m has no dependence on m. The first line of the right side is precisely the NS heat operation and its endpoint attenuation. The second comes from substituting the odd change in the kinetic and Yukawa terms. Thus the lift gives the computed short and long contributions **before** odd saturation. The resulting superdivergence is −6aR. The same calculation with tR in place of −aR² gives 2t, whose conditional mean is only −4aR. Differentiating the mean vector on the base adds the missing −2aR from the t covariance. It is incorrect to transport only the averaged trace.

For the triplet Wᵢ=w†σᵢw, the induced change is

    V(Wᵢ)=−2aR Wᵢ + Jᵢ R + (w†σᵢ ∂_{wbar}Y + (∂_w Y) σᵢ w)/2.

There is also a derivative of V itself when differentiating with respect to the labelled triplet. The two terms together reproduce the differentiated density, so the contact from differentiating a second time is fixed. With a divergence-free leading charge q, transport the charge by δq=[V,q]. In this representative the one-ghost trace is

    sdiv δq = −q(sdiv V) = 6a qR.

It is radial in the sense of [D370](../d370/INVARIANT-RESPONSE.md). For example qR in the rescaled [D369](../d369/COMPLEX.md) coordinates is 2C times (p Ib+I pb+qb Jb+J q_odd), where the letters inside the parentheses denote that note's charged variables. There is no χλ component from this trace. The measure change −6aR supplies the partner. This equality uses the Lie derivative of the **same** volume in the bracket and the measure. It does not prove that a closed supersymmetry insertion in the string vertex implements this canonical lift. Transport of the ghost-zero density admits changes of current by conserved terms. In particular a separate calculation of the interacting antifield source is still required.

Run `python -B check_sewing.py`. The script checks the six-component seam and derivative, two exact 16-variable exterior top coefficients, the unconstrained triplet heat operation, the field lift and marked triplet, the radial identity and the boundary. It includes a reversed-sign failure. The calculation does not evaluate the interacting closed supersymmetry mark, bulk external conversion, nonconstant gauge map, or the absolute horizontal and vertical string cores. A compact extra term can be independent of L and invisible here. No inference of physical vanishing follows from invariance under changing L.
