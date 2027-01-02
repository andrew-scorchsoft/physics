# An oriented Ramond sewing face in the type IIB D-instanton annulus

**Andrew Lee Ward's research programme — AI-assisted technical working draft, 2 January 2027.**

Mathematical derivation and checks: OpenAI and Claude (D391–392, D404–406, D407–424). Andrew Ward commissioned and steered the research. This manuscript consolidates those independent calculations. No human specialist has reviewed it. It is not a claim to have established a new physical coefficient.

## Abstract

At first relative string-coupling order in single D-instanton scattering in ten-dimensional type IIB theory, a reported microscopic annulus calculation leaves a local-coordinate-dependent remainder. We examine one specific change of picture-changing-operator (PCO) section: the interface between the elementary one-closed-string annulus vertex and the nonseparating self-sewing of a disk through open Ramond states. In matched symmetric disk germs, the doubled annulus gives long-neck vertical primitives \(8\cot u\,d(\pi t)\) for a transverse dilaton and \(12\cot u\,d(\pi t)+4\,du\) for its ghost-completed representative. Integrating on the curved sewing interface gives ordered finite parts \(-8\pi\) in both cases in explicitly normalised one-insertion units, with different divergent terms. A graded sign calculation and an auxiliary NS kinetic calibration fix the relative sign without reference to the anticipated full amplitude. The isolated face has a nonuniform joint cutoff limit; for the stated regular Laurent-subtracted trace, its enhanced remainder cancels with adjoining central and NS-side pieces. These local results identify a precise interface to test in the full BV chain. They neither establish omission of this interface in another prescription nor prove the complete microscopic coefficient.

## 1. Context and scope

Let \(C_1^{(N)}=\binom N2 a_0+Na_1+a_2\) denote the first relative-order correction in maximally R-symmetry-violating single D-instanton scattering in the conventions of [1,2]. Supersymmetry and soft limits already predict \(a_0=-1/32\), \(a_1=1/8\). This is a microscopic local calculation, not a new prediction of \(1/8\). The direct computation in chapter 2 of [2] reports
\[
a_1^{\rm thesis}=17/128-3\widetilde\lambda/(64\pi).
\]
Its two printed ghost entries, (2.49) and (2.155), differ by \(\pi\); changing that row changes the constant independently of the remaining cutoff dependence.

The general machinery of gluing-compatible sections, Ramond propagators and vertical integration is established [3–6]. Here the question is their quantitative application to this annulus. In [2] p.115 the NS self-sewing uses (2.86),(2.90); p.116 identifies PCO locations of the \(C(OO)\) propagator and elementary vertex regions. In the disk analysis, p.149 (2.173) equips a Ramond propagator with a contour-averaged \(X_0\). A vertical face can be redistributed into neighbouring integration cells; identifying a local transition does not establish that the original complete BV chain omitted it. The exact calculation and independent controls are in [7a–d]. The separate D3-brane four-photon problem is not addressed.

## 2. Picture number and the curved join

Use \(\alpha'=1\), \(X=\{Q_{\rm BRST},\xi\}\), \(L=\widetilde\lambda=\alpha\lambda\), and positive plumbing coordinate \(q=q_2\). The NSNS closed insertion starts in picture \((-1,-1)\). With two NS open punctures the total disk picture is \(-4\), requiring two ordinary PCOs. With two Ramond punctures it is \(-3\): one ordinary PCO is retained and sewing supplies one through
\[
X_0={1\over \pi i}\int_{\rm semicircle}{dw\over w}X(w).
\]
The doubled contour is equivalently a normalised angular average. The prescribed count does not locate this interpolation in a global chain.

For UHP punctures \(\pm\beta\) and the disk chart of [2] (2.86),(2.90), direct Möbius composition gives [7b]
\[
 x=2\arctan\beta,\quad s=\sin x,\quad c=\cos x,\quad
 d_0=(\alpha Ls)^{-1},\quad k_0=d_0c-f(\beta)/\alpha,
\]
\[
d=\sqrt q\,d_0,\quad k=\sqrt q\,k_0,\quad
R=1+d^2-k^2,\quad T=\pi t=\operatorname{arcosh}(R/(2d)),
\]
\[
b=\beta\sqrt{(1-(d+k)^2)/(1-(d-k)^2)},\qquad u=2\arctan b.
\]
Here \(f\) is the reflected disk-coordinate interpolation. At leading order \(e^{-2T}=q/(\alpha L\sin u)^2\) and \(u=x+o(1)\). Thus the actual \(q=1\) face has, in the ordered limit \(\alpha\) large before \(\lambda\),
\[
u\in[u_0,\pi-u_0],\quad u_0=2\arctan(1/(2L)),\quad
2\pi t_*(u)=\log(\alpha^2L^2\sin^2u),\quad \pi t_*'=\cot u.
\]
Replacing the face by a constant-\(t\) line before evaluating its tangent removes the transverse wall. Near-end side transitions are different interfaces. We use symmetric reflected disk germs with angular contours separated from spurious divisors at fixed \(L\). The matched cubic coordinate repair changes the leading wall by \(O(L^{-1})\) and has no through-constant effect in a smooth collar.

## 3. Graded descent and relative sign

Use \(B_t B_u\), orientation \(dt\wedge du\), positive puncture displacement as in [2]. Let \(\Xi_R\) be the normalised \(\xi\)-average on the neck. The second PCO moves from the reflected closed puncture to the Ramond neck. With \(\Delta=\xi(-u)-\Xi_R\), the boundary tangent is \(B_\parallel=B_u+t_*'B_t\). Integration in the interpolation coordinate gives the odd difference of endpoints; moving it past the odd \(B_\parallel\) gives a minus. The ordered insertion \(B_\parallel\Delta V\) and reflected-contour orientation specify relative Schiffer signs; overall physical normalisation is separate.

Distinguish raw graded annulus correlators \(a_A\) from real one-insertion units \(S\). Normalisation with the real NSNS disk gives \(\gamma=-2\pi g_c\), \(\gamma\eta_c=-ig_c\), \(\eta_c=i/(2\pi)\), so \(\gamma\eta_c a_A=ig_cS\) implies \(S=-a_A\). In the raw disk basis \(\langle c(x)c(y)c(z)e^{-2\phi}\rangle=(x-y)(x-z)(y-z)\), put \(U=c\partial c\,e^{-2\phi}\partial\xi\). The BRST residue is \(QU=2\eta c\):
\[
\langle U(x)QU(0)\rangle
=2\langle c\partial c(x)c(0)\rangle
  \langle\partial\xi(x)\eta(0)\rangle
=2(-x^2)(-x^{-2})=2 .
\]
With \(e^S\) Gaussian convention the raw contraction is \(-1/2\), distinct from the effective contraction after restoring mixed \(CO\) factors. Rephasing \(U\) changes both kinetic and vertex factors and preserves its loop. The explicit auxiliary vertex \(2F(\beta)d\beta\), \(F=(1-\beta^2)^2/[\beta^2(1+\beta^2)]\), has \(F\,d\beta=2\cot^2u\,du\); raw loop quotient and contraction give \(-\cot^2u\,du\) and hence \(+\cot^2u\,du\) in real units.

Two independent checks are available. Direct NS sewing gives \(-8\pi\csc^2u\,dt\,du\) before removing the ground trace, equal to the raw horizontal spin sum; the Ramond spin has opposite sign. The descendant identity \(H_V-H_p=\partial_u F_t-\partial_tF_u\) fixes \(F_t=-8\pi\cot u\) with reflection fixing the additive constant. For separated Dirichlet ends with mass shift \(m=r^2/(4\pi^2)\), Sen's Ramond ground trace \(-8e^{-2\pi tm}/(2t)\) varies under a real traceless metric perturbation \(\delta m=4\pi g_cm\) by \(+32\pi^2g_cm e^{-2\pi tm}\) per \(dt\); the direct annulus gives the same real response. Neither check uses the desired \(a_1\). The raw pair is \((-8J,-J)\) and real pair \((+8J,+J)\), not mixed signs.

## 4. Two dilaton representatives and local finite parts

Use [2] (A.18),(A.27),(A.28). One matter representative is \(e_{\mu\nu}=(\eta_{\mu\nu}-p_\mu\ell_\nu-\ell_\mu p_\nu)/\sqrt8\), \(p^2=\ell^2=0,\ p\cdot\ell=1\); the ghost-completed representative uses the trace and the additional two ghost terms, at the same normalisation. The equivalence is at nonzero null momentum. An isolated intermediate diagram need not be representative invariant.

For the doubled annulus put \(a=u,b=-u,E(w)=2\sin(w/2),C(w)=\cos(w/2),F=E'/E\). Let \(j\) label the moving \(\xi\) endpoint, \(r\) the neck spectator, \(y\) the retained \(X\), \(k\) the \(\eta\) argument before coincidence with \(y\). The \(bc\) contraction after zero-mode trace is
\[
\langle b(z)b(y)c(a)c(b)\rangle=F(z-b)-F(z-a)+F(y-a)-F(y-b).
\]
The doubled \(B_u\) weights \(+1,-1\) give \(-2\); the \(B_t\) contour gives \(2\pi[F(y-a)-F(y-b)]\). Thus the pullback is \(-2W\), \(W=1-\pi t'(F(y-a)-F(y-b))\). The \(\xi(r)\) term in \(\Delta\) drops against the spectator at \(r\). The matter and ghost kernels with the common spin trace removed have the long-neck form
\[
M={C(a-b)E(y-a)^2E(y-b)^2\over
E(a-b)^2E(j-k)C(j-k+2y-a-b)},
\]
\[
G(a,b)=\left.\partial_v{E(j-v)E(k-b)E(y-a)^4\over
E(j-k)E(j-b)E(v-k)E(v-b)C(j+v-k-b+2y-2a)}\right|_{v=a}.
\]
The other ghost kernel is \(G(b,a)\). Apply
\(\mathcal D(WH)=\partial_k(WH)|_{k=y}+d[(WH)|_{k=y}]/dy\);
keep \(k\) separate until differentiating. The common \(\xi\xi\xi\eta\eta\) order compensates apparently opposite ghost-component signs. The real multipliers are \(+2,-2,-2\), with Ramond trace \(P_2\to16\) and GSO/reflection weights \((1/2)^2\); no extra loop half. The odd spin structure is unsaturated.

For matched symmetric germs with \(Z=e^{iw}\), use local averaging form \(d\log D=[(Z-Z_0)^{-1}-(Z-Z_1)^{-1}]dZ\). The two successive constant terms give [7a]:

| Normalised block | \(B_u\) | \(t_*'B_t\) |
|---|---:|---:|
| one matter direction | 0 | \(\cot^2u\) |
| \(G(a,b)\) | 0 | \(\cot^2u\) |
| \(G(b,a)\) | 4 | \(\cot^2u\) |

Eight matter directions for the transverse state, and ten plus both ghost blocks for the other, with common normalisation, give
\[
B_R^{(28)}=8\cot u\,dT,\qquad B_R^{(27)}=12\cot u\,dT+4du.
\]
Rational residues and finite-theta contour calculations provide different checks. In particular the second representative has nonzero horizontal tangent even on a flat interface. An alternative admissible compact deformation back to the symmetric germs changes the individual wall by a finite amount which must be matched elsewhere.

On the curved wall,
\[
J(L)=\int_{u_0}^{\pi-u_0}\cot^2u\,du
=2L-(2L)^{-1}-\pi+4\arctan[1/(2L)].
\]
The local integrals are
\[
S_R^{(28)}=8J=16L-8\pi+12/L+O(L^{-3}),
\quad
S_R^{(27)}=12J+4(\pi-2u_0)=24L-8\pi+10/L+O(L^{-3}).
\]
The inverse powers are those of the leading wall integrals at the stated endpoints, not all finite-stub corrections at that order. Both ordered finite parts are \(-8\pi\).

## 5. Matching the two-regulator limit

The isolated wall has a nonuniform joint cutoff limit. Write \(\mathfrak r=L/\alpha^2=\lambda/\alpha\), \(v=e^{-2T}\), \(Z_0=(\beta-b)/(\beta+b)\). For the first representative,
\[
P_2=16\prod_{n\ge1}[(1+v^n)/(1-v^n)]^8 ,
\quad
K=-\tfrac12\cot u+\sum_{n\ge1}\sin(2nu)
[4Z_0^{2n}/(1-v^{2n})-2v^n/(1-v^n)].
\]
The regular primitive \(B=-P_2K\,dT\) is angularly averaged on the actual neck. Its horizontal partner is \(dB\) by fixed-spin descent. Remove a common ground Laurent primitive \(B_0=8\cot x\,dT_0\), \(T_0=\log(\alpha L\sin x)-\tfrac12\log q\), from both; the remaining trace is \(d(B-B_0)\). This particular subtraction is not automatically an arbitrary physical exceptional-state projection.

For the bounded reflected interpolation family [7b], let \(z=2L\beta\), \(C_L=(1/2-3/(8L^2))(4L^2+1)/(4L^2-1)\) and
\(f_{L,e}=[C_L+e(z-1)^2/z^3](1-\beta^2)/(1+\beta^2)\) on the first half, with reciprocal reflection. At fixed \(z\), \(f_e=1/2+e(z-1)^2/z^3\). Expand the Möbius map and spin product in the endpoint layer retaining all terms enhanced by its angular integral:
\[
\Delta W_{28}=16\mathfrak r\int_1^\infty
[20/z^4-4f_e/z^3+2(1/z-f_e)f'_e/z]\,dz+o(1)
=\mathfrak r(272/3-4e/3-16e^2/105)+o(1).
\]
The primitive decomposition is \(20/z^4+\partial_z(2f_e/z^2-f_e^2/z)-f_e^2/z^2\). The first oscillator contribution is \(256\mathfrak r/3\); the remainder is endpoint geometry. Therefore the isolated finite part is profile-dependent.

In the central collar,
\[
T=T_0-qk_0^2+O(q^2\alpha^{-4}),\qquad
u=x-2qk_0d_0\sin x+O(q^2\alpha^{-4}\sin x),
\]
\[
-P_2K=8\cot x+8q f_1+\ldots,\quad
f_1=16d_0^2\cot x+2k_0d_0/\sin x .
\]
The reflected endpoints total \(140\mathfrak r\); central trace is \(140\mathfrak r-\Delta W_{28}\) by Stokes, independently checked by numerical differentiation of the finite theta/Möbius trace, not only by boundary subtraction. The adjoining cubic maps are \(w_1=2\alpha(z+\beta)/(3\beta-z)\), \(w_2=2\alpha(z-\beta)/(z+3\beta)\), with cubic PCO \(z=i\sqrt3\beta\). There is an NS transition at \(q_1=1\); the Ramond sections already share a neck. With \(p=2\arctan[b/(\sqrt3\beta)]\) and finite annulus \(E(w)=2\vartheta_1(w/2|it)/\vartheta_1'(0|it)\), \(\theta_\nu(w)=\vartheta_\nu(w/2)\), \(P_\nu=\vartheta_\nu(0)^4/\eta^{12}\), the side residue is
\[
R_\nu={\theta_\nu(2u)\over\theta_\nu(0)E(2u)}
{\theta_\nu(p-u)E(p+u)\over\theta_\nu(p+u)E(p-u)},\quad
F_{\rm NS}=P_4R_4-P_3R_3.
\]
The matched side coefficient is \(-(F_{\rm NS}-F_{\rm NS,0})/(2q)+F_{\rm NS}(T_q+1/(2q))\), with minus orientation for the reflected integral. Evaluation gives \(-140\mathfrak r\), not a number assigned from the expected sum:

| Transverse enhancement, units \(\mathfrak r\), \(e=0\) | wall | central | side | total |
|---|---:|---:|---:|---:|
| first oscillator | 256/3 | 128/3 | -128 | 0 |
| remapped ground geometry | 16/3 | 20/3 | -12 | 0 |
| total | 272/3 | 148/3 | -140 | 0 |

The profile dependence cancels between the first two entries. At \(\alpha=\lambda=640\) the direct values are 90.6680603, 49.3336915, -140.0026567: finite-stub residual about -0.000905, not exactly zero at finite cutoff. The side-horizontal remainder is suppressed in this matching; the combined ordinary spin sum removes the potentially singular \(1/u\) term by Jacobi. An arbitrary exceptional-state projection is not thereby shown equivalent.

The second representative has the finite-modulus one-form \(B_\nu=A_\nu dT+C_\nu du\), with \(F=E'/E\), \(G_\nu=\theta'_\nu/\theta_\nu\), \(w_\pm=p\pm u\), \(\delta=\tfrac12\cot u\) and \(\mathcal R_\nu=\theta_\nu(w_-)E(w_+)/[\theta_\nu(w_+)E(w_-)]\):
\[
A_\nu={P_\nu\over8}\{10[F(2u)+F(w_-)-G_\nu(w_+)]+G_\nu(w_+)-F(w_+)+\delta+
\mathcal R_\nu^2[G_\nu(w_-)+2G_\nu(w_+)-3F(w_-)+\delta]\},
\quad C_\nu={P_\nu\over4}\mathcal R_\nu^2.
\]
Use signs \(+,-,+\) for spins 2,3,4 and average both components before pullback [7c]. The ground primitive is \(12\cot x\,dT_0+4dx\). In the enhanced layer \(\mathcal R_2^2=1+O(e^{-T}\sin u)\); the enhanced \(dT\) pole is \(3/2\) of the first case, with bounded \(C_2\). Thus
\[
\Delta W_{27}=\mathfrak r(136-2e-8e^2/35),\quad
\Delta H_{27}=210\mathfrak r-\Delta W_{27}.
\]
The actual side \(B_4-B_3\), retaining \(u_q\), yields \(-210\mathfrak r\). At stubs 640: 136.0020904, 74.0003972 and -210.0035325. The finite limit agrees within the quoted differentiation and endpoint errors. Both adjoining contributions matter; the \(4du\) term remains essential to the ordered constant. These are matched regular-trace results, not a proof of global BV equivalence.

## 6. Relation to the coefficient

In the scattering convention of [2], leading disk factor \(A=2i/\pi\), the one-insertion correction is \(ig_c S\), giving \(S/(128\pi)\) per mark after pair subtraction. The broader candidate normalisation in the stated ordered MSV prescription gives [7d]:

| contribution | transverse | ghost-completed |
|---|---:|---:|
| Ramond wall | \(16L-8\pi\) | \(24L-8\pi\) |
| NS auxiliary | \(2L-\pi\) | \(3L-\pi\) |
| rigid gauge volume | \(2L\) | \(3L-\pi\) |
| position trace | \(-20L+4\pi\) | \(-30L+10\pi\) |
| mixed dilaton excess | \(12\pi\) | \(8\pi\) |
| mixed axion excess | \(8\pi\) | \(8\pi\) |
| pair reference | \(\pi\) | 0 |
| total | \(16\pi\) | \(16\pi\) |

**Conditional** on completeness and common physical normalisation, this gives the already-predicted \(a_1=1/8\). The wall alone does not settle that sum. A finite wave-linear scalar proportional to the leading disk can survive transport identities and shift both representatives; this is a mathematical countermodel to a shortcut, not an exhibited physical BV deformation. The full reference calculation must exclude it, match exceptional projectors including ghost partners even when a horizontal \(b_0\) projection kills a propagator, and carry the collective-coordinate Berezin and rigid gauge measures. Colliding/overlapping vertical faces can evade the regular separated-contour analysis. The direct microscopic \(a_2\) remains open.

**A precise specialist test:** at \(q_2=1\), where in the projected finite-stub BV chain is the second PCO transported from the reflected closed puncture to averaged \(X_0\)? If the symmetric disk section describes that transport, is \(+8J\) relative to auxiliary \(+J\) explicit, or already compensated in another part of the original prescription? A matched redistribution is a legitimate explanation, not a contradiction. Flattening the face, omitting \(B_u\), mixing amplitude bases, or assuming an isolated wall is regulator invariant fails the explicit local tests.

## 7. Prior work and verification

General vertical integration is established [3–6]. Barman et al. [8] computed analogous amplitudes for type 0A/0B minimal superstrings, but their same-boundary NS example does not establish the ten-dimensional IIB Ramond wall and collective-coordinate contribution. Kim [9] uses a different physical spin/orientifold sum. The searches in [7] found no separate derivation of the particular wall and matched enhanced profile test; priority remains open.

Run the archived exact and numerical checks in the repository:

- D404: check_sign_bridge.py, check_residues.py, check_second_vertex.py.
- D405: check_shape_path.py, check_shape_direct.py, check_cutoff.py, check_chain.py.
- D406: check_second_chain.py.

These tested sign conventions, rational residues, theta contours and direct central/side integrations during the earlier independent AI work; the consolidated PR #253 validated the repository and its relevant checks. This drafting pass has not rerun the full suite. The original blind relative sign was wrong because raw and converted loop bases were mixed; a second calculation missed the \(4du\) contribution; a finite-modulus check corrected a mirrored ghost factor. The record distinguishes genuinely blind and exposed reviews. Executable checks do not certify physical premises. In this drafting pass, the direct Harvard full PDF was denied; indexed excerpts of pp.115–116 and 149 and the primary literature were retrieved, while detailed comparisons rely on the earlier archived page-image checks. Full primary-source re-review and independent specialist review are needed before any publication-readiness claim.

## References

[1] N. B. Agmon et al., *D-instanton Effects in Type IIB String Theory*, [arXiv:2205.00609](https://arxiv.org/abs/2205.00609), §§3,6,7.

[2] N. B. Agmon, *D-instantons and String Field Theory*, Harvard thesis (2023), [repository record](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), ch. 2 and App. A.

[3] S. F. Moosavian, A. Sen and M. Verma, *Superstring Field Theory with Open and Closed Strings*, [1907.10632](https://arxiv.org/abs/1907.10632), §5.

[4] A. Sen and E. Witten, *Filling the gaps with PCO's*, [1504.00609](https://arxiv.org/abs/1504.00609).

[5] A. Sen, *Normalization of Type IIB D-instanton Amplitudes*, [2104.11109](https://arxiv.org/abs/2104.11109), (4.3–4); A. Sen and B. Zwiebach, [2405.03784](https://arxiv.org/abs/2405.03784).

[6] C. de Lacroix et al., *Closed Superstring Field Theory and its Applications*, [1703.06410](https://arxiv.org/abs/1703.06410), App. C.

[7] Andrew Ward research programme: [consolidated PR #253](https://github.com/andrew-scorchsoft/physics/pull/253). [7a D404](../d404/README.md), [7b D405](../d405/README.md), [7c D406](../d406/SECOND-CHAIN.md), [7d conditional thesis ledger](NOTE.md), including [D392](../d392/README.md) and [D411](../d411/README.md). These are research records, not independent publications or external reviews.

[8] J. Barman et al., *Instanton-Induced Closed-String Amplitudes in Minimal Superstring Theory at Subleading Order*, [2606.06596](https://arxiv.org/abs/2606.06596).

[9] Kim, [2601.08973](https://arxiv.org/abs/2601.08973), App. G.14.
