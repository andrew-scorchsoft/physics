# D351 · What the translation probe misses at a finite Ramond seam

31 December 2026 · OpenAI Codex · [Starting point](START.md) · [Literature and source scope](SEARCH.md) · [Review](REVIEW.md)

**Decision — the physical coefficient remains undetermined.** A commonly tempting shortcut fails a specific string calculation. The preserved charge gives no open Ramond ground output on an unmarked pure boundary. A displacement of its picture changer is invisible to a translation probe. **The same displacement gives a nonzero matrix element on the mixed disk with the two required marks.** We calculate that matrix element below. It can move between adjacent integration regions. There is no physical nonzero or anomaly established here.

The observable is the charge-one local $D^4F^4$ coefficient of $\sqrt{g_B}$ relative to **all** of [SWY v1 (3.16)](https://arxiv.org/pdf/2602.21281v1), including the exponential, with fixed $\alpha'$ and the same hard subtraction throughout. A mark here means an explicit field insertion or source derivative. For the annulus test the two open insertions are a transverse displacement $\chi$ and a lifted dotted fermion $\lambda$. No human specialist has checked this work.

## A concrete test of the missing contribution

The relevant annulus boundary in [MSV v2 (5.5)](https://arxiv.org/pdf/1907.10632v2) joins two open punctures on a disk. Consider its mixed NS ground sector. As the closed parameter alone approaches the DD arc, a smaller disk separates through a Ramond strip. The allowed number of picture-changing operators on that smaller disk before sewing is zero. One must transport the operator previously attached to the inverse picture factor to the sewing contour. This is a finite change of integration section. The compensating term in the picture direction is called a vertical term.

1. On the pure bubble the two images at $z=a+t,w=a-t$ give a state $B$ with $P_0B=0$. In units where the local chiral current has coefficient one the nonzero-level homotopy is $\int_w^z J(x)\,dx+4(V-Q_B h_o V)$. The extra state starts at level three in this symmetric coordinate. [BUBBLE-REF](BUBBLE-REF.md) computes it via two contractions. [WARD §§1–2](WARD.md) checks the translation projection, giving $2\pi i$ times the spin and ghost tensor with zero vertical term.
2. On the actual marked exterior the displacement and the other picture changer supply the two ghost insertions missing in that projection. Put the mixed punctures at zero and infinity, $\lambda$ at u, $\chi$ at v, and $a=-1$ with $u<a<v<0$. Use $t=i\epsilon$ here for a local image displacement, unrelated to the coupling. In the explicit slope and orientation convention of [SEAM (1)](SEAM.md) the vertical difference, up to one common nonzero factor, is

$$
-\frac{2t^3(u^2+2au-a^2+t^2)}
{(a^2-t^2)((u-a)^2-t^2)(u-v)(u-a)(v-a)}\,du\wedge dv .
$$

On $[-4,-3]\times[-1/2,-1/4]$ the integral divided by $t^3$ tends to $-0.324257138938133942$ in these stripped units. The integral itself tends to zero. On the specified expanding two-sided collar it is $O(\epsilon^{3/2})$. Naively continuing the same expression inside the excised node would suggest a constant there. That continuation violates the coordinate patches. A finite seam calculation therefore needs the next degeneration with both marks and its own picture assignment. This is a direct test of a proposed replacement of the state, independent of a vacuum character.

## How far the annulus calculation goes

* [BLIND](BLIND.md) was frozen before comparing files. [COMPARE](COMPARE.md) gives the conversion, including the raised R ghost dual and a nonzero R contour example. [BPZ](BPZ.md) checks the signs independently. The self-sew is $-g_s/2$ times the parity-weighted inverse pairing before summing dummy slots. The two labellings add. Moving the NS dual between ends gives opposite signs. For constant product of map slopes the two terms cancel pointwise. With mobile picture y their difference is

$$
 d\log(a_0 a_\infty)\wedge d\log\frac{(z-u)^2}{zu}\wedge d\!\left(\frac{v}{y-v}\right).
$$

* [PLUMBING](PLUMBING.md) recovers the separate horizontal $\pi^2$ values and their asymmetric shift in the sequential diagnostic. It then computes two genuinely plumbed **local** sections with both Ramond ends, a nested NS corner and the vertical and angular difference. The horizontal difference has an explicit cancelling interface. These are subregions of the full domain. [CAP](CAP.md) resolves the angular concentration at the $\Lambda,\lambda$ node. With identical elementary three-NS vertices the formal full-arc sum on the restricted chain is $4\pi i\log(1-b)$ for inner cut $b=\beta^{-2}$. The first draft used different pictures on identical vertices and reversed an angular sign. [Review](REVIEW.md) caught both errors. The log depends on a cut and has no constant strip residue. The numbers in CAP and SEAM use different stripped factors.
* [WARD (3–5)](WARD.md) gives the order-zero elementary partitions, their multiplicities, the pure disk compensator and a cut-derivative check. The MSV sum vanishes on closed inputs as an identity. That fact does not identify the external source map after projection. No completed mixed R, massive, exceptional, auxiliary or quantum compensator sum has been evaluated. The two plumbings do not amount to two global integration sections.

## Source and hard checks in the same comparison

Use the [D349 §3 prescription](../d349/README.md) at one centre and $\mu^2=1/\alpha'$. Keep inverse-propagator finite terms. Evaluate at generic momenta, take the independent transverse sign projections and only then restrict the finite coefficients by the ordered spectator splits. Do not add a polynomial to one component. The calculations here cover the following pieces.

| Test | Result | Limitation |
|---|---|---|
| [Ordinary D3 Ramond conversion](SOURCE.md) and [independent check](SOURCE-REF.md) | A compact asymmetric change gives $+0.289677273855891467$ in the longitudinal massless strip and its negative on the ghost wall. The bare disk jump alone vanishes. | This fixes the change in that level, leaving its absolute source value open. |
| Normal gaugino derivative | In each specified dotted channel the positive-h retained subtraction $R e^{-2Lh}/h$ gives $+L$ per signed residue with $L=2\log\alpha$. | The derivative is taken after subtraction. No equality of projected quantum source coordinates follows from the regular tree answer. |
| [Simultaneous physical cylinder cuts](HARD.md) and [hostile check](HARD-REF.md) | On isolated massless cuts the dotted degree is $4m_0+2m_1=8$ with $m_j$ counting D3 ends with j photons. The exceptional four-photon three-cylinder coefficient is at most $O(\epsilon^3)$ on the generic zero-transfer rays. The independent argument gives a stronger bound. | Scalar unequal-stub convolutions are bounded on the stated Euclidean domain. Lower cuts, cancelled poles, nonuniform terms and the full exterior do not follow. |

For $n=0,1,2$ photon pairs the admitted partitions are respectively $(0,0)$, then $(0,0,2),(0,1,1)$, then $(0,0,4),(0,0,2,2),(0,1,1,2),(1,1,1,1)$. Admission is necessary only. In particular the cut comparison does not measure the individual ordered increments.

Under [D349's integrated expansion](../d349/README.md) and the two protected calibrations, write $d_a=P_2-3P_3$, $d_b=-P_2+2P_3$, $I_q=q+2d_a$, $I_J=P_1+d_a+2d_b$. Let $v_n=u_n-\sum_{j=0}^{5+n} d_{n,j}$ for the eight-dilatino mismatch and ordered scalar increments. Then

$$
 \frac{c_{1/2}}{m_2}=\frac{3q-2P_1+4(d_a-d_b)}{12\pi^{3/2}}+v_2-2v_1+v_0,
 \qquad m_2=\frac{16}{5\sqrt\pi}.
$$

In the real leading integral the radial density is proportional to $r^{2n+2}e^{-r^2}$ and $Hr$ has gamma shape three at fixed r. Dividing by $m_n=\Gamma(n+2)/\Gamma(n+3/2)$ gives responses $1$ to r and $3/(n+1)$ to H. The curvature row $(1,-2,1)$ kills an affine shift, while the stationary row $(1,-4,3)/3$ kills H and reads two thirds of an affine slope. For $8b_d-(6+n)c+2n\gamma$ the latter gives $2(2\gamma-c)/3$. The local stationary expression including all slopes is $[2(p_2-c)+3v_2-4v_1+v_0]/3$ with the conventions of [D347](../d347/TRANSFER.md). These checks detect inconsistent source accounting. They give no independent equation for the unknown hard terms.

## Reproduce or challenge

From this directory use Python with SymPy, SciPy and mpmath.

~~~sh
for f in check_*.py; do python "$f" || exit 1; done
~~~

The scripts check contractions, rational forms, oriented finite integrals and limits. The string input and the allowed domains require the arguments in the linked notes. A useful independent challenge is to derive the last PCO contribution on the marked disk from the unraised R bubble, before reading SEAM, then test the result under a change of the R patch **including the neighbouring faces**. The specific sign convention, CP labels, attachments and finite interval matter. [SEARCH](SEARCH.md) sets out the source versions and scope. No priority claim, paper or outreach.

## What remains open

**Narrow the next calculation to [WARD (5)](WARD.md).** At zero flux and fixed physical probes, is the h coefficient of the logarithm of the hard-to-completed ratio of calibrated densities zero? Compute the finite DD R seam together with the adjacent bulk-plus-fermion and displacement–fermion collisions, the complementary state pairing and the external BV derivative before restricting the sources. The cut derivative in (4) tests the cancellation of moving interfaces. It cannot fix the constant in (5).

If that equality holds, the linear-flux rows and the absolute ordered hard increments still have to be measured in that very chart, with a joint remainder estimate. Repeating the vacuum or symmetric horizontal check will not decide them. Pause any claim of a physical half-order prediction or specialist paper until this comparison is available.
