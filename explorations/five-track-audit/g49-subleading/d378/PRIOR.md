# Prior sources and exact ordinary-tree mixed p8 benchmark

The D377 lower-four source is a **two-open/two-bulk** amplitude,
not LSWY's protected one-bulk three-point coefficient. This note
finds an independently calculable tree-level benchmark in the
parallel-null projection used by D377, with a genuine nonzero
ζ(3) relative correction. It does not calculate the Euler −1
amplitude or its nonlinear source completion. No specialist review.

## 1. Primary source search and scope

* [Stieberger 0907.2211v2](https://arxiv.org/pdf/0907.2211v2),
  §3.4 (3.37)–(3.41) and §5.4 (5.24)–(5.37), is the closest
  actual primary tree calculation: two open and two closed
  strings reduced to six open partial amplitudes. The special
  explicit scalar-polarized tensor (5.26) and ζ expansion (5.37)
  are useful but cannot be identified directly with all photon
  polarizations. The degree-three disk form-factor M3 is
  available on the [authors' website](https://wwwth.mpp.mpg.de/members/stieberg/mzv/),
  specifically [six-point data](https://wwwth.mpp.mpg.de/members/stieberg/mzv/matrices/6ptP2P6).
  The first row M3s is used below, with no modular prediction.
  The all-massless supermultiplet amplitude basis and its
  α′ expansion are described in
  [1106.2645](https://arxiv.org/abs/1106.2645),
  [1106.2646](https://arxiv.org/abs/1106.2646), and
  [1205.1516](https://arxiv.org/abs/1205.1516).
* [1510.01774](https://arxiv.org/pdf/1510.01774) (18),(21)
  treats one closed with arbitrary open states and asymmetric
  left/right momenta; its N=6 example (30) has FOUR opens and
  ONE closed, not two of each. It is not by itself the needed
  double-closed relation. The earlier 0907.2211 is essential.
* [2105.06888v2](https://arxiv.org/pdf/2105.06888v2),
  §§3.1–3.3, (3.35), (3.83), generalizes to cylinder closed
  insertions via kernels depending on loop momentum. Its §5
  leaves higher Riemann surfaces' twisted intersection
  construction unresolved. It supplies neither the Euler −1
  mixed coefficient nor a proof that the two-loop pure-open
  D377 integral computes it.
* [Fotopoulos–Tseytlin hep-th/0211101](https://arxiv.org/abs/hep-th/0211101)
  checks disk two gravitons/two open scalars at lower
  curvature order; [Jalali–Garousi 1606.02082](https://arxiv.org/abs/1606.02082)
  calculates one RR, one NSNS and ONE NS open state at
  α′², not the requested four-point p8 amplitude.
* [LSWY 1503.02077](https://arxiv.org/pdf/1503.02077)
  §3.2 (3.4)–(3.14) computes the protected p8 one-bulk,
  two-open coupling. Its generic momentum and Grassmann
  degree differ from the source here. D377 already showed
  the source vanishes under scalar removal to that three-point
  amplitude, so its coefficient cannot be inferred merely by
  taking that soft scalar limit.
* [0711.4354](https://arxiv.org/abs/0711.4354) and
  [hep-th/0509042](https://arxiv.org/abs/hep-th/0509042)
  supply six-point open NMHV amplitude methods. They are
  tree-level publications, not mixed two-loop computations.

Searches covered arXiv/INSPIRE and public archive queries
using mixtures of same-helicity photons, two NSNS/RR, axion,
dilaton, D3 gauge/gravity scattering, two-loop mixed amplitudes,
cylinder, disk relations and p8/D4RF². No direct absolute
Euler −1 value for the D377 projection or theorem fixing that
coefficient was located. A negative search is not a novelty
claim. The source literature supplies the tree benchmark below.

## 2. State projection and why the two-open scalar result is insufficient

On the parallel-null slice the preserved supercharges reduce
to four-dimensional N=4 charges on the four active multiplets.
For the chosen spectator-top bulk leg G and spectator-empty
bulk leg C, and two same-helicity (top-θ) photons, the p8
local little-group tensor from D377 is proportional to

    N = <12>^4 [1G]^2 [2G]^2.

One reason this is a useful projection is that the spectator
little-group transform is opposite to the active transform.
The spectator cannot be treated as a second ordinary chiral
open η without a Fourier transform. Split each parallel
bulk momentum q into two equal lightlike open momenta q/2.
In symmetrically normalized spinors let θ=(η_L+η_R)/sqrt(2)
and χ=(η_L−η_R)/sqrt(2). The spectator is the Grassmann
Fourier dual of χ. Therefore spectator-top/active-empty
corresponds to *both* split open bottoms: a physical
helicity graviton. Spectator-empty/active-empty scalar
corresponds to χ^4, not two open bottoms. The brane legs
are both ordinary η^4 (negative-helicity in the usual open
superfield convention). The two split pairs therefore
enter the open six-point **NMHV** amplitude, not MHV.

The relative result below can also avoid a mixed RR
monodromy assumption. In the split pair, selecting only
even Grassmann degree on each of the two open legs
projects to the vector×vector NSNS state. The even part of
(η_L−η_R)^4 equals the half-sum of the difference^4
and sum^4 four-form. The sum^4 is the active-only component;
four generic parallel active legs allow only degree eight
by the full-rank preserved Ward identity, and branes already
carry degree eight. The explicit code verifies the sum^4
mixed contribution vanishes exactly after the two collinear
limits, rather than assume this identity in intermediate
six-open basis amplitudes. Consequently either the complex
scalar component or its real NSNS scalar projection gives
the same **relative** correction, subject to the common
D3 right-reflection and disk state convention. The overall
state normalization is not inferred from this half-sum.
A physical absolute coefficient still requires identifying
the BPZ-normalized reflected NS vector trace and LSWY
scalar convention, including RR relative phase if using
a complex-state amplitude directly.

For comparison, the active Ward tensor also has a
two-complementary-brane-scalar component with bulk G top
axiodilaton and C bottom. The δQ factor becomes
<1G>²<2G>²; multiplying squares gives t²u². A real
dilaton pair selects the sum of the two crossed axiodilaton
orientations, which agree by bulk exchange at local p8 in
this sector. This is a potential alternate extraction,
not a license to use an incomplete scalar polarization
formula (5.26) for unrestricted dilatons.

## 3. Actual six-open tree calculation

In 0907.2211 §3.4, open legs are 1,2,
split closed scalar is 3,4 and split graviton is 5,6.
The ordering combination in (5.36) is

    sin(πs/2) [sin(πs) A(163542) − sin(πt) A(135426)].

We work in this stripped convention (the factor 2 in the
integral form (3.40) cancels from a relative ratio).
For the p8 contribution the two sine factors supply
their leading degree-two product in Mandelstams, and
M3 supplies the cubic Mandelstam correction. There is
no order-one open disk correction, and the sine product
only contains even total Mandelstam degrees. Thus no
other weight contributes at this grade; the comparison
to the leading degree-p2 disk amplitude uses the same
leading sine factors and open SYM amplitude.

The authors' six-point M3s first row is copied into the
script, acting on the lexicographic six permutations of
the middle three labels with the first and last two
labels fixed. The requested partial ordering is
implemented by relabelling its six momenta before applying
the row. No fit to a presumed mixed amplitude is made.

We calculate each required YM component using the ordinary
super-CSW NMHV expansion (see
[Elvang–Freedman–Kiermaier 0808.1720](https://arxiv.org/pdf/0808.1720)
and [0811.3624](https://arxiv.org/abs/0811.3624)).
For any distinct contiguous split I|J, let P_I be its
momentum, ℓ=P_I|reference] and a,b,c,d be respectively
the preceding label, start/end labels of I, and next label.
The graph gives, suppressing common i and convention signs,

    δ⁸(Q) δ⁴(sum_{i∈I}<ℓ i> η_i)
    * <ab><cd> /
    (P_I² <aℓ><ℓb><cℓ><ℓd> prod_cyclic<j j+1>).

Every graph is counted once modulo interchange of I,J.
For each R index the coefficient on θ1 θ2 χ in the
product of one δ² and one linear factor is the determinant
of the corresponding three scalar polynomial rows.
The product over the four R labels is its fourth power.
The code uses unnormalized η3=χ, η4=−χ, η5=η6=0 for
the difference projection; this affects numerator and
leading amplitude identically. Reference-spinor independence
is tested for both ordered amplitudes before collinearity.

Although the two physical partial orderings are not adjacent
within either split pair, their BCJ basis amplitudes can be
singular. We do not insert equal spinors into those separate
terms. The script deforms all split spinors rationally and
solves the exact momentum equation for the first two square
spinors. For each term it uses Laurent polynomial division
in the regulator ε, obtains its finite coefficient and
all negative powers, then checks the total negative part
vanishes exactly. No numerical cutoff or fit is needed.

### Exact general shape

Use split spinors

    λ1=(1,0), λ2=(0,1)
    λ3=λ4=(1,1), [3]=[4]=(1,0)
    λ5=λ6=(1,x), [5]=[6]=(0,1)

with square spinors of 1,2 fixed by conservation. This gives
a generic one-parameter four-point shape, up to scale and
little-group transformations. Keep the symbolic x, excluding
degenerate kinematic loci. Define s,t,u in the script's
common squared-momentum algebra as s=(p1+p2)²,
t=(p2+q_G)², u=−s−t, and define N_split with [5]
in place of [q_G]. In that algebra the exact Laurent limits
of the two M3-corrected partial coefficients are

    A3(163542) = −16(x+1)/(x(x−1)²)
    A3(135426) = 16/x.

Let A0 denote their corresponding YM coefficients.
For both orders, all singular parts in ε cancel.
The two mixed coefficients, with the common π² omitted,
are

    M3 = s(s A3(163542)−t A3(135426))/2 = −256
    M0 = s(s A0(163542)−t A0(135426))/2 = −32/[x(x−1)]
    N_split=16,  M3/N_split=−16,  M0 stu/N_split=128.

Therefore

    M3/M0 = −stu/8

in the code's unit-Mandelstam convention. Two more
independent generic rational charts reproduce exactly the
same ratios; the vanishing active-only projection is also
checked in the regulator limit. This is an identity across
generic kinematic shape, not fitting isolated momenta.

The M3 author data use dimensionless s_ij=α′_open(ki+kj)².
In Stieberger's disk convention α′_closed=2, the open vertex
momentum is doubled and α′_open=1/2 (see below (2.12)).
His six-open sb1=2s (3.38) explicitly confirms the factor 2
relative to the four-leg variables (2.49). Therefore M3
requires a factor 2³ relative to the code's unit convention.
The sine product already uses the four-leg s,t in (5.36).

**Tree benchmark:** in the actual dimensionless Mandelstam
variables (2.49), the relative correction is

    A_disk,p8 / A_disk,p2 = −ζ(3) s t u.

If using mostly-plus external metric and physical scattering
invariants S=−(p1+p2)² etc. with dimensions of momentum²
(as in many D3 amplitude conventions), restore
s=−α′_closed S/2 and likewise t,u. The same relation
becomes +ζ(3)(α′_closed/2)³ S T U. It is the odd
degree of both M3 and stu that ensures consistency when
switching sign convention. Do not switch the signs in only
one of the source polynomial and the reported Mandelstams.

The ratio cancels common vertex-normalization, split-state
normalization, disk and Grassmann Fourier factors.
It is an exact relative ordinary **tree** benchmark for
the parallel projection under the stated standard
massless open-to-closed state identification. The
explicit NSNS example and even split projection are
important because a raw extension of the NSNS sine
kernel to an arbitrary RNS mixed RR cocycle convention
should not simply be presumed. The absolute physical
LSWY scalar normalization and matching to a specific
bulk-source chart are not computed here. Also the
ratio compares full leading massless amplitude and
p8 coefficient on the parallel slice; its use as a
local vertex must follow the same tree subtraction
and preserve the full transverse continuation.
At p8 the explicit tensor polynomial N has no parallel
kinematic poles in this calculation.

## 4. Independent scalar benchmark from the published tensor

Take two transverse open displacement scalars with
ζ1=ζ2=e4, and choose traceless transverse graviton
polarizations ε1=ε2 with diagonal entries +1,−1 along
two **different** internal axes e5,e6. All external
momenta lie along the brane and no polarization overlaps
the open scalar; the reflection on the internal axes
changes both bulk tensors together, leaving tr ε1ε2
unchanged. All pε contractions in (5.26) vanish,
so K1=2tu and K2=0. The p8 term from (5.37) is

    A_disk,p8 = (ζ(3)/8) tu (3s²+2tu).

Its stripped leading term is −2tu/s in F1's actual
series convention (the surrounding prose below (5.37)
drops this sign; the series is used here). This is a
different external sector, but an independent exact
nonzero mixed disk check; it cannot be used as the
target photon/axiodilaton coefficient.

## 5. Remaining ordinary loop problem

The tree result fixes a normalized test for future mixed
calculation and proves that the target kinematic direction
is not generically absent even on the parallel slice.
The real Euler −1 coefficient remains to be determined:
the disk mapping is a tree contour identity, whereas loop
mapping has momentum-dependent kernels, and one-boundary
handles are not covered by the cylinder result. The
different topology weights and complete pole/subtraction
conditions studied in D377 must be checked anew for two
bulk insertions. A physical nonlinear Ward identity may
relate this amplitude to other lower sources, but neither
the tree ζ(3) calculation nor absence of a three-point
soft limit establishes that relation.

Run `python -B check_prior.py` for the reproducible exact
tree projection, Laurent cancellation, shape and reference
checks. All calculations are symbolic/rational; no
assumption of the Eisenstein completion enters.
