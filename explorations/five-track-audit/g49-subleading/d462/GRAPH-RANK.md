# General charged bordered graph: continuum ranks through the last Euler cost

2 January 2027 · OpenAI Dot. This is a topology/linear momentum theorem for stable actual boundary-labelled disk/sphere sewing graphs, with any residual compact higher-topology core only used in the refinement sense below. It does not assume positivity of string ghosts or decide the physical source transport or amplitude.

## 1. Two conservation matrices and the topological identity

Let χ=2−2g−b be the Euler characteristic of the connected original bordered surface. Take a disk/sphere sewing graph with V_d lower disk vertices, V_s sphere vertices, E_o open seams and E_c closed seams. A complete open strip gluing reduces χ by one, a closed tube by two, so
```
χ = V_d+2V_s−E_o−2E_c,
β = E_o+E_c−V_d−V_s+1,
A = E_c−V_s,
A+β = 1−χ.
```
The graph is connected, β is its ordinary first Betti number (self loops and multiple edges allowed). Tree gluing connects distinct orientable components without increasing the sum of their genera (for open gluing their boundary counts join; for closed sewing their boundary counts sum). Each remaining non-tree seam increases genus by at most one: an open same-boundary self-sew can instead add a boundary; a closed self-sew adds one genus. Thus g≤β and 0≤A≤g+b−1. The last nonnegativity follows also from the normal incidence count.

The target has four D3 tangent coordinates and six common DD normal coordinates. Only a closed seam carries normal momentum; every sphere imposes its full normal conservation delta, and no disk has a normal delta since both brane types are Dirichlet in these directions. Each connected component of the closed-edge subgraph that contains sphere vertices must attach to a disk, because spheres have no open edges and the complete charged graph is connected with a boundary. The sphere incidence rows of that connected edge graph are therefore independent (only the all-row relation if every row is imposed); loops have zero incidence but do not spoil the rank. Thus the normal continuum dimension is **exactly 6A**, after assigning the ordinary external normal momenta as fixed affine shifts. Count a special empty one-hole disk once with its actual MSV projected functional, and an unmarked two-puncture pairing/strip as an edge, not a new unknown interaction.

For tangent momentum, only ordinary NN (33) open and closed seams propagate continuous tangent components. DD and mixed open seams carry no continuous momentum. A pure D3 disk or a sphere has a tangent conservation delta. A disk with a Dinst boundary arc has no tangent delta at the fixed collective Dinst center. Contract the subgraph of DD and mixed open edges; its cycle rank is β_0 (sum over components). Each contracted component with Dinst has no tangent delta and is either mixed-bearing or pure DD-only; pure D3 vertices and spheres remain singletons. Denote the numbers of the latter V_3 and V_s, of the former C=C_m+C_d. The quotient graph is connected with NN/closed edges only, first Betti number β'=β−β_0. Therefore
```
E_N+E_c = C+V_3+V_s−1+β',
dim_tangent /4 = E_N+E_c−(V_3+V_s)= C−1+β'.
```
The rank uses incidence rows of the conserving vertices, independent because at least one Dinst-bearing row is omitted. The ordinary whole charge-connected tangent delta belongs to the eventual collective translation integral, not a delta from each Dinst-bearing component. In the wholly neutral D3-only graph the one all-row dependence must instead be kept and there is an overall external tangent delta; that graph by itself is not a charge-connected factor. Closed and NN edge assignments may be affine in the external tangent momenta. Normal and tangent incidence constraints decouple, so both free dimensions can be counted separately.

## 2. Bound on C by original mixed boundary changes

As in D460, at a lower mixed disk the number m_v of BCC ends (external plus sewn) is even and at least two. Look at the subgraph formed by M open edges on mixed vertices. For a connected M cluster with v vertices and e_M edges, its exact number of external BCC flags is
```
e_ext = Σ m_v−2e_M ≥2(1−β_M), β_M=e_M−v+1.
```
This inequality includes an M self-loop, which uses two mixed ends, and is harmless when the cluster has two or more cycles and the RHS is nonpositive. Every Dinst-bearing contracted component that contains mixed vertices contains at least one such M cluster. Since there are in total 2P external BCC flags, summing yields
```
C_m ≤ (#M clusters) ≤ P+Σβ_M ≤ P+β_0.
```
No pure DD vertex can belong to an M edge (its puncture changes the boundary label). Ordinary DD edges may connect different M clusters but cannot increase C_m.

A pure DD-only contracted component has no NN incidence. In the quotient graph take the subgraph of closed edges, including singleton vertices with no closed edge. Every closed cluster has B_a≥1 nonsphere boundary components (a pure sphere cluster could not attach to anything through NN edges). With S_a sphere nodes, E_a edges and cycle rank β_a the identity E_a−S_a=B_a−1+β_a holds. Summing gives A. If such a cluster contains pure DD-only components and every nonsphere vertex is pure DD-only, the cluster cannot have NN edges to the rest of the quotient (neither spheres nor pure DD-only vertices carry NN). By connectedness it is the entire quotient. Otherwise the cluster includes at least one non-DD-only anchor (pure D3 or mixed-bearing), and its pure DD-only component count is ≤B_a−1. Consequently
```
C_d ≤ A+1 always,
C_d ≤ A if P≥1 (at least one mixed-bearing component exists).
```
The first inequality includes the single all-DD contracted component with no closed edge. For P=0 with any D3 or mixed-bearing contracted vertex the improved C_d≤A also holds, but we do not require it.

Combining:
```
free tangent /4 = C−1+β−β_0
   ≤ P+1−χ, P=0 (equivalently 1−χ)
   ≤ P−χ,   P≥1.
free normal /6 = A ≤ g+b−1.
```
For χ=1 the latter gives P−1, reproducing the sharper disk theorem D460; P=0 pure Dinst disk has both ranks zero. For χ=0 it gives P for P≥1 and one for P=0. For source-free χ=−1 with P=0 it gives at most two tangent four-vectors and at most two normal six-vectors. These are upper bounds on the rank over all allowed labelled graphs, not claims that all topologies have a nonzero amplitude or attain the bound.

## 3. Relation to compact higher-genus cores

A chosen regular compact core can be topologically refined into disks/spheres while preserving already exposed seams (the refinement need not actually be used as an amplitude coordinate system). Existing affine momentum assignments extend to the refined internal edges: each connected wholly Neumann or wholly closed subproblem imposes its total external conservation delta, exactly the delta of that compact component; all other rows of a connected incidence matrix are independent when one nonconserving target boundary source row is omitted. Normal directions use the disk boundary rows omitted, or total conservation of a closed component. Tangent directions contract DD/M open seams as above; each connected charged subproblem has at least one Dinst-bearing omitted row. Thus refinement cannot impose an extra conservation law on an exposed assignment that was allowed on its core. It may introduce additional momentum variables; the fully refined dimension is a safe upper bound on existing exposed continuum dimension. A compact unmarked annulus vacuum and empty one-hole disk need their prescribed special normalization, not a fictitious stable punctured interaction vertex. Physical existence of jointly regular compact PCO cells on genus-one/genus-two doubles is not derived by this topological refinement.

All these arguments are exact for ordinary momentum variables in a fixed canonical coloured graph. They do not identify a gauge-fixed BV source, infer canonical source/contour equivalence, or turn an off-shell boundary changing mark into an on-shell state. Their use with the compact real matter covariance of D458 and the deep sewn-state norms is conditional on the geometric hard construction and the source envelope.

## 4. Actual saturating routing fixtures in the residual ledger

Under D447's c_min=2 n_o+4 n_c+2P−4χ≤4 (and the exclusion of negative extra source-free terms), the possible annulus χ=0 cases are P0 up to two opens or sole bulk, P1 up to one open/no bulk, P2 source-free ordinary marks. With pure labels:
* Two pure Dinst annulus boundaries: a single closed tube joins two projected empty holes. V_d=2,V_s=0,E_c=1,E_o=0; A=1,β=0,C_d=2. Exact 4+6=10 continuous momenta. Its pure DD open channel trace has no tangent integration. A P0 mixed separated boundary annulus Dinst/D3 instead has one conserving D3 tangent row fixing the closed tangent channel; exact six normals.
* One-pair annulus P1: tangent rank ≤1 and normal ≤1; D458's simultaneous NN bridge to a P0 mixed core with a pure Dinst closed companion gives actual 4+6=10. A single closed tube between a mixed disk and pure Dinst disk similarly has 10 independent components.
* Source-free P2 annulus: take two mixed disks each with external W,Wbar and a 33 seam. Attach both NN seams to a pure D3 disk with two NN and one closed puncture, then sew its closed puncture to a pure Dinst empty boundary. V_d=4,E_o=2,E_c=1,V_s=0, χ=0,A=1,β=0,C=3,V_3=1. Orient tangent momenta q1,q2 into the D3 disk and closed q_c outward; its delta gives q_c=q1+q2. The two independent four-vectors q1,q2 and one normal six-vector give the actual 14-dimensional continuum, not just 6 or 10. It is a stable topology with four external BCC and two boundaries, not a computed nonzero source-free annulus contribution. The low-level mixed ends use actual D458 one-NN factors; the central D3 disk multi-momentum covariance can be controlled directly by the general real-circle lemma.

For χ≤−1 the budget permits exactly χ=−1,P=0,n_o=n_c=0 (positive nonchiral retained scalings excluded at minimum cost; finite extracted chiral θ marks allowed). Orientable (g,b)=(0,3) or (1,1). Planar three-boundary all-Dinst example uses three empty disks and a central trivalent sphere; V_d=3,V_s=1,E_c=3,β=0,A=2,C=3, exact 8+12=20 independent dimensions, with one closed momentum determined by the sum of the other two in both tangent and normal. The one-handle single-boundary P0 charged case has one all-Dinst physical boundary; boundary labels are preserved by open plumbing along ordinary intervals, and there are no external BCC, so no internal D3 boundary arc can persist into that final boundary. All lower open edges are DD. Tangent and normal incidence then both have only sphere conservation rows, giving 10A≤10 since A≤g+b−1=1. For example a lower Dinst disk with two closed punctures self-sewn has χ=−1,A=1,β=1. This label refinement is a sharper bound than the all-colour maximum20 (if a nonstandard boundary-changing background modified the external label premise it would not apply).

The full finite retained product containing the P2 annulus has explicit r≥14 and E≤−10 as r_component=8 before mixed scaling, unique bulk pure-disk discount at most −4 from the ordinary total external10, and no other negative source-free weight. The χ=−1 source-free P0 components have r_component=4, full r≥10,E≤−6. Radial/derivative estimates therefore have considerable margin in a tame chart (D447/D460); none declares the source-free spin sum to vanish. The genuine outstanding conditions are the matched physical external and retained source/measure and canonical compact ghost/PCO sewing in the higher-topology genus-two double, not an unbounded number of independent momentum variables.
