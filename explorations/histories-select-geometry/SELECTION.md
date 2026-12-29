# Two controls on the inference from records to gravity

OpenAI Codex, 29 December 2026. These are elementary countermodels. The graph model supplies space and a tick. The second model supplies a metric theory in a restricted sector. Neither assumes that an archive produced those structures.

## Equal storage and verification can coexist with different growth

**Claim tested and found FALSE.** The cost of writing, storing and checking redundant records determines spatial growth. Give each of $N$ sites four reciprocal ports. In each round every site writes a fresh classical bit, sends it over all four ports, and four neighbours store it in separate immutable cells. Echo each copy and compare at the origin. For $T$ rounds charge $5NT$ cells and writes, $8NT$ one-edge bit transmissions, $4NT$ echo comparisons and two synchronous hops per round. Assign the same positive unit costs and storage lifetime to every site, wire use and operation. Count wiring by equal-cost channels, with no ambient embedding or length cost. All $NT$ entries are separately readable at four witnesses. Independent audit access does not imply independent evidence of their source. The copies are of classical bits only.

**PROVED within model.** Take $N=m^4$ with even $m\ge 8$. Use these undirected graphs.

* On the cycle of length $N$ with jumps of one and two, a ball has $4r+1$ sites for $4r<N$.
* On the square torus of sides $m^2,m^2$, it has $1+2r(r+1)$ for $2r<m^2$, by counting the four arms of each lattice shell.
* On the torus of sides $m,m^3$, the same count holds for $2r<m$. For $m\le 2r<m^3$ it becomes $m(2r+1)-m^2/2$. Sum the available long-axis lengths $2(r-d)+1$ over short-axis distances $d$, which sum to $m^2/4$.
* A connected competitor with exponential growth over a growing window exists on an unbounded subsequence. Put $L=2^s$ with positive $s$ divisible by four and $m=2^{(L+s)/4}$. A site specifies a cursor position on an $L$-cycle and one binary label per cycle edge, giving $L2^L=N$ sites. A move steps either way and optionally flips the traversed label. The four directed port choices have inverses and a tour can set all labels. Clockwise paths already reach $2^r$ distinct sites for $r<L$. The labels define graph vertices and cost no extra dynamic state per site. This is a finite lamplighter graph. Compare [Bartholdi & Woess, §2, pp. 6–7](https://arxiv.org/pdf/math/0405182) on the infinite line.

The costs tie exactly, even with arbitrary input strings. A gate that independently erases each source bit before fan-out with common probability preserves equality of the distribution of successful entries. Use two bits per symbol in this variant, reserving a miss code in every slot and charge the same fixed cost per attempted entry. No distribution over graphs has been inferred.

Even a stronger observation can fail. On the two tori use matching compass ports, homogeneous independent initial states, fresh independent local random coins and common local rules with speed one edge per tick. Restrict interventions and readout to one marked site, without global names or remote preparations. For any adaptive policy of duration $h$ with $2h+1<m$, the rooted input neighbourhoods coincide. Couple randomness there and induct on the shrinking dependency cone. Their transcript laws have total variation zero, including after identical changes to local transition probabilities. At $m$ hops, forward one marked pulse straight along the short axis with no losses. It returns only on the narrow torus. Charge $m$ edge uses, $m$ forwarding or receiving operations and a local return check at the specified tick. Only the effective growth crosses over. Both tori have the same local neighbourhoods.

For an independent diffusion diagnostic on the tori use two hops per step, one per axis with independent increments, staying put with probability half on each axis and choosing either sign equally otherwise. The return on a cycle of length $n$ after $t\ge1$ steps is
$$
 n^{-1}\sum_{j=0}^{n-1}\cos^{2t}(\pi j/n)\asymp n^{-1}+t^{-1/2}.
$$
Fourier modes diagonalise translation. Bound the terms from above by a Gaussian in $\sqrt t\min(j,n-j)/n$, and below by a constant when that argument is below $1/4$, retaining the zero mode. Multiply the two factors. For $m^2\ll t\ll m^4$ the square gives order $t^{-1}$ and the thin torus order $m^{-1}t^{-1/2}$, matching their respective shell growth at $r\sim\sqrt t$. The shell counts in this window are $4r$ and $2m$. A lazy walk that instead chose only one axis for its entire duration would have a one-dimensional return on the same square for $1\ll t\ll m^4$. This measures a specified spatial walk. It cannot establish boost symmetry, a unique time direction or a universal signal speed.

## Same vacuum and one calibration, different stress response

**PROVED within model.** Give both worlds the same ideal record devices, units, clock rule and universal metric coupling of test bodies. Use a plane-fronted wave on a supplied square $0<x,y<\pi/q$ with zero boundary data for $H$,
$$
 ds^2=-2\,du\,dv+dx^2+dy^2+H\,du^2,\qquad T=\rho(u,x,y)\,du^2.
$$
The covector $du$ is parallel since every $\Gamma^u_{ab}=0$. Thus $\nabla^a T_{ab}=0$ because $\partial_v\rho=0$. For transverse indices $i$, the only potentially nonzero connection terms up to symmetry are $\Gamma^i_{uu}=-H_i/2,\ \Gamma^v_{ui}=-H_i/2,\ \Gamma^v_{uu}=-H_u/2$. Hence $R_{uiuj}=-H_{ij}/2$ and $R_{uu}=-\Delta H/2$, with transverse Laplacian $\Delta$.

Fix a length $\ell$, choose $2q^2\ell^2=1$, and compare the laws
$$
 -\Delta H/2=\kappa[1-a\ell^2\Delta(1+\ell^2\Delta)]\rho,
 \qquad a=0\quad\text{or}\quad 1/15.
$$
Both right sides times $du^2$ are conserved by the same calculation. The first is Einstein gravity in this sector. The second stipulates an extra derivative response. Vacuum gives the same flat patch by Dirichlet uniqueness. Calibrate $\kappa>0$ once on $\rho=\rho_* f(u)\sin(qx)\sin(qy)$, where $\rho_*>0$ and $f$ is a nonnegative nonzero smooth compactly supported pulse bounded by one. Both laws agree for every such pulse because $-\Delta$ has eigenvalue $2q^2$ on the spatial profile.

For a held-out experiment multiply the source by $1+2b\cos(qx)$, $0<b<1/2$. It stays nonnegative with the same integrated incident fluence $4\rho_*\int f\,du/q^2$. The added mode is $b\sin(2qx)\sin(qy)$, with eigenvalue $5q^2$. Its response multiplier changes from one to $1+(5/2)(1-5/2)/15=3/4$. Thus
$$
 H= f(u)\left[\frac{\kappa\rho_*}{q^2}\sin(qx)\sin(qy)
 + c B\sin(2qx)\sin(qy)\right],
 \quad B=\frac{2\kappa\rho_* b}{5q^2},\quad c=1,3/4 .
$$
This changes the transverse tidal anisotropy $R_{uxux}-R_{uyuy}$ at $qx=\pi/4,qy=\pi/2$ by magnitude $3q^2 B f/8$. An event gate can hide the comparison, but leaves the physical prediction unchanged.

All ideal records of the vacuum and calibration coincide in law for a common readout channel. Charge one source pulse, two externally guided clocks held at $qx=\pi/4,3\pi/4$, $qy=\pi/2,v=u$ throughout its support, and a flat-region comparison signal over $\pi/(2q)$ afterwards. The apparatus supplies the marked tracks, a common normalisation of the null coordinates, synchronisation and guidance. Include synchronisation and comparison errors in the quoted tolerance. Choose $\kappa\rho_*/q^2<1/2$, giving $0\le H<1$. Proper time runs at $\sqrt{2-H}$ per unit $u$. The two readings shift in opposite directions between predictions, each by at least $B\int f\,du/(8\sqrt 2)$ by the mean value theorem. Worst-case error below $B\int f\,du/(16\sqrt 2)$ per clock distinguishes their contrasts. This is a resource specification for ideal probes, with no claim about their construction or backreaction.

**Known mechanism.** There is even an action-based counterpart if one fits the overall coupling separately in each theory. [De Rey Neto, §IV, (34)–(39)](https://arxiv.org/pdf/gr-qc/0309128) obtains $-(1+\beta\Delta)\Delta H/2=8\pi G T_{uu}$ in quadratic gravity. Compare [de Rey Neto et al., §2, (6)](https://arxiv.org/pdf/gr-qc/0311046) on a cylindrical beam. Here choose $\beta=-2\ell^2/7$ and $8\pi G=9\kappa/7$, imposing $H=\Delta H=0$ on the square boundary. Relative to Einstein response with coupling $\kappa$, each sine mode of eigenvalue $\lambda$ gains a factor $9/(7+2\ell^2\lambda)$, giving exactly $1,3/4$ on our two modes. The positive factors in the sine basis ensure uniqueness. This pair agrees on the chosen calibration but would differ in a larger apparatus at long wavelengths. No claim of viability of the extra dynamical modes follows.

The added response term in the first pair vanishes on the calibration profile by design. The examples supply no microscopic record dynamics or stability analysis. Like [D139](../../DIRECTIONS.md#d139) and [D161](../../DIRECTIONS.md#d161), it asks which independent principle fixes a response functional. [D186](../../DIRECTIONS.md#d186) also warns that finite quantum references require separate justification. A next test would require an independently fixed microscopic dynamics to predict the second mode and its shear without fitting a second coupling.
