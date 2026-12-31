# Absolute D(-1)/D3 zero-mode measure: independent derivation

Sources opened: SWY arXiv:2602.21281v1 (arXiv listing on 2026-12-31 shows only v1), secs 2-4 and app. A, C;
Sen 2104.15110 "Multi-instanton Amplitudes in Type IIB String Theory" (whole paper); Sen 2104.11109
"Normalization of Type IIB D-instanton Amplitudes" (secs 4, 5 and part of 8); 2101.08566, 2002.04043 and
2012.00041 only grepped for the multiplier/contour passages. Nothing in the repo or other agents' folders was read.
Conventions: C = C_{D^2} = pi^3 tau_2, Tr t^a t^b = delta^{ab}, V_k = Vol(SU(k)/Z_k), M_k = SWY's centred matrix integral, their sans-serif Z_k.

Labels: [D] derived here, [N] numerical, [A] assumed, [F] failed / discarded.

## 1. The measure

[D] Uncentred, all fields in orthonormal components, before splitting off the centre of mass:

  dmu_k = i e^{2 pi i k tau} c_k C^{-3k^2/2} d^{4k^2}a d^{8k^2}theta d^{6k^2}chi d^{8k^2}lambda d^{4k}w d^{8k}mu e^{-S},
  c_k = 2^{-3k^2-6k} pi^{-9k^2/2-2k} / Vol U(k),    Vol U(k) = 2 pi sqrt(k) V_k = (2pi)^{k(k+1)/2}/prod_{j<k} j!

Factor by factor (py/t6_constants.py does this exactly):

| step | factor |
|---|---|
| annulus | 2^{-8k^2} C^{-4k^2} (2pi)^{-5k^2} |
| ghosts -> xi^1 and its Gaussian | C^{k^2} (2 sqrt(pi/C))^{k^2} |
| gauge volume, modulus | 1/(4^{k^2} 2 pi sqrt(k) V_k) |
| stretched modes | 2^{-6k} pi^{-2k} |
| Xt=2 sqrt2 chi ; Xt=sqrt(2/C) a ; tht=C^{-1/2} theta ; tht=lambda | 2^{9k^2} ; (2/C)^{2(k^2-1)} ; C^{4(k^2-1)} ; 1 |
| CM position, 4 components, Xt^0 = sqrt(k) xt_CM | k^{+2} * 4/(pi^4 alpha'^2) |
| CM theta, 8 components, tht^0 = sqrt(k) tht_CM (Berezin) | k^{-4} * (2pi)^8 |

Powers of k: +2 (position), -4 (odd partners), -1/2 (U(1) volume). Total **k^{-5/2}**.

**Correction.** SWY's displayed measure has k^{-7/2}. Every power of 2, pi, alpha', tau_2 agrees with mine for
k=1..6; the k-power is wrong by exactly one: derived/SWY = k. The exponent -7/2 is the right one in Sen's
bulk problem, where 10 positions and 16 thetas are split off: k^{5-1/2-8}. With a D3 only 4 and 8 are:
chi^0 and lambda^0 are NOT split off, they stay in M_k with orthonormal normalisation. (How the slip arose is a guess;
the arithmetic is not.)

Gauge range [D, given Sen's vertex computation]: exp(i vartheta_0^0/sqrt k) has period 2 pi sqrt k; quotienting
U(1)xSU(k) by Z_k gives 2 pi sqrt(k) V_k. The spectator string, and equally the (-1)-3 string, is in the fundamental, so
U(k) acts faithfully and there is no further quotient.

Smaller slips [D]: SWY (amp1) prefactor 2^{-6} should be 2^{-2} (2^{-6} is inconsistent with their next displayed 2^{-24}, which is right);
Z_k[J] should be exp(-2kC J^2) for real J (harmless for the four-point moment).

k=1 checks [D]: Z_1 = 2^6 pi^{11/2} C^{3/2} exactly by direct integration; the amplitude 4 pi^4 then follows given SWY's disk
correlators and theta integral, which I did not recompute. C-scaling: M_k ~ C^{3k^2/2}, so the tau_2 power is -2 for all k.

### Amplitude ratio
Four Tr W^c give 2^6 k^2 C^2 (3 delta delta) [A: FI independence; D at k=1; N at k=2 below]. With
B_k = 2^{3k^2+6k-3} pi^{9k^2/2+2k-1} C^{3k^2/2}:

  **A_k/A_1 = k^{-1/2} M_k / (B_k V_k)**     (SWY as printed: k^{-3/2} M_k/(B_k V_k))

Write M_k = B_k V_k sqrt(k) z_k. Then A_k/A_1 = z_k (SWY printed: z_k/k).
* ratio = p(k)/k          <=> M_k = B_k V_k p(k)/sqrt(k)          <=> z_k = p(k)/k
* ratio = sum_{d|k} 1/d   <=> M_k = B_k V_k sqrt(k) sum_{d|k}1/d  <=> z_k = sum 1/d
SWY's own value z_k = p(k) would give ratio p(k), not p(k)/k, once the measure is corrected.

## 2. Phases

Let eta = phase of (int dxi^1)/(int dvartheta) per generator, omega = phase of the a^0 rotation.
Total P_k = eta^{k^2} omega^{k^2-1} x (orientation).
(a,b) SWY: xi^1 Gaussian evaluated as +2 sqrt(pi/C), vartheta range -4i per generator: eta = i. Only the ratio is
meaningful: in Sen's 2104.11109 both xi^1 and the gauge parameter carry an explicit i, so eta is real there and the single i is the S-matrix factor.
(c) a^0 -> -i a^4 for the k^2-1 relative modes, omega = -i; the CM one stays in i(2pi)^4 delta^4. P_k = i (i·(-i))^{k^2-1} = **i for all k**.
   One-loop factorisation needs (eta omega)^{k^2-k} = 1, i.e. eta omega = ±1 already from k=2. The remaining sign gives
   (±1)^{k-1}, absorbable. Counting an extra i for xi^1 without compensating it in vartheta or in the a^0 rotation breaks this and is excluded.
(d) exp(-S) contains exp(+2C Tr D^2): converges on D = iD'. D is only a Hubbard-Stratonovich variable, not an SFT zero mode, so
   its Gaussian must be normalised to +1 *including* i^{3k^2}. Forgetting that gives i^{3k^2} = (i^3)^k (-1)^{k(k-1)/2}: not absorbable, wrong at k=2,3.
   Same remark for the auxiliary H of app. C. Completing the square gives +(1/16C) Tr(W^c + i eta^c[a,a])^2.
(e) Reordering an n x N grid of odd variables costs (-1)^{n(n-1)/2 · N(N-1)/2}: +1 for n = 4, 8, 16, any N. d^{4k}mu d^{4k}mubar -> prod of pairs:
   parity 2k(4k-1), even. Ghosts: k^2(k^2-1)/2, even. Basis changes among generators enter to the 8th/16th power. A wrong k=1 orientation costs s^{k^2}=s^k. No irreducible k-dependent sign.

## 3. Cluster decomposition

[D+N] k=2 -> 1+1, py/t4_cluster.py. Gauge a_n (or chi_n) diagonal: Jacobian 4 pi rho^2 with Weyl factor 1/2, rho = r/sqrt2. The remaining 18 off-diagonal real
bosons are integrated with their exact numerical Hessian and tadpoles; fermions by the signed 64x64 Pfaffian (all lambda, mu, off-diagonal theta; 16 Cartan thetas stripped).
Analytically, per off-diagonal generator without D3, h cancels and
2^{-12}pi^{-9/2}C^{-7/2}(1/4) (2pi/Ch)^{9/2} (8h)^{1/2} 2^8 h^4 C^8 = 1. This holds for every k, and
Vol(U(k)/U(1)^k)/(k! Vol U(k)) = 1/(k!(2pi)^k). Numerically with the D3, R = dmu_2/[(1/2) dmu_1 dmu_1]:

| separation | r=8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|
| along D3 | 0.660 | 0.883 | 0.968 | 0.9917 | 0.99792 |
| along chi, w_2~1/r | 0.895 | 0.972 | 0.9929 | 0.99822 | - |

R = 1 - 34/r^2 and 1 - 7.3/r^2: modulus and sign both right. With x_1,x_2 -> CM this is the k^{-5/2} measure; k^{-7/2} would give R -> 1/2.
Important: the cross terms Tr W_12 W_21/(16C) are not small by themselves; they cancel against the shift of a_12.

What is forced:
* [D] given the local measure and action: the local density factorises with coefficient 1/k!, no k-dependent constant or phase.
* [D, given clustering of the full amplitudes and one constant zeta_k multiplying the real cycle]: consider an 8-point function with two ++-- groups with separately conserved momentum.
  It gets 2·(1/2) zeta_2 A_1A_1 versus zeta_1^2 A_1A_1. So zeta_2=zeta_1^2, and by induction **zeta_k = zeta_1^k**.
  A phase zeta_1 is a shift of tau_1 (it must be made in every D-instanton observable at once); |zeta_1| is not absorbable. Sen argues zeta_1=1 by reality of the open-string solution; that is an argument, not a proof.
* [A] that the integration class has no additional component that never reaches the real separated region. Clustering is blind to it at leading order: it would add n_k x (another period) to the connected k-term.
  Such cycles exist. Multiplying all centred bosons by i leaves S_B invariant (quartic), and rotating the odd variables restores the Yukawas; relative positions are then imaginary. Phase: i^{10k^2+4k-4} · i^{8k^2+4k-4} = (-1)^k.
  This one happens to be absorbable; I have no proof that all are. Thimble intersection numbers are therefore an assumption, not a theorem.

Connectedness: [D] in the four-point function V_- supplies at most theta^4 at this order, and each isolated instanton needs 8 thetas, so both V_- must sit on one instanton and the other has 8 unsaturated zero modes.
No product term exists. In the centred undeformed integral the 8 relative thetas suppress the separated region: [N] integrand ~ r^{-12} against d^4r (at fixed generic other coordinates).
This is **not** true of the m,eps-deformed integral, where the relative thetas are lifted. [D, from SWY's integrand; k=2 residues checked exactly, higher k from the known product]
with a=(e1-m)(e2-m)/(e1 e2):
  sum_k q^k a z_k(a) = prod(1-q^n)^{-a} = exp(a sum_k q^k sum_{d|k}1/d);   z_2(a) = (a+3)/2 = 3/2 + a/2.
The a/2 is precisely (1/2)Z_1^2/a, the disconnected pair. SWY's m->0 at fixed eps is a=1: z_k=p(k), z_2=2. The connected part is a-independent: sum_{d|k}1/d. Order of limits matters, so SWY's limit is not a safe evaluation of the undeformed integral.

[N] Direct test of the undeformed Z_2 on the real cycle (py/ais.py, annealed importance sampling, 44 bosons, signed 72x72 Pfaffian). Controls: k=1 0.983(10) (exact 1); SU(2) IKKT 1.010(18) relative to the known 5/4 value quoted in 2104.15110.
12 runs of 1600 chains: **z_2 = 1.502 ± 0.021**. <(Tr W^c)^2> = 15.9(2) C [Gaussian: 16 C]; <(Tr W^c)^4> = 752(21) C^2 [Gaussian: 768 C^2]; z_2 with the W^4 insertion measured directly: 1.47(5).
This excludes 2 (SWY's M_2) and gives A_2/A_1 = 3/2, not 1.

## 4. Real cycle
[D] a, chi Hermitian, wbar=w^dagger: S_B = 2C sum|[chi,chi]|^2 + sum|[chi,a]|^2 + |chi w|^2 + (1/16C)Tr(W^c+i eta^c[a,a])^2, each a sum of squares since W^c and i[a,a] are Hermitian. So S_B>=0 on a genuine real cycle (checked against the matrix formula to 1e-15).
Not positive definite: commuting flat directions, controlled only by the fermions (r^-12 above). With Lorentzian a^0 the terms -[chi,a^0]^2 change sign and e^{-S} is unbounded; rotation is needed.
No reality condition on fermions is needed for Berezin. [N] The Pfaffian is real for k=2 but not positive (<sign> = 0.93 in the ensemble).

## Side finding: a relative phase in the printed cubic terms
[N, with SWY's explicit Sigma, Sigma-bar and epsilon contractions] fermion masses pair with the bosonic ones, and the Pfaffian is real, only if the mubar mu chi coefficient is ±2 (real) relative to the lambda-lambda-chi and mu w lambda terms, not -2i as printed.
Magnitudes are all right. k=1 and the leading 1+1 limit do not see it. All numerics above use the supersymmetric phase. It may be a convention hidden in their charge conjugation matrix; it changes no modulus in the measure. The numerical z_2 depends on it.
The sign in W^c + i eta^c[a,a] was fixed by requiring the lambda mass matrix to be proportional to 1 on E^c = const.

## Failed / discarded
* First k=2 runs without preconditioning (0.70(25), 3.8(2.5), 1.28(12), 0.84(11), 0.90(12)): heavy-tailed, tiny effective sample. Not used.
* First IKKT control was off by 64: my conversion used 24 instead of 48 odd variables. Fixed before the k=2 production runs.
* First D-term used w†tau w with a lower-index w; wrong transpose, caught by the mass-matrix test.
* A run with the literal -2i phase did not finish and was stopped: no result.

## Weakest step
The global integration class (real cycle, multiplicity one, no extra components) is assumed. Next: the numbers rest on Sen's xi^1/vartheta rule and SWY's couplings (tested here for supersymmetry and clustering, not rederived from disks). For k>=3 the value of z_k and FI independence of the undeformed integral are untested.
Smallest remaining test: the same Monte Carlo at k=3, 4/3 versus p(3)=3.

Monte Carlo caveat: one algorithm only (validated on two exact cases). A short 20 s run (`k2 200 200 0.9 1`) gave 1.29(11), low by 2 sigma; under-annealed runs tend to be low because of the tails.

Scripts (py/): model.py, t1..t9, ais.py. Run from py/ as `python3 t4_cluster.py`, `python3 ais.py k2 200 200 0.9 1` (short); production was `k2 400 600 0.9 seed`, about 2.5 min each. Logs: k2_runs.log, k2b_runs.log.
