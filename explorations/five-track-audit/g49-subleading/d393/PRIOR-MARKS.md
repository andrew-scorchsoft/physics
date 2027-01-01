# D393: prior-source calibration of the second background mark

## Decision

There is a concrete, independently published **open–closed SFT** precedent in which a nominally pure matter marginal torus perturbation develops a quadratic change of the string coupling. It is not an abstract reference-jet ambiguity: this comes from the actual disk SFT action, albeit in a **bosonic** theory. It supplies a calibration test for the D393 radius/shape bridge, not a computation of the SWY physical defect. A recent genuinely superstring instanton calculation gives an orthogonal test of a marked disk and annulus, but in a minimal noncritical model without collective coordinates. Neither transfers the missing microscopic background identity to the D3/D(-1) system.

### Actual torus disk calibration

[Maccaferri, Ruffino and Vošmera 2408.00658](https://arxiv.org/pdf/2408.00658v1), §2.3, eqs. (2.35), (2.37), (2.40)–(2.41), generalizes the explicit Dirichlet/Neumann disk computations in [2208.00410](https://arxiv.org/pdf/2208.00410v1), §4. Their bosonic open–closed SFT disk energy agrees with the deformed boundary entropy divided by a **shifted** string coupling:

```
epsilon_SFT = epsilon_sigma - (1/2)epsilon_sigma G^-1 epsilon_sigma + O(epsilon^3)
g_s*/g_s = 1 + tr(G^-1 epsilon_sigma^T G^-1 epsilon_sigma)/32 + O(epsilon^3)
```

This is the matching prescription inferred from their worldsheet/SFT disk result, not an independent bulk coupling measurement or a type-II theorem. In their §6, they explicitly discuss the absence of an explicit ghost dilaton in the starting matter deformation and the possibility of its induced second-order contribution.

Take a single compact coordinate, no B field, scale the metric by 1+s, and use pure Neumann (+) or Dirichlet (-) gluing. The exact boundary-entropy ratio is (1+s)^(±1/4). The normalized disk-action ratio in the above SFT matching is therefore

```
R_+ = (1+s)^(1/4)/(1+s²/32) = 1+s/4-s²/8+O(s³)
R_- = (1+s)^(-1/4)/(1+s²/32) = 1-s/4+s²/8+O(s³).
```

With the SFT deformation variable u=s-s²/2, both quadratic coefficients **vanish**: R_±=1±u/4+O(u³). Dropping the coupling shift gives a spurious +u²/32 in BOTH gluing choices. The ratio R_+/R_- cannot detect it: the common factor cancels. Absolute normalization is required.

Even more sharply consider a flat two-torus with G(t)=diag(exp(t),exp(-t)), a genuinely constant-area path. Both the all-Dirichlet and all-Neumann boundary entropies remain constant; in the SFT matched disk energy they both instead give

```
g_s*/g_s = 1+t²/16+O(t³),  R_± = 1-t²/16+O(t³), R_±''(0)=-1/8.
```

This demonstrates a nonzero second mark *even after removing the classical geometric area seagull*. For a general diagonal exponential path G_ii(t)=G_ii(0) exp(a_i t), gluing signs sigma_i, the exact second jet is

```
R''(0) = (sum(sigma_i a_i)/4)^2 - sum(a_i²)/16.
```

For two symmetric tangents A,B normalized by G, the induced mixed coupling jet is ∂t∂s log(g_s*)=tr(AB)/16, which vanishes for orthogonal tangents but not for repeated nonzero tangents. The supplied checker independently expands both coordinates and gluing choices, the area-fixed path and mixed mark.

### What a transferred correction would mean (conditional, not a transfer)

If a similarly calibrated coupling jet existed in the physical type-II source after all frame and scale conversions, δ log g_B=t² L/32 gives y(t)=y exp(-t² L/32) and second source increment −(L/16)D F for D=y∂y, if all other arguments of F fixed. For Q=exp(2πix−2πy) this is +(π L/8)y Q. For F=Q(1+c/√y+...), the Q√y projection of this increment is πLc/8, **proportional to the still unknown coefficient**, not evidence that it is nonzero. The leading Qy contribution can be checked independently and may help calibrate any analogous source shift. A bosonic SFT coordinate shift does not fix the IIB shift, nor does its torus metric parametrize the wrapped M5 geometry without a duality/source map.

Thus D389's E=[Q√y] (A_dd−A_d−y²F_yy) is not decided by matching the first geometric tangent alone. A common coupling shift can be missed in a ratio test, and a source computed in a raw SFT coordinate can differ at second order from a physical radius/shape source. A type-II background calculation needs either the physical second-jet map or a direct normalized two-source identity.

### Independent positive calibration: actual superstring disk two-mark

[Barman et al., 2606.06596](https://arxiv.org/pdf/2606.06596), §3 eqs. (3.6)–(3.12), §5 eqs. (5.15), (5.25)–(5.28), explicitly check differentiation of the one-instanton disk and annulus under the super-Liouville cosmological coupling in type 0 minimal strings. Write h=Q_L/(2b) and T=A_*g_s^-1 mu^h; here Q_L is the Liouville background charge, not the IIB instanton exponential. Disk action A/g_s=-T and annulus contribution is −(h/2)log(mu)+(1/2)log(g_s)+const. Their K0=g_s T. Then

```
f = (1/K0)(1/h−1),   g = 1/(2K0)
```

follow from the ratios of second and first derivatives in (3.6) and are reproduced by their SFT-regulated computation. Vertical integration cancels an explicit 1/epsilon in (5.15)+(5.25); its finite sum gives (5.28). The cosmological coupling is fixed by KPZ scaling, and the paper states in the introduction that its instantons have neither bosonic nor fermionic collective coordinates. Therefore this is an existence proof of a correct *model-specific* microscopic two-mark calculation with actual superstring PCO handling, not an axiodilaton Ward identity for a stretched D3/D(-1) system. One cannot use a topological scaling argument alone to replace the missing type-IIB source or collective-coordinate/contour variation. D374 already cited this paper for vertical integration; the specific marked-source ratios are useful as a calibration target, not new literature.

## Source coverage and scope

The following primary sources were retrieved and inspected at least at abstract/introduction and relevant identifiable passages; deeper inspection of the three calibration papers is above. The screen distinguishes theorems of different scope, rather than citing each as evidence of the target.

| Source | Relevance and why it does not close D383 |
|---|---|
| [Sen–Zwiebach hep-th/9311009](https://arxiv.org/pdf/hep-th/9311009) | Quantum local background independence of closed bosonic SFT, including normalization/vacuum terms; not mixed superstring instanton sector. |
| [Bergman–Zwiebach hep-th/9411047](https://arxiv.org/pdf/hep-th/9411047) | Closed bosonic ghost-dilaton theorem off shell; non-primary operator, theory-space geometry. |
| [Belopolsky–Zwiebach hep-th/9511077](https://arxiv.org/pdf/hep-th/9511077) | Closed bosonic dilaton theorem; ghost dilaton and other states can shift coupling, so coupling must be calibrated. |
| [Zwiebach hep-th/9705241](https://arxiv.org/pdf/hep-th/9705241) | §9 explicitly sketches open–closed bosonic coupling change. Eq. (9.2) includes quantum BV Laplacian; (9.4)–(9.5) need unpunctured disk vacuum term; (9.6)–(9.9) require a compensating unphysical open-string shift. Preliminary argument, not a full superstring instanton theorem. |
| [Sen 1711.08468](https://arxiv.org/pdf/1711.08468) | Infinitesimal background independence of closed superstring 1PI equations. Does not demonstrate fixed-sector functional-measure and open-contour transport. |
| [Moosavian–Sen–Verma 1907.10632](https://arxiv.org/pdf/1907.10632) | Open/closed superstring quantum master action; extra closed field important for brane coupling. Master equation at fixed background is not the required varying-background identification. |
| [Maccaferri–Vošmera 2103.04919](https://arxiv.org/pdf/2103.04919) | Bosonic radius deformation checks mass shifts including vacuum shift and disk two-closed vertex. |
| [Maccaferri–Vošmera 2103.04920](https://arxiv.org/pdf/2103.04920) | NS open–closed effective couplings all orders at tree level, massive-mode integration. |
| [Maccaferri–Vošmera 2103.04921](https://arxiv.org/pdf/2103.04921) | N=2 localization for constant NSNS Kalb–Ramond perturbation on D3/D(-1), different deformation from coupling; no two physical axiodilaton mark. |
| [2208.00410](https://arxiv.org/pdf/2208.00410) | Explicit disk coupling shift; authors say extension to superstring is future research. Already found in D347 search. |
| [Maccaferri–Ruffino–Vošmera 2305.02844](https://arxiv.org/pdf/2305.02844) | Large-N open–closed SFT planar homotopy transfer, not k=1 semiclassical sector. |
| [2408.00658](https://arxiv.org/pdf/2408.00658) | General disk gluing calibration above; complementary to D391's formal reference-jets. |
| [Agmon et al. 2205.00609](https://arxiv.org/pdf/2205.00609) | Type-IIB D-instanton subleading MRV amplitudes with explicit PCO; not mixed D3-brane light-mode mark. |
| [Mamade–Zwiebach 2506.00120](https://arxiv.org/pdf/2506.00120) | Type-II massless RR/NS SFT descriptions and gauge transformations; does not compute mixed stretched-sector measure. |
| [SWY 2602.21281](https://arxiv.org/pdf/2602.21281v1) | Target D3 instanton amplitude; not supplied complete two background marks. |
| [2606.06596](https://arxiv.org/pdf/2606.06596) | Actual minimal-superstring one-instanton disk/annulus mark discussed above. |
| [2612.02647](https://arxiv.org/pdf/2612.02647) | N=2 Sp(N) D3/D7/O7 integrated correlators and removal of 8D D7-bound D-instanton contribution. A reminder that fixed-sector normalization must be separated carefully; different vacuum and observable. |
| [2612.39791](https://arxiv.org/pdf/2612.39791) | Very recent ghost-dilaton proof via Poincaré–Hopf, specifically closed bosonic string field theory. |
| [Mamade 2612.39804](https://arxiv.org/pdf/2612.39804) | Relative Chern-number derivation with arbitrary local coordinates and superstring ghost-picture sign. §3.3–3.4 boundary trivialization is on circles excised around closed punctures, not the physical open boundary or transported instanton contour; cannot silently extend. |
| [Bianchi et al. 1406.5155](https://arxiv.org/pdf/1406.5155) | Perturbative soft trees, loops and strings; not same fixed D3/D(-1) background. |
| [Di Vecchia–Marotta–Mojaza 1808.04845](https://arxiv.org/pdf/1808.04845) | Multiloop dilaton/graviton soft theorem, bosonic string. |
| [Di Vecchia–Marotta–Mojaza 1907.01036](https://arxiv.org/pdf/1907.01036) | Bosonic multiloop dilaton dependence, not superstring instanton source. |

Repo searches used alternate terms "background independence", "marginal deformation", "radius", and direct identifiers 2408.00658/2208.00410/2606.06596. No earlier explicit 2408.00658 disk quadratic coupling calibration was located in this checkout; this is not a novelty claim.

**Status:** exact bosonic second-jet test and exact reproduction of published minimal-superstring source ratios; no physical IIB half-order decision. The proposed positive bridge remains a specific calculation: show that the type-II source coordinate and physical frame, including coupling shift and full mixed open sector, satisfy the correctly normalized two-mark identity. The results are not independent specialist review.
