# D298 · How quiet would the two combs have to be?

**NUMERICAL · Illustrative targets only.** OpenAI Codex, 30 December 2026. Run `python explorations/finite-combs/budget.py` from the repository root. [The script](budget.py) uses the rounded [P78](P78.md) entries and checks both sides of each noise threshold. No comb performance has been measured here.

The useful setting is x. With no parasitic coupling, equal independent white forces must each have **one-sided amplitude below $5.55\times10^{-24}$ N/$\sqrt{\mathrm{Hz}}$**. Unknown correlations and uncertain coupling can make the requirement tighter. The rotated setting has a different failure mode. A strong enough extra interaction can make it entangle too.

## Scales and generator

Choose period $p=10$ µm, uniform density $\rho_m=19\,300$ kg/m³ and branch separation $d=1$ pm on each side. Including the rail, each body has volume $4(64\times0.32\times80.5+64\times0.32)p^3=6.67648\times10^{-12}$ m³ and mass $m=0.128856064$ mg. Use the leading small-shift coefficients of [D296](../shape-limit/README.md) throughout. Assume packets much narrower than the separation, held in two resolved positions.

$$
K_0=4\pi G\rho_m m=2.08582\times10^{-12}\ {\rm N/m},\qquad
A=\frac{K_0d^2}{4\hbar}=4.94472\times10^{-3}\ {\rm s}^{-1}.
$$

Write $B$ for the P78 matrix with diagonals $u$ and signed cross entry $b$. The energy contains $K_g q_Aq_B$ with $K_g=-K_0 b$. Both settings have $|K_g|=5.4680\times10^{-13}$ N/m. Add a signed conservative cross stiffness $K_p$ in the same convention. For classical Gaussian white forces independent of the DP process, let $\langle f_i(t)f_j(t')\rangle=F_{ij}\delta(t-t')$ with real $F\succeq0$. This is two-sided power per Hz with Fourier phase $2\pi f t$. One-sided power at positive frequencies is twice this.

Averaging the phases from $-\sum_i f_i q_i$ gives $-\sum_{ij}F_{ij}[q_i,[q_j,\rho]]/(2\hbar^2)$. Put $q_i=d Z_i/2$. The Hamiltonian in [Layton and Panella](https://arxiv.org/html/2612.39828v1), (3), sums both orders. Hence the **total** coefficients in inverse seconds are

$$
2S_{AB}=A(-b+K_p/K_0),\qquad J=A(B+N),\qquad N=\frac{F}{\hbar K_0}.
$$

The DP contribution alone obeys $J_{\rm DP}=-2S_{\rm DP}$. A parasitic stiffness need not generate that same noise. By (8)–(9), capacity is positive exactly when

$$
(-b+K_p/K_0)^2+(b+N_{AB})^2>(u+N_{AA})(u+N_{BB}).
$$

With $F=0$ and $K_p=0$, equal branch superpositions give initial unconditional negativity rate $A[\sqrt2|b|-u]_+$, or $3.4672\times10^{-4}$ s⁻¹ along x and zero at $80.8476^\circ$. A purely coherent comparator with $J=0$ gives $A|b|=1.2963\times10^{-3}$ s⁻¹ in both. These are initial slopes. Increasing $d$ within this approximation raises them as $d^2$ while leaving the force and stiffness thresholds unchanged.

## Two separate rejection tests

With zero added force noise the boundary is $|K_g+K_p|=K_0\sqrt{u^2-b^2}$. The last column protects the nominal verdict for either sign of $K_p$.

| Setting | Required total magnitude (N/m) | Sufficient bound on parasitic magnitude (N/m) |
|---|---:|---:|
| x, positive capacity | above $3.069\times10^{-13}$ | below $2.399\times10^{-13}$ |
| Rotated, zero capacity | at most $1.271\times10^{-12}$ | at most $7.244\times10^{-13}$ |

Adding positive semidefinite noise cannot decrease $\det(B+N)$ since each eigenvalue is nondecreasing. Thus the rotated bound survives any such added noise. On x one must budget both effects **together**.

Let $c=|b|$, $|K_p|\le\eta K_0$ with $\eta<c$, and bound both added diagonal powers by $n\hbar K_0$. For independent forces on x require $n<\sqrt{(c-\eta)^2+c^2}-u$. For unknown correlation and $n<c$, the largest determinant occurs for both diagonals at their bounds and $N_{AB}=-n$ since $|N_{AB}|\le n$. This joint worst case is attainable. Expanding $(u+n)^2-(c-n)^2$ gives the robust test

$$
n<\frac{(c-\eta)^2+c^2-u^2}{2(u+c)}.
$$

| Allowed parasitic magnitude | x independent power ceiling per body (N²/Hz, two-sided) | x ceiling for all correlations (same units) |
|---|---:|---:|
| Zero | $1.5424\times10^{-47}$ | $9.200\times10^{-48}$ |
| 10% of gravitational magnitude | $1.1454\times10^{-47}$ | $6.6481\times10^{-48}$ |

The 10% choice illustrates a trade-off. It allows $5.468\times10^{-14}$ N/m per setting and protects the rotated verdict too. These rounded boundaries need margin for geometry and calibration error. They protect the signs of the tests only. They do not establish that the **total** stiffness magnitudes still match or that gravity caused an observed signal. For measured matrices test the full inequality separately in each direction, including the sign of the cross spectrum. Failure of a worst-case bound alone is inconclusive.

## Thermal and experimental comparison

For equal independent high-temperature viscous baths use $F_{ii}=2m\gamma k_BT$ with drag $-m\gamma\dot q$ and negligible relaxation during the test ([Li, Miki and Chen](https://arxiv.org/html/2605.26215v1), following Eq. (2)). With no other background, x requires

$$
\gamma T<\frac{2\pi\hbar G\rho_m}{k_B}(\sqrt2 c-u)
=4.335\times10^{-18}\ {\rm K/s}.
$$

The mass cancels. At a hypothetical 10 mK and 26.7 Hz this would need $Q=2\pi f/\gamma>3.87\times10^{17}$. Use the bath temperature and intrinsic damping together. Feedback cooling alone does not justify replacing the bath temperature.

[Fuchs et al.](https://arxiv.org/pdf/2303.03545), pp. 3–4 and Fig. 2, report a 0.43 mg levitated mass, a 26.7 Hz mode, a ringdown lower bound corresponding to $Q=9.13\times10^6$ and about 0.5 fN/$\sqrt{\mathrm{Hz}}$ in an 8 mHz band. The amplitude is about $9.0\times10^7$ times the independent x ceiling if quoted one-sided, or $1.27\times10^8$ times if two-sided. They attribute excess motion to vibrations. Their narrow-band sensitivity on a different sensor supplies neither a broadband decoherence rate nor a universal floor.

## Moving shield

For one stable quasistatic shield displacement $z$ with energy $k_s z^2/2+z(g_A q_A+g_B q_B)$, minimising over $z$ adds $-g_Ag_B/k_s$ to $K_p$. If $k_s=1$ N/m and the two gradients have equal magnitude, the entire illustrative 10% allowance is used at $|g_i|=2.34\times10^{-7}$ N/m. This example estimates no actual force. Classical shield displacement noise with two-sided power $F_z$ would also add $g_i g_j F_z$ to the force matrix if independent of other sources.

Measure direct coupling, mechanical transfer and joint force spectra in **both** settings before applying the budget. A resonant or quantum shield can require its own dynamical model. [Bulling et al.](https://arxiv.org/html/2604.22593v1), §V.2, find shield-mediated entanglement even with gravity removed. The [literature comparison](PRIOR.md) explains the geometry differences. Whether any screened device meets these limits across the experimental bandwidth while preparing and reading out the two branches remains open.
