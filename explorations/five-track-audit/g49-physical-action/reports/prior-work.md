# Prior-work search: the D(-1)/D3 zero-mode quartic action from string disks

Search date: 31 December 2026 (UTC). Literature agent; no specialist has checked this.
Labels: KNOWN = in a source opened here. "We found no earlier example" = only that, in the searches listed.
Notation: W^c = wbar tau^c w is a k x k matrix. For one D3 (N=1) the D3-side moment map squared, Tr_N(w tau wbar)^2, equals (Tr_k W^c)^2.
Downloaded sources are in `/tmp/claude-0/s/252636413824/scratchpad/agent-prior/dl/<arXiv id>/`; paper sources already held are in the shared `src/`.

## 1. Short answers

| Question | Verdict |
|---|---|
| 1. Quartic w^4 for general k, N; is there a (Tr_k W)^2? | KNOWN. The D(p+4)-side D-term gives it. Polchinski et al. 1996 (abelian, both D-terms); Hashimoto 1996 (both U(Q) D-terms in the action); Maccaferri-Merlano 2018 and 2019 and Vosmera 2019 (superstring field theory, zero momentum, general N and k, both moment maps with equal weight in their normalisation). Amplitude analogues with a volume: Gava-Narain-Sarmadi 1997 (p/p+2, bosonic) and Antoniadis-Benakli-Laugier 2000 (D3/D7, four fermions). |
| 2. Volume dependence, and dropping out at infinite volume | KNOWN. Stated outright in Polchinski's TASI lectures (hep-th/9611050, D0-D4) and Johnson's primer (hep-th/0007170). Explicit V4 couplings for D1/D5 on T^4 in Hassan-Wadia and David-Mandal-Wadia. We found no amplitude calculation that gives the D(-1)/D3 bosonic zero-mode coefficient as an explicit function of V. |
| 3. Relative phases of all fermionic couplings, k>1, by amplitudes | We found no earlier example of a complete check. Partial: Billo et al. 2002 (cubic disks), Billo et al. 2021 (cubics only for D(-1)/D7, says direct quartics diverge). |
| 4. SWY's Appendix B contact term and k>1 | We found no earlier example of anyone raising it. v1 only; 4 citing papers, none on this point. |
| 5. Contact integrand as a total derivative | We found no published statement. It is a one-line consequence of the textbook dK/dm formula, so not worth claiming. |

## 2. Closest papers: exactly what they have

### SWY, arXiv:2602.21281v1 (Scheinpflug, Wang, Yin)
- App. B (label `w4`): w^4 computed for **k=1, N=1 only**. "The $w^4$ interaction can only be computed directly". Plumbing is on the D(-1) side only: "Since we can only plumb together punctures on the D(-1) boundary".
- Contact integrand: proportional to eps_{alpha gamma} eps^{betadot deltadot} (1/x)(pi/2K(x))^2 [1 - E(x)/((1-x)K(x))], with the second ordering added as (beta <-> delta). Then: "Upon summing over the 2 cyclic orders, the 4-point vertex contribution vanishes". Result: (1/16C)(wbar w)^2.
- k>1 action (label `kaction`) is **not** computed by disks: "The form of the interaction terms involving stretched strings can be obtained by dimensional reduction of the D5/D9 system, as in [Dorey et al.]. The coefficient for each term can be read off by comparing with the single-instanton measure and the IKKT matrix model". Only Tr_k(W^cW^c) appears. No (Tr_k W)^2, and no remark on Chan-Paton ordering, volume or the D3-side D-term.
- Note: "comparing with the single-instanton measure" cannot by itself separate Tr W^2 from (Tr W)^2, since they agree at k=1. (Our inference.)

### Polchinski, "TASI lectures on D-branes", hep-th/9611050 -- the direct answer to Q2
- Eqs `59act`, `xyact` (one brane of each kind, ND=4): potential (1/4g_p^2 + 1/4g_{p'}^2) sum_I (chi^dag tau^I chi)^2. "The second term is from the N=2 D-terms for the two gauge fields"; the g's are "the effective Yang-Mills couplings".
- Eq `04pot` (one D0, n D4): (1/4g_0^2) sum_I (chi_i^dag tau^I chi_i)^2, "except that we have taken the 4-branes to have infinite volume so that their $D$-term drops out". "The potential is exact on grounds of N=2 supersymmetry."
- Johnson, "D-brane primer", hep-th/0007170, eq `potl`: same, "here the D4-branes have infinite volume and so their $D$-term drops out".
- Caution (our inference): the printed factors are 1/4g^2, but chi has a canonical kinetic term. Integrating out D from D^2/(2g^2) + D.chi^dag tau chi gives g^2, not 1/g^2; and only g_{p'}^2/V -> 0 makes the larger brane's term drop out, as the text says. Read the printed 1/g^2 as g^2 before copying. Supersymmetry and gauge-theory argument, not an amplitude.

### Hashimoto, hep-th/9608127
- Vertex operators for ND strings; the low-energy action has D-terms for **both** U(Q5) and U(Q9) (1/4 g^2 sum D^2 + 1/4 g'^2 sum D'^2). Checks three-point and chi-chi-A-A amplitudes. **Does not** compute chi^4. No explicit volume factor. NS sector only.

### Maccaferri-Merlano, 1801.07607 (large Hilbert space) and 1905.04958 (small)
- Sec. 4 / sec. 6, D3/D(-1), general N and k, zero momentum, bosons only. The localised quartic potential is S = -(1/16) tr[D D], with one auxiliary matrix holding an N x N slot ([A,A] + (1/2) omega gamma omegabar) and a k x k slot ([a,a] - (1/2) omegabar gamma omega).
- Eq. `EFF`: +(1/4)(omega gamma^{mu nu} omegabar)^2 + (1/4)(omegabar gamma^{mu nu} omega)^2: **equal coefficients on both sides**. So for N=1 the double trace has the same weight as the single trace in that normalisation.
- "If we switch off the D3 degrees of freedom, this result is in agreement with [Billo]... We also get the algebraic couplings on the D3 which were not considered in [Billo] because they are alpha' suppressed wrt the couplings on the D(-1)'s, by dimensional analysis."
- Assumption: <Delta Deltabar> and <Deltabar Delta> have equal magnitude. No volume is stated. By Mattiello-Sachs (below) their ratio is a ratio of disk partition functions, so equal weight amounts to a choice of volume or field normalisation (our inference).
- Fermions left open: "It would be also interesting to see if some couplings involving space-time fermions localize."

### Vosmera, 1910.00538
- Sec. 5.1: both moment maps for N D3 and k anti-D(-1). The branes "we may take to be toroidally compactified without changing the content of the discussion below".
- Includes a direct check of the four-stretched-string term, but its twist correlators have no (pi/2K)^2. They match the *bosonised* (array of D(-1), special radius) correlators of Mattiello-Sachs, not the noncompact ones. (Our reading; he does not flag it in the parts read.)

### Mattiello-Sachs, 1803.07500 and 1902.10955
- 1803.07500: noncompact four-twist correlators with K and E, used by SWY. Twist and anti-twist two-point functions differ by **alpha = Z_D/Z_N**; at infinite volume alpha -> 0, "which means that the partition function Z_N is divergent. However, Z_N can be regularized, for example compactifying the boson on a circle of radius R, which would give Z_N=1/R". This is the worldsheet origin of the 1/V. One brane of each type.
- The same ratio appears generally in Erler-Maccaferri, 1406.3021: f_ji = (g_i/g_j) f_ij^{-1}, with g_i the disk partition function; a Neumann circle is normalised to 2 pi R.
- 1902.10955: k=1, N=2 at third order; the contact terms come from odd moduli (picture changing). Two footnotes record errors found by others (a sign, and a missed twisted-vacuum difference). No total-derivative statement.

### Billo, Frau, Fucito, Lerda, Liccardo, Pesando, hep-th/0211250
- General k, N action from disks with auxiliary fields; the w^4 disk itself is not computed. Mixed disks are normalised by "the lowest brane"; "g_YM -> 0 if g_0 is fixed". D3-side D-term absent.
- Billo et al. 2101.01732 (D(-1)/D7): cubics verified, but "If one applies this method to compute the 4-point amplitudes and obtain the quartic couplings, one encounters divergent integrals over the vertex insertion points".

### Gava-Narain-Sarmadi, hep-th/9704006 -- closest *amplitude* with volume and several lower branes
- p inside p+2 on a torus with N flux units: **two** ND directions, near-massless tachyon, so not our system.
- App. A: four-twist disk with winding sum, reducible gauge exchange removed (eq. `quartic`). Eq. `potential`: (1/2 pi^2)(1 + 1/N)(chi chibar)^2.
- For m p-branes, eq. `Nmpot`: (1/2 pi^2)(1/N)(sum_i |chi^i|^2)^2 **plus** the U(m) D-term. So the double trace is suppressed by the ratio of the two effective couplings. The m>1 form is "just obtained from the supersymmetric U(1) x U(m) gauge theory", not a new disk calculation.

### Antoniadis-Benakli-Laugier, hep-th/0011281 -- closest amplitude with four ND directions
- Eq. `mastereq`: four ND **fermions**, D3/D7, full Chan-Paton delta structure. One structure carries the D3 channel with unit weight; the other carries the D7 channel with weight l_s^4/(R1 R2 R3 R4). It "reflects the suppression of the coupling of the D7 brane states compared to those of the D3 branes by the volume of the extra dimensions".
- At infinite volume (sec. 4.1) the 77 zero mode goes, but the KK continuum and oscillators leave finite contact terms (coefficients 0.59 and 0.20). Those carry momentum, so they are higher order in alpha' than the zero-mode potential, but "drops out" should not be read as "the whole ordering vanishes".
- Chemtob 0808.1242 reproduces this amplitude with explicit T_1234 and T_4321.

### D1/D5 on T^4
- Hassan-Wadia, hep-th/9712213: k11 = 1/(alpha' g Q1), k55 = V4/(alpha'^3 g Q5); potential k11 D(1)^2 + k55 D(5)^2; "in the limit V_4 -> infinity, the (5,5) sector decouples and the gauge group U(Q_5) reduces to a flavour group". Gauge theory plus T-duality.
- David-Mandal-Wadia, hep-th/0203048: g_1^2 = g_s/(2 pi alpha'), g_5^2 = g_s/(2 pi alpha' vtilde), V_T4 = alpha'^2 (2 pi)^4 vtilde. **So g_5^2/g_1^2 = alpha'^2 (2 pi)^4 / V.** The T-dual statement for D(-1)/D3 would be g_3^2/(V g_0^2) = (4 pi^2 alpha')^2/V = (2 pi)^4 alpha'^2/V (our transcription; check against your own normalisation).
- DeWolfe-Freedman-Ooguri, hep-th/0111135 (defect): the potential contains (1/2) delta(0)(qbar sigma T q)^2, the continuum form of 1/V. "this is a harmless artifact"; correct perturbation theory follows "if one neglects the delta(0) term" and uses a modified exchange propagator |k|, which vanishes at zero momentum. Useful support for a vanishing (Tr_k W)^2 at V = infinity.

### Others opened
- Dorey-Hollowood-Khoze-Mattis, hep-th/0206063, sec. 10: D5/D9 action, no D9 D-term; "we shall not keep a careful track of the overall normalization".
- Green-Gutperle, hep-th/0002011, eq. `dterm`: k=1 action with (g_0^2/4)(W^c)^2. No k>1 or volume statement.
- Maldacena thesis, hep-th/9607235: V = sum D^2 over both groups; "We have not been very careful with the precise numerical normalization".
- Lust-Mayr-Richter-Stieberger, hep-th/0404134: four twisted matter fields normalised by gauge exchange; intersecting branes, not D-terms.
- Agmon et al., 2205.00609: Sen-gauge quartic for D-instanton collective modes only. Maccaferri et al. 1912.05463: heterotic localisation, no D(-1)/D3.
- Douglas hep-th/9512077 and Billo et al. 0807.1666: searched by keyword only; nothing found on the points here.

## 3. Verdicts in more detail

**Q1.** KNOWN that both D-terms exist and give, for N=1, both Tr_k W^cW^c and (Tr_k W^c)^2. SWY omit the second without comment. We found no paper that computes the *bosonic* D(-1)/D3 four-w disk for general k and N with noncompact twist correlators and the Chan-Paton orderings kept apart.

**Q2.** KNOWN: relative weight g_{p+4}^2/(V g_p^2), vanishing for a noncompact higher brane (Polchinski; Johnson; Hassan-Wadia; ABL; Mattiello-Sachs for the worldsheet reason). Any (Tr W)^2 correction should be presented as a **finite-volume effect, not as an error in SWY**, whose D3 is noncompact. What we did not find is the explicit coefficient for D(-1)/D3 zero modes derived from a disk.

**Q3.** We found no earlier example of a full k>1 check. Billo et al. compute sample cubic disks, then assert the rest ("If we proceed systematically and compute all amplitudes on mixed disks..."). Earlier repo note PHASE.md reached the same view.

**Q4.** We found no earlier example.
- arXiv shows v1 only (24 Feb 2026).
- INSPIRE citers (recid 3123596): 2612.31208, 2612.27028, 2606.06596, 2603.29926. All four downloaded and every SWY citation read by text search: 2606.06596 and 2603.29926 cite it in lists; 2612.31208 and 2612.27028 discuss its D^4F^4 multi-instanton result (2612.27028: "while the leading one-instanton contribution agrees with the earlier Green--Gutperle proposal, the multi-instanton sector does not"). None mentions the k>1 disk couplings, the contact term or a double trace, and none rechecks the matrix integral.
- GitHub repo: one notebook, one commit, no README, no forks or stars. No elliptic functions anywhere, so **the w^4 contact integral is not there**. Its fundamental-sector check is for k=2 and tests the *bosonic* terms against the Q-exact form, with single-trace (1/4) W^cW^c put in by hand. That tests SWY's algebra, not the disk coefficient. For the mu-w-psi term it says: "Let's postpone matching this term for a bit"; it is set to zero and we saw no later match.

**Q5.** With parameter x: (1/x)(pi/2K)^2[1 - E/((1-x)K)] = d/dx (pi/2K(x))^2. It follows from dK/dx = [E - (1-x)K]/(2x(1-x)). NUMERICAL recheck at 30 digits (x = 0.03, 0.37, 0.95): difference below 1e-30.
- The integral over 0 to 1 is therefore **-1, not 0**, for each cyclic order, approached only logarithmically at x -> 1. SWY's vertex region runs from x = alpha^{-2} to 1 (alpha the stub parameter), where it gives -(pi/2K(alpha^{-2}))^2 per order.
- So SWY's cancellation relies on the two orders carrying opposite spinor sign *and equal Chan-Paton factor*. For k>1 at N=1 the factors differ by order, so it is not automatic. This is our inference; no source says it. The -1 comes wholly from the x=0 end, so it must be combined with the exchange subtraction in the same scheme before anyone reads it as physical.
- Mattiello-Sachs give the logarithmic derivative of the correlator in terms of E/K, which is nearly the same formula.

## 4. What was searched
- arXiv API: D(-1)/D3 with string field theory; D-instanton with D3-brane or string field theory, Feb-Dec 2026; twist fields four-point; Dirichlet-Neumann D-branes; D0-D4 potential; Scheinpflug and Yin; moduli action; Yang-Mills instantons in SFT; mixed disk.
- INSPIRE: about 25 title and full-text queries, plus citers of 2602.21281, 1801.07607, 1905.04958, 1910.00538, 1902.10955, 1803.07500, 9608127 and the first 45 of 129 citers of 9704006.
- OpenAlex (6 queries); Zenodo public records (8 queries, nothing relevant; several matched on loose words, so this is weak evidence); web search (6 queries). About 45 paper sources downloaded; the ones above were read at the relevant sections, others by keyword only.

## 5. Not opened, or only partly
- Polchinski, *String Theory* vol. 2, sec. 13.5-13.6: no free copy found. The TASI lectures are the open precursor; the book may correct the 1/g^2 factors.
- Johnson, *D-Branes*, open-access edition: the download returned an error page. Used the primer instead.
- Vosmera's thesis (INSPIRE 1818608): not opened; it may extend 1910.00538. Mattiello's thesis: searched by keyword only; repeats alpha = Z_D/Z_N.
- GitHub issues and pull requests: page refused, so unseen.
- The other 84 citers of hep-th/9704006, and talks or videos on SWY.
