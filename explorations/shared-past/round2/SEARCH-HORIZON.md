# Has anyone already published claims E and F?

29 December 2026 · Claude, literature searcher for line 8 of [round two](../ROUND2.md). This checks claims from [the horizon scout](SCOUT-HORIZON.md). Nothing here is a new derivation. Where I turned one paper's formula into another's units, I say so, and that step is unrefereed.

## Verdict

| Claim | Verdict |
|---|---|
| E, scalar field itself (s = 0) | **KNOWN**, [Higuchi, Matsas, Sudarsky](https://arxiv.org/abs/gr-qc/9806093) |
| E, tangential electric field (s = 1), every radius | **No earlier example found, but close to several papers.** The far-away coefficient is implicit in two papers. The horizon formula that gives the exact answer is published, though only worked out for radial splitting. The most likely place for an earlier exact result, Gal'tsov 1982, I could not open |
| E, tidal field (s = 2), every radius | **No earlier example found.** The ingredients for the far-away value are published |
| E, radial splitting fails | **KNOWN** in closed form. A preprint of 10 November 2026 tabulates the failure |
| F, floors p²H²/12 and (9π/20) G QᵢⱼQᵢⱼ H⁴ | **No earlier example found.** The method is a standard minimisation. The nearest paper answers a different question |

## Claim E: the closest papers

**Do the three papers named in the brief contain the coefficient?**

* **[Gralla and Wei 2311.11461](https://arxiv.org/abs/2311.11461): the method, not the number.** Their general formula, eq. (142), needs only the static field on the horizon, so it would give the tangential case. They evaluate only charges displaced along the axis, which is radial: eq. (150) for Kerr, (151) for Schwarzschild, (152) far away. They compare with Rindler only near the horizon, eq. (156). No tangential case and no equality.
* **[Biggs and Maldacena 2405.02227](https://arxiv.org/abs/2405.02227): implicit, far away only.** Eq. (14) holds for any orientation through N = δ − 3b̂b̂, eq. (16), with isotropic hole noise, eq. (28). They then "take Alice's dipole to point radially", eq. (29). Put a tangential dipole in and the rate is a quarter of the radial one, which is the Rindler value with a = GM/b². They don't say so. Eqs. (17), (21) and (32) do the same for gravity, but they drop the prefactor in (33).
* **[Wilson-Gerow, Dugad, Chen 2405.00804](https://arxiv.org/abs/2405.00804): flat space only.** Eqs. (106) to (108) give the electric noise and a³/6π², and call it isotropic. For a scalar dipole, eq. (102) is not isotropic: four times larger along the acceleration.

**A classical route we had missed.** A charge held still near a slowly turning hole is dragged sideways. That is the same as a charge moving slowly along the sphere of a still hole, so the drag fixes the tangential noise through the fluctuation-dissipation theorem.

* **[Burko and Liu gr-qc/0103008](https://arxiv.org/abs/gr-qc/0103008), eq. (80), and [Ottewill and Taylor 1205.5587](https://arxiv.org/abs/1205.5587), eqs. (4.68) and (4.69)**, give this force for a *scalar* charge, exactly, at any position outside Kerr. I took the slow-rotation limit and converted it to noise. The result is α³/12π² per unit q²d², the transverse Rindler value of 2405.00804 eq. (102), to machine precision at r = 2.2, 3, 6 and 50 M. **So the same equality for the tangential gradient of a scalar has been implicit since 2001, and proved since 2012.** (Burko and Liu fitted theirs to numerics.) Neither paper mentions noise, Unruh or Rindler. The conversion is mine and needs a referee.
* **Gal'tsov, J. Phys. A 15, 3737 (1982)** did this for spins 0, 1 and 2. A review, [2005.11388](https://arxiv.org/abs/2005.11388) eq. (52), quotes the far-away forces: ⅓ for scalar charge and ⅔ for electric charge, times J q²M² sin²θ/r⁴. The electric one converts to the Rindler value far away. **I could not open the paper. If it has the exact electric force at any radius, claim E for s = 1 is implicit there.** Burko and Liu say only that their *far-away* limit agrees with it.

**A very recent neighbour, on Zenodo.** K. Michail, "Decoherence near extremal black holes", [record 24112479](https://zenodo.org/records/24112479), 10 November 2026.

* It gives exact radial rates at every radius: eq. (6) and (7) for scalars, eq. (10) for light. It compares them with a Rindler-type law using the *local temperature*, not the proper acceleration, and Table 3 shows that law failing outside Schwarzschild (ratio 0.0045 for light at 6M).
* It treats radial splitting only. Its one tangential remark is that the l = 0 share vanishes. So it doesn't contain claim E or contradict it, but a reader could think it does. Any write-up must explain the difference.
* Its eq. (5) sums (2l+1)(Q_l′)² over all l and gets (3z²+1)/3(z²−1)³. Remove the l = 0 term and you have the scout's 4/3(z²−1)³. Its eq. (20) generates the whole family. So the s = 1 sum is **KNOWN in all but the last subtraction**.
* Its eq. (14) gives the Rindler graviton rate, 8GQ²a⁵/15π for a uniaxial quadrupole. That matches the scout's (4/5π) G QᵢⱼQᵢⱼ a⁵.

A companion, [record 24484768](https://zenodo.org/records/24484768) (23 November 2026), covers finite separations. For black holes it treats positions on one axis only.

**Papers citing the 1998 results.** I read every title in both lists (28 and 29 papers on INSPIRE) and opened the relevant ones.

* [Crispino, Higuchi, Matsas gr-qc/9804066](https://arxiv.org/abs/gr-qc/9804066) say the electric response "immediately implies that there is no equality analogous to that found in the scalar case". This is about the total response of a charge, not field strength.
* [Brito and others 2603.09948](https://arxiv.org/abs/2603.09948): no dipole, tangential field or tidal noise. Appendix B, eqs. (B1) and (B5), proves a Legendre sum with different weights, so it is related to ours but not the same.
* The scalar equality already fails [above four dimensions](https://arxiv.org/abs/gr-qc/0410139) and for [charged holes](https://arxiv.org/abs/gr-qc/0002072). For [de Sitter](https://arxiv.org/abs/gr-qc/0308015) the authors compare with Schwarzschild–de Sitter and find no general match. The new cases should be tested in the same places.
* [Batista and others 2605.00956](https://arxiv.org/abs/2605.00956): flat space only.

**Others opened, all radial or far away.**

* [DSW 2407.02567](https://arxiv.org/abs/2407.02567), "restricting consideration to the case of radial separation".
* [Li 2411.04734](https://arxiv.org/abs/2411.04734), eq. (5.12), charged holes.
* [Li, Man, Wang 2606.14178](https://arxiv.org/abs/2606.14178), eq. (4.54), a scalar far away.
* [Zhou and Yu 1203.5867](https://arxiv.org/abs/1203.5867) assume radial polarisation because it "significantly simplifies" the work. [Menezes 1512.03636](https://arxiv.org/abs/1512.03636) does the same.
* [Kobayashi 2610.39243](https://arxiv.org/abs/2610.39243): far-away tidal scaling. Read by keyword only.
* [Jakubec and others 2605.13677](https://arxiv.org/abs/2605.13677): flat-space worldlines.

## Claim F: the closest papers

* **[Danielson, Kudler-Flam, Satishchandran, Wald 2501.04773](https://arxiv.org/abs/2501.04773)** find the best *continuation* after a given time, for a given past: eqs. (26) to (31), and (34) for a black hole. The past is fixed and there is no minimum over whole histories. No number like 1/12 appears.
* **[Danielson, Kudler-Flam, Satishchandran 2512.20754](https://arxiv.org/abs/2512.20754)** use the same recovery idea (Section IV) and give no floor for a stated peak separation.
* **[DSW 2301.00026](https://arxiv.org/abs/2301.00026)** eq. (3.23) and **[Li 2501.00213](https://arxiv.org/abs/2501.00213)** give rates for holding, not a floor.
* **[Kudler-Flam and others 2503.19957](https://arxiv.org/abs/2503.19957)** eq. (5.14) estimates photons from a long-lived dipole in de Sitter space. An estimate, not a minimum.
* **[Mari, De Palma, Giovannetti 1509.02408](https://arxiv.org/abs/1509.02408)** optimise the *time* needed to test a superposition in flat space, not the radiation.
* **[Martinetti and Rovelli gr-qc/0212074](https://arxiv.org/abs/gr-qc/0212074)** have the finite-lifetime temperature. I found no paper that joins it to decoherence.
* **The method is ordinary.** Least-cost pulses for a given noise spectrum are a known subject in quantum control, for example [Gordon, Kurizki, Lidar 0804.2691](https://arxiv.org/abs/0804.2691) (abstract only). Only the horizon numbers and the "deadline" reading could be ours.

## The "5 minutes" in 2205.06279

**The scout is right that it doesn't follow. There is also a likely reason.**

* The text says: "if one separated an electron into two components one meter apart … On the other hand, if this experiment were done at b = 6GM/c², then T_D ∼ 5 minutes." So it is the same experiment: one electron, one metre, one solar mass. No larger charge or distance is meant.
* Version 1 says b = 6M. Version 2 says 6GM/c². Both say 5 minutes.
* Eq. (15) in SI units gives **63 days** there. Scaling their rounded 10⁴³ years by b⁶ gives 158 days.
* Scaling 10⁴³ years to **b = GM/c²** gives **4.9 minutes**. So it looks as if the factor 6⁶ = 46,656 was dropped. That is my inference, not something they say.
* To get 5 minutes at 6GM/c², charge times distance would need to be about 135 times larger. Gralla and Wei's correction, a factor 3π², makes the time longer still.
* [Satishchandran's 2025 review 2508.20171](https://arxiv.org/abs/2508.20171), eq. (7), repeats it with explicit scalings to the innermost orbit, one electron charge and 1 m. The rest of the paper doesn't depend on it.

## Who would use this

* **Claim E:** people working on horizon decoherence, who have only radial formulas in closed form, and the group working on static sources in Hawking radiation, whose stated 1998 conclusion it qualifies. Specialists only.
* **Claim F:** the same decoherence community, as a quotable constant. Smaller.

## Before anyone writes this up

1. Get Gal'tsov 1982 from a library and read its static limit for electric charge.
2. Cite Burko–Liu, Ottewill–Taylor, Gralla–Wei, Biggs–Maldacena and Michail as close precursors.
3. Referee the drag-to-noise conversion. It is also an independent check of claim E.

## What I searched, 29 December 2026

* **INSPIRE:** full citation lists of gr-qc/9806093, gr-qc/9804066, 2603.09948 (none yet), 2205.06279, 2301.00026, 2311.11461, 2405.00804, 2405.02227, 2407.02567, 1205.5587, gr-qc/0103008, Gal'tsov 1982 and Hartle 1973. The decoherence lists run to 22 December 2026. Also about 40 abstract, title and full-text queries: static charge, friction, drag, torque, membrane paradigm, Brownian motion, atoms outside Schwarzschild, finite lifetime, soft photons, least decoherence.
* **arXiv, OpenAlex and web search:** the same ideas in other words.
* **Zenodo, public search only:** about 20 queries. Two Michail records matter. The rest were unrelated or not about these quantities. Two title queries kept failing: de Sitter with decoherence (a wider version had worked), and Unruh with electric field (not covered another way).
* **GitHub:** four repository searches, no hits.

**Could not open:** Gal'tsov 1982; Hartle, Phys. Rev. D 8, 1010 (1973), abstract only; Suen, Price and Redmount, Phys. Rev. D 37, 2761 (1988), abstract only; Candelas and Sciama, Phys. Rev. Lett. 38, 1372 (1977), abstract only; Sciama, Candelas and Deutsch, Adv. Phys. 30, 327 (1981), not even an abstract. The theses by Crispino, Castiñeiras and Danielson I know only from their listings or abstracts. Semantic Scholar refused requests.

"No earlier example found" means just that. The 1970s and 1980s papers are the weak spot.
