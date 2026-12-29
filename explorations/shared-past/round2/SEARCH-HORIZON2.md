# Was the exact tangential formula already published? Second search

29 December 2026 · Claude, literature searcher. This follows [SEARCH-HORIZON](SEARCH-HORIZON.md), which could not open Gal'tsov's 1982 paper. It derives nothing new. One numerical check is mine, and is marked.

**The question.** A charge or mass held still near a slowly turning hole is dragged sideways. By the fluctuation–dissipation theorem that drag fixes the zero-frequency tangential noise near a still hole, which is claim E. So has anyone published the exact drag, at every radius, for an electric charge (s = 1) or a mass (s = 2)?

## Verdict

| Case | Verdict |
|---|---|
| s = 0, scalar | **KNOWN.** The exact mode sum at every radius and every spin is in Teukolsky's thesis (submitted July 1973), eq. (6.1), earlier than the two papers we credited |
| s = 1, electric | **Implicit since 1973 in the same thesis.** Every ingredient is there at any radius. He says the general sum can be written but is "rather cumbersome", and prints only the far-away limit. We found nobody who prints the sum, reduces it to a closed form, or links it to noise or Rindler |
| s = 2, mass | **Only far-away formulas found.** The thesis has the exact radial solutions, but takes the source far away and ignores the stresses that hold it |
| Gal'tsov 1982 | **Still not opened.** The two reviews we found that quote it give far-away formulas only |

So claim E for s = 1 must now be worded as a closed form of a sum that Teukolsky set up, plus its reading as noise. "We found no earlier example" still holds for the closed form and that reading, with Gal'tsov 1982 named as unread. Nothing here meets the bar, and no specialist has checked it.

## The main find: Teukolsky's thesis

S. A. Teukolsky, *Perturbations of a rotating black hole*, Caltech, submitted 19 July 1973, degree 1974. Part VI(a), "Spin Down of a Rotating Black Hole", pp. 140–158. Open at [Caltech](http://resolver.caltech.edu/CaltechETD:etd-08022006-094950) and [INSPIRE](https://inspirehep.net/files/216410b421693ef3dd9b1a9b5dedbf6b). INSPIRE lists no citations, which may be why the literature misses it. I read the equations from the page images.

The source is a point particle held at fixed radius b outside a hole of any spin a.

* **Torque at the horizon:** eqs. (3.5), (3.6) and (3.15) for scalar, electric and gravitational fields.
* **Sources:** (4.5) scalar and (4.10) electric, both exact at any b. (4.13) is gravitational, "held fixed by stresses which we shall henceforth ignore", and is then taken far away in (4.14) and (4.16).
* **Exact radial solutions for every spin of field:** (5.4), (5.7) to (5.11).
* **Scalar, exact, (6.1):** a sum over l and m of hypergeometric functions, for every b and a. Far away, (6.2): −(aμ²M²/3b⁴) sin²θ₀.
* **Electric:** "Using equations (3.6), (5.4), (4.10) and (5.9)-(5.11), we can write out an expression similar to equation (6.1) for dJ^(em)/dt. The general expression is rather cumbersome, so we shall restrict ourselves to the case b→∞". Then (6.3): −(2e²aM²/3b⁴) sin²θ₀.
* **Gravitational, far away, (6.4):** −(8μ²aM⁴/5b⁶) sin²θ₀ (1 − 3a²/4M² + (15a²/4M²) sin²θ₀). He notes this is four times Hartle's 1973 result at small a and suspects a slip in one of them. **Anyone using either number should settle that.**

**Check (NUMERICAL, mine, not refereed).** I put his equations together at first order in a, summed over l, and compared the dependence on b with 1/(b³(b−2M)). They agree to nine digits at b = 2.3, 3, 6 and 20M, for scalar and electric. With (6.3) this makes the electric torque −(2e²aM²/3) sin²θ₀ / (b³(b−2M)). That is the shape claim E needs. So his ingredients do contain claim E for s = 1, and they check it by a separate route. I did not check gravity.

## Gal'tsov 1982

*J. Phys. A* 15, 3737. OpenAlex lists it as closed with no repository copy. Searches of INSPIRE, arXiv, the publisher's page, the author's later papers and the open web found no free text. I used no pirate site.

* **Abstract:** Green functions for s = 0, 1 and 2 from the Teukolsky equation. The sideways force stays finite for a particle at rest, and "emerges as the counteraction to Hawking's tidal friction". It doesn't say whether the force is exact in radius.
* **[Khusnutdinov, Physics-Uspekhi 48, 577 (2005)](https://ufn.ru/ufn05/ufn05_6/ufn056b.pdf)**, about p. 583, gives all three forces for a particle at rest in Kerr: ⅓ and ⅔ times Jq²M² sin²θ/r⁴, and (8/5)Jm²M⁴ sin²θ/r⁶ [1 + (3J²/4M²)(5 sin²θ − 1)]. These are single powers of r, and they equal Teukolsky's far-away (6.2) to (6.4).
* **[Khusnutdinov 2005.11388](https://arxiv.org/abs/2005.11388)**, eq. (52), says the scalar and electric forces are for a particle "at rest far from the Kerr black hole". For strong fields it turns to the scalar result of Burko and Liu, eq. (53).

A reviewer who had an exact electric formula to hand would probably have quoted it. That is a hint, not proof. **A library copy is still needed before anything is published.**

## Other sources opened

* **[Press 1972](https://inspirehep.net/files/defad8e396207bfd81b8b8aa7278d8ae)** (Paper VI in his thesis; *ApJ* 175, 243): scalar shell sources at any radius, eq. (12), but the torque is taken far away, eq. (16).
* **[Damour's thesis](https://www.ihes.fr/~damour/Articles/these2.pdf)** (in French), pp. 75–86: horizon currents for any slowly turning hole in a given outside field, eqs. (35a) to (38), worked out for a uniform magnetic field. Tides, (63) to (68), for distant satellites. No point charge.
* **[Burko and Liu gr-qc/0103008](https://arxiv.org/abs/gr-qc/0103008)** and **[Ottewill and Taylor 1205.5587](https://arxiv.org/abs/1205.5587)**: scalar only, closed form.
* **Hartle 1973**, *PRD* 8, 1010, and **Hartle 1974**, *PRD* 9, 2749: closed, abstracts only. [Fang and Lovelace gr-qc/0505156](https://arxiv.org/abs/gr-qc/0505156) describe the first as a distant moon with a general treatment of l and m. **Get this one from a library too.** Suen, Price and Redmount 1988: abstract only.
* Shmalo, [Zenodo 25700710](https://zenodo.org/records/25700710), 28 December 2026: tidal heating of spinning holes and a fluctuation–dissipation identity. Abstract only. It makes no claim about held sources or Rindler.

## What was searched

* **Citation lists, by title:** Gal'tsov 1982 (92 on INSPIRE, 115 on OpenAlex), Hartle 1973 (129), Hartle 1974 (before 2000), Suen and others (23), Ottewill–Taylor (19), Léauté–Linet 1982 (27), Burko 2000 (25 of 69), Damour 1978 (filtered by title). About 20 citing papers opened or searched by keyword, including two by Gal'tsov ([1012.2846](https://arxiv.org/abs/1012.2846), [1012.3085](https://arxiv.org/abs/1012.3085)). None gives an exact electric or gravitational force on a held source off the axis.
* **arXiv, Zenodo, GitHub and the web:** static charge and torque, tidal friction, drag with fluctuation–dissipation, tangential decoherence, up to 29 December 2026.
* Gal'tsov's Russian book (Moscow, 1986): no open copy found.

## What to change

1. Credit Teukolsky's thesis first for s = 0 and for the s = 1 ingredients, then Press, Gal'tsov, Burko–Liu and Ottewill–Taylor.
2. Call the s = 1 result a closed form and a new reading of a known sum, not a new calculation of the drag.
3. For s = 2, keep the correction in [REVIEW4](REVIEW4.md): a single held mass is not the claimed source, and the holding stresses matter.
