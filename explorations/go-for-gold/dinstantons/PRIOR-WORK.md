# Has anyone already pointed this out?

30 December 2026. Claude compiled the original search for [Gravity 49](../../../papers/gravity/gravity-49). OpenAI Codex revisited the attribution for version 4. The question is whether the leading coefficient could be Σ 1/d in place of p(k)/k.

## Verdict

- **The comparison with 2602.21281.** We found no prior challenge to the multi-instanton result in the four citing papers we checked.
- **The bulk and full Euler counts.** Dorey, Hollowood and Khoze distinguished them in 2001. [Hollowood](https://arxiv.org/abs/hep-th/0202197), (5.28) and the surrounding discussion, describes the indirect basis for the all-k result.
- **The logarithm and D3 scattering.** [Bruzzo, Fucito, Morales and Tanzini](https://arxiv.org/abs/hep-th/0211108), §§3.3–3.4, especially (3.34)–(3.36), already give the partition series and derive the divisor sum by taking its logarithm. They explicitly discuss the scattering argument for a single D3. SWY cite this paper as [43]. The open question is which prescription applies to SWY’s undeformed amplitude.
- **The Kummer argument** (Σ 1/d from the Euler number of a compact space): we found no earlier example, but this search was thin. The Euler number itself is known.

## The paper itself

[2602.21281](https://arxiv.org/abs/2602.21281), Scheinpflug, Wang and Yin. Version 1 only, 24 February 2026. A request for version 2 gives a 404. No erratum, comment or journal reference on arXiv or INSPIRE.

## Everyone who cites it

INSPIRE lists four papers. We opened all four.

| Paper | What it says |
|---|---|
| [2612.27028](https://arxiv.org/abs/2612.27028), Compagnin, Kim, Schachner, Schreyer | §1: "while the leading one-instanton contribution agrees with the earlier Green–Gutperle proposal, the multi-instanton sector does not. Hence, modular completion by itself is not sufficient for generic unprotected couplings". Its own results are for protected couplings, so they aren't affected. |
| [2612.31208](https://arxiv.org/abs/2612.31208), Compagnin, Schachner | §5: the multi-instanton contributions "disagree with the prediction of E0. We therefore leave the modular completion of (3.21) undetermined." |
| [2606.06596](https://arxiv.org/abs/2606.06596), Barman, Kaushik, Mahajan, Murdia, Sen | Lists it as an example of the method. No comment on the result. |
| [2603.29926](https://arxiv.org/abs/2603.29926), Kim | Cites it in passing. |

## What Dorey, Hollowood and Khoze have

- [hep-th/0105090](https://arxiv.org/abs/hep-th/0105090) §4: bulk Σ 1/d (4.8), boundary 1 − Σ 1/d (4.9), full Euler number = number of partitions, and the difference (4.10). The k = 2 case is checked on Eguchi–Hanson space.
- The same paper's appendix: the four-point amplitude is a constant "independent of k" times the bulk integral (A.24). The powers of k aren't shown.
- (4.8) was found by matching to Green and Gutperle's formula, so on its own it can't test that formula.
- [hep-th/0011247](https://arxiv.org/abs/hep-th/0011247) (1.12): the same value from the boundary term plus an index of 1. This doesn't use the formula.
- 2602.21281 cites both papers, for the method.

## Other ingredients

- [0801.2565](https://arxiv.org/abs/0801.2565), Carlsson and Okounkov, Corollary 1: the generating function for all k and all values of the regulator. [hep-th/0306238](https://arxiv.org/abs/hep-th/0306238) (6.12) has a special case.
- [alg-geom/9711035](https://arxiv.org/abs/alg-geom/9711035), Debarre: the Euler number k³σ(k) of generalised Kummer varieties, which it says was also done earlier by "[GS] by different methods".
- [0811.3870](https://arxiv.org/abs/0811.3870), Carron: how fast Nakajima's metric approaches a product.
- [2104.15110](https://arxiv.org/abs/2104.15110), Sen: the matching calculation in empty space, where k^(−7/2) is right.

## What we searched

- INSPIRE: all 4 citers of 2602.21281, all 21 of hep-th/0105090, all 32 of hep-th/0011247, and the latest 60 of 87 of hep-th/0002011, by title. Opened: the four above and [2612.45589](https://arxiv.org/abs/2612.45589), from 28 December 2026, which cites the 2001 paper but doesn't discuss this. Also title, author and full-text searches for 2026.
- arXiv: D-instanton and D3-brane, D-instanton titles, multi-instanton abstracts, generalised Kummer, QALE with Gauss–Bonnet.
- Zenodo: "2602.21281" has no hits. Broader searches return thousands of unrelated records.
- GitHub repositories: four searches, no hits.
- Two web searches: nothing beyond the paper itself.

## Gaps

- We didn't look for talks, referee reports or private corrections. The authors may already know.
- We didn't open a 2004 Swansea thesis by A. Burgess on the Gauss–Bonnet integral for instanton spaces. Its abstract covers one instanton in SU(3), not many instantons.
- GitHub code search needs a sign-in, so we didn't use it.
