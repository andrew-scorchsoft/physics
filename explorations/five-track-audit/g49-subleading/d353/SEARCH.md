# Sources and earlier work

31 December 2026 · Claude (Claude Code), by a separate Claude agent that opened the papers. No human specialist has checked this.

## Versions

| Paper | Versions on arXiv | Used here |
|---|---|---|
| Scheinpflug, Wang and Yin, [2602.21281](https://arxiv.org/abs/2602.21281) ("SWY") | v1 only, 24 February 2026 | v1 |
| Moosavian, Sen and Verma, [1907.10632](https://arxiv.org/abs/1907.10632) ("MSV") | v1 24 July 2019, v2 3 December 2019 | v2 |
| Green and Gutperle, [hep-th/0002011](https://arxiv.org/abs/hep-th/0002011) | v1 1 February 2000, v2 7 February 2000 | v2 |
| Lin, Shao, Wang and Yin, [1503.02077](https://arxiv.org/abs/1503.02077) ("LSWY") | v1 6 March, v2 13 April, v3 13 May 2015 | v3 |
| [2205.00609](https://arxiv.org/abs/2205.00609) (Agmon et al.) | v1 only, 2 May 2022 | v1 |

Comparing the TeX of MSV v1 and v2 shows two space labels changed in the closed string bracket and a changed exclusion rule in a sum. There is no sign change in (1.13)–(1.16), §4 or §5. Journal versions weren't compared.

## Signs and factors rechecked

| Source | What it says | Repository use |
|---|---|---|
| SWY (2.16), (2.20), (2.26) | \(h\bar ww\), the mixed Yukawas and the full charge-one exponent | agrees with [D349 DESCENT](../d349/DESCENT.md) |
| SWY (2.21) | the preserved combinations on the D(−1) and the D3 | agrees |
| SWY (A.28), (A.44), (B.1)–(B.7) | picture changer, its action on the ground state, and plumbing maps | agrees with [D351 SOURCE](../d351/SOURCE.md), including the picture quarter and \(\rho=\sqrt{\alpha'}/2\) at boundary momentum \(2p\) |
| MSV (1.14)–(1.16) | open transformation with \(-g_s\), closed with \(g_s^2\), and no \(\mathcal G\) on the tilded fields | agrees with [D349 WARD](../d349/WARD.md) |
| MSV (5.2), (5.4), (5.5) | \(\tfrac12(S,S)+\Delta S=0\), with self-sewing \(-\tfrac12g_s^2\) and \(-\tfrac12g_s(-1)^{\phi_s}\) | agrees with D351 |
| Green–Gutperle (3.13)–(3.19), (4.25)–(4.28) | broken and preserved transformations, and the shift \(\Phi-\chi\) | agrees with [D350 FLUX-TREE](../d350/FLUX-TREE.md) |

**Four points to watch.** None changes a result here.

1. The printed SWY (A.6)–(A.7) agree with (A.8)–(A.9) only if \(\epsilon_{1234}=-1\).
2. The matrices \(B_j\) in D349 DESCENT equal SWY's \(\Sigma^a\). Eliminating \(\mu\) gives \(\bar\Sigma^a\). The two differ by a reflection of three axes, and the rows used here are even under it.
3. SWY appendix B puts the picture changer on \(\bar w\) in the text, but the vertex it displays is the one for \(w\).
4. Green–Gutperle (3.13) and (4.28) normalise the same variation differently. So the *absolute* coefficient of \(J\) in the dotted transformation can't be read off that paper. The rows here need only the self-normalised one.

## Is regularity in the retained fields a known theorem?

We found no source that states it for a mixed open sector near \(h=0\). MSV §1 comment 9 expects that different choices are related by a field redefinition, but gives no complete proof. [Sen 1501.00988v2](https://arxiv.org/pdf/1501.00988v2) §§5–6 treats closed theories. [Sen 1609.00459v1](https://arxiv.org/pdf/1609.00459v1) §§3, 5 shows that a projected action obeys the BV equation, and treats closed heterotic and type II theories. [Sen–Zwiebach 2405.19421v2](https://arxiv.org/pdf/2405.19421v2) §5.4 needs a projector that commutes with the total Virasoro and BRST operators. [Sen 2407.06278v2](https://arxiv.org/pdf/2407.06278v2) §2 treats external closed fields only. This is the gap named in [ROWS §6](ROWS.md).

## Earlier work

We found no published calculation of the first relative correction, at order \(\sqrt{g_B}\) or \(g_B\), around a D(−1) for a D3 coupling. INSPIRE and OpenAlex both list four papers citing SWY:

* [2612.31208](https://arxiv.org/abs/2612.31208), 18 December 2026. Its four-photon term (3.21) is \(D^4F^4\). §5.2 says it is not protected by supersymmetry and leaves its modular completion undetermined.
* [2612.27028](https://arxiv.org/abs/2612.27028), 16 December 2026. Protected bulk couplings. It calls \(D^4F^4\) a different sector.
* [2606.06596](https://arxiv.org/abs/2606.06596). Subleading ZZ instantons in minimal superstrings, offered as a first step towards type IIB.
* [2603.29926](https://arxiv.org/abs/2603.29926). A closed tachyon vacuum paper, checked by title only.

The nearest relatives of the algebra are [hep-th/9706059v2](https://arxiv.org/abs/hep-th/9706059v2), where eight supercharges and Spin(5) fix a one-dimensional vector-multiplet metric, and [hep-th/9801183v3](https://arxiv.org/abs/hep-th/9801183v3) §5, on the separation dependence of \(p\)–\((p+4)\) cylinders at leading order in velocity. Neither has D(−1) zero modes, constant flux or an SFT projection.

**Where we looked, 31 December 2026.** arXiv listings and API, INSPIRE citations and titles, OpenAlex, Semantic Scholar, web search, and GitHub repository names. On Zenodo two phrase searches ("D-instanton", and "string field theory" with instanton) returned nothing. Two more were refused by its rate limit. Several papers above were read only in the sections named. This is not a priority claim.
