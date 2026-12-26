# What was already known

Searched on 26 December 2026: arXiv, Zenodo, OpenAlex, Crossref, scans on ADS, and the web. GitHub was only searched briefly.

| Our statement | Already out there? | Closest work we opened |
| --- | --- | --- |
| **Theorem 1.** Stable clouds have GM/(R s²) < 2.4345 | We found no earlier proof. It's the weak-gravity end of a published conjecture | Urbano and Veermäe ([1810.07137](https://arxiv.org/abs/1810.07137), Eqs. 20 to 22) say the stiffest matter gives the most compact stars for any cap, and that a rigorous proof is missing |
| **Theorem 2, first part.** Any cloud has GM/(R s²) ≤ 2.5176 | **Yes, in substance** | Cabrera Iglesias ([Zenodo 23740962](https://zenodo.org/records/23740962), 28 October 2026, Theorem 1). It covers relativistic stars with smooth matter and any cap, and compares with the isothermal curve at equal m/r, as our Lemma 1 does. It leaves out density jumps and says nothing about stability |
| **Theorem 2, second part.** The Bonnor-Ebert mass is the largest | It follows quickly from Cabrera Iglesias's curve. Special cases are older | McKee and Holliman ([astro-ph/9903213](https://arxiv.org/abs/astro-ph/9903213), Sec. 5.4.2) and Curry and McKee ([astro-ph/9908071](https://arxiv.org/abs/astro-ph/9908071), Secs. 1 and 4.4) have it for some families |
| **The method** | The parts are known. We didn't find them used together here | Eggleton and Cannon (1991, ApJ 383, 757) compare stars in the same kind of variables. Yukie Maeda ([Zenodo 25660854](https://zenodo.org/records/25660854)) has the closest match. Their relativistic proof, for sound up to light speed, uses a mode equation free of the sound speed, a comparison with the stiffest star in the same state, and a fitted correction near the centre. Theorem 3 in [STRONGER.md](STRONGER.md) is the weak-gravity counterpart of that approach |

Bonnor (1956) and Ebert (1955) found the critical isothermal cloud. We didn't find a comparison with other kinds of matter there, but we read Bonnor only by keyword and couldn't read Ebert's 1955 paper.

**Where a match could be hiding:** the maths literature on the Gelfand problem, which writes the same clouds as `-Laplacian(h) = F(h)` with `F' >= F`. We ran only two searches there. We couldn't open the books by Chandrasekhar and Horedt.

## Second search, on the final result

Also 26 December 2026, by a different agent: about 30 Zenodo queries, about 30 arXiv queries, the papers that cite Urbano and Veermäe, GitHub and the web.

**It found no earlier proof of Theorem 1, and nobody stating it for gas clouds.** It's the weak-gravity limit of the Urbano-Veermäe conjecture, though they don't discuss that limit in the parts we read.

- [Lombardi and Bertin](https://arxiv.org/abs/astro-ph/0106336) extend Bonnor's condition to clouds of any shape, but only for gas at one temperature.
- [McKee and Holliman](https://arxiv.org/abs/astro-ph/9903213), Sec. 5.4.2, is the nearest relative of Theorem 3. It lets the response differ from the static slope, but limits a different quantity, for one family, using numerical solutions.
- [Lin, Wang and Zhu](https://arxiv.org/abs/2609.14250) have a stability theory for layered stars that resist convection. It has no limit of this kind.
- [Villegas](https://arxiv.org/abs/0906.1443) has estimates for stable solutions of the Gelfand type, with unspecified constants. "Stable" means something else there: the turning point sits at GM/(R s²) = 2.0, not 2.4345.

The maths literature is still the thinnest part of the search. Not opened: Ebert (1955), Bandle's papers, Dupaigne's book, and the books by Chandrasekhar and Horedt.
