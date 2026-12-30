# Counting D-instantons on a D3-brane

**Gravity 49 · Version 3, 30 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](counting-d-instantons-on-a-d3-brane.pdf) · [LaTeX](manuscript.tex) · [Notes, second derivation and code](../../../explorations/go-for-gold/dinstantons) · [Referee report on version 1](reviews/referee-1.md) · [Final read of version 2](reviews/final-read.md)

String theory says that forces between light on a D3-brane get tiny corrections from D-instantons, events at a single point in space and time. In 2000 Green and Gutperle used S-duality, a symmetry between strong and weak coupling, to guess the size of the correction from k instantons together: the sum of 1/d over the divisors d of k. In February 2026 Scheinpflug, Wang and Yin calculated it directly ([2602.21281](https://arxiv.org/abs/2602.21281)). Their answer matches for one instanton. For more, they report p(k)/k, where p(k) counts the partitions of k, and conclude that the formula is ruled out.

We follow their calculation and get the divisor sum. So it supports the formula.

## What we show

- **One power of k.** The centre of mass has 4 bosonic and 8 fermionic directions on the brane. That gives k^(−5/2), where the paper has k^(−7/2). The other power is right in empty space, with 10 and 16. We also answer the natural objection, that other modes might have been rescaled too.
- **What p(k) counts.** It's the value of a regulated integral that still includes instantons far apart. For two instantons the regulated answer is 2 and the real one is 3/2. We give an exact formula that shows the extra 1/2 moving off to infinity as the regulator is removed.
- **All k.** The connected part is the divisor sum for every value of the regulator (known mathematics). We also get it without a regulator, from the Euler number of a compact space.
- **A direct check.** A Monte Carlo of the original 44-dimensional integral for two instantons, with no regulator, gave 1.492 ± 0.017. A rewritten sampler gave 1.52 ± 0.04 over nine short runs. Single runs scatter by more than their quoted errors, and one came out at 1.31. A referee's seven new runs gave 1.55 ± 0.03. The value 2 is excluded. All of these runs share one code for the integrand, so they don't test it separately.
- **A check at three.** The referee integrated the curvature of the exact space of three instantons. It gave 1.348 ± 0.02, judging by the scatter between three runs. We predict 4/3, and p(k) is 3.
- **A related coupling points the same way.** The R² coupling on the same brane is protected by supersymmetry. Counting powers of k, it depends on the same integral, and it's known to have the divisor sum.

So string field theory agrees with S-duality at leading order, in a coupling with no known protection. That's exact for one instanton. For two it rests on a standard argument and a numerical check, and for three or more on further argued steps. If it holds for every k, it also rules out adding any finite sum of cusp forms to the formula.

## What isn't ours

- **The key fact.** Dorey, Hollowood and Khoze found in 2001 that the bulk integral is the divisor sum and the full Euler number is p(k) ([hep-th/0105090](https://arxiv.org/abs/hep-th/0105090), [hep-th/0011247](https://arxiv.org/abs/hep-th/0011247)). One of their routes assumed Green and Gutperle's formula. The other used a count of bound states. In 1999 Bachas, Bain and Green had already linked the divisor sum to the same bulk integral, for the R² coupling ([hep-th/9903210](https://arxiv.org/abs/hep-th/9903210)).
- **The set-up, the k = 1 result and its normalisation** are Scheinpflug, Wang and Yin's. They stand, and we rely on them.
- The formula for all k and any regulator is Carlsson and Okounkov's.

For the comparison with 2602.21281 we found no earlier example, searching on 30 December 2026. [PRIOR-WORK.md](../../../explorations/go-for-gold/dinstantons/PRIOR-WORK.md) has the details and the gaps.

## How it was checked

- A second agent was given the question and the papers, not our answer, and got the same result. Its brief did tell it to watch for separated clusters, the order of limits and cluster factorisation, so it wasn't fully blind.
- The lead agent checked the formula for all k up to k = 8 in a different way.
- A referee, another agent, was told to defend p(k)/k and couldn't. It checked the exact formula for where the 1/2 goes, the argument from the compact space and the cusp-form argument, and found them right. The lead agent checked its point about the R² coupling. A final reader then read version 2 in full and asked for six changes of wording, made here.
- All of these agents are the same AI, so they may share blind spots. No specialist has checked any of it.

## What it doesn't show

- For two or more instantons, the step from the matrix integral to the curvature integral is argued, not proved. For three or more, so is the last step for the exact metric. Our Monte Carlo of the matrix integral for three was too noisy to test it.
- It doesn't prove Green and Gutperle's full function. It only compares the first term for each k.
- It isn't a breakthrough. It corrects one conclusion about one coupling.

## Check it yourself

- `python3 check.py` needs sympy and takes a few seconds. It recomputes the exact statements and pools the saved Monte Carlo runs. Its output is in [check-output.txt](check-output.txt).
- `python3 quick_mc.py` needs torch and numpy, and takes two or three minutes. It runs a small fresh Monte Carlo for two instantons. Its output is in [quick-mc-output.txt](quick-mc-output.txt).
- `bash build.sh` rebuilds the PDF. It needs LaTeX.

## What it leaves open

- Does the first string-coupling correction around one D-instanton vanish? The formula says it should.
- Is there a hidden reason for agreement beyond leading order?
- Can someone prove those argued steps?
