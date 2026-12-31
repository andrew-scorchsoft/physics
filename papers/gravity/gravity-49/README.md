# Counting D-instantons on a D3-brane

**Gravity 49 · Version 4, 30 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](counting-d-instantons-on-a-d3-brane.pdf) · [LaTeX](manuscript.tex) · [Notes, second derivation and code](../../../explorations/go-for-gold/dinstantons) · [Referee report on version 1](reviews/referee-1.md) · [Final read of version 2](reviews/final-read.md)

String theory says that forces between light on a D3-brane get tiny corrections from D-instantons, events at a single point in space and time. In 2000 Green and Gutperle used S-duality, a symmetry between strong and weak coupling, to guess the size of the correction from k instantons together: the sum of 1/d over the divisors d of k. In February 2026 Scheinpflug, Wang and Yin calculated it directly ([2602.21281](https://arxiv.org/abs/2602.21281)). Their answer matches for one instanton. For more, they report p(k)/k, where p(k) counts the partitions of k, and conclude that the formula is ruled out.

> **Follow-up, 31 December 2026.** A [later note](../../../explorations/five-track-audit/g49-all-k/README.md) gives a written proof of the integral for every k and an argument for the couplings string theory needs. The paper below hasn’t been changed.

We find two points worth checking before excluding the proposal. The power of k can be checked independently of what the regulator does.

## What we show

- **One power of k.** The centre of mass has 4 bosonic and 8 fermionic directions on the brane. That gives k^(−5/2), where the paper has k^(−7/2). The other power is right in empty space, with 10 and 16. We also answer the natural objection, that other modes might have been rescaled too.
- **The limit at k = 2.** Taking the mass to zero first gives 2. Scaling the two rotations and the mass together in the ratio 2 to 5 to 3 gives 7/5. On the resolved space the bulk integral is exactly 3/2. A finite-radius calculation shows how a further 1/2 can come from large distances. This does not settle the undeformed matrix integral.
- **All k.** Removing the translational factor from the logarithm of the equivariant series gives the divisor sum. The physical interpretation needs a separate argument. We also propose a geometric route using a compact space.
- **The matrix integral at k = 2.** The original four runs gave 1.492 ± 0.017. Other runs shared the integrand and showed more scatter than the quoted errors suggested. A separate NumPy implementation gave 1.403 and 1.567 for two batches (1.499 pooled), and 1.478 with the photon insertions on the same paths. These estimates favour 3/2 over 2. Neither implementation controls the tails.
- **A check at three.** The referee integrated the curvature of the exact space of three instantons. It gave 1.348 ± 0.02, judging by the scatter between three runs. We predict 4/3, and p(k) is 3.
- **A related coupling.** The protected R² coupling has the divisor sum. The comparison assumes that the same integral enters and that no other contributions change the leading order.

The single-instanton result stands. If the assumptions in sections 2–4 hold for every k, the leading coefficients agree with Green and Gutperle and exclude adding a finite combination of Hecke–Maass cusp forms.

## What isn't ours

- **The key fact.** Dorey, Hollowood and Khoze found in 2001 that the bulk integral is the divisor sum and the full Euler number is p(k) ([hep-th/0105090](https://arxiv.org/abs/hep-th/0105090), [hep-th/0011247](https://arxiv.org/abs/hep-th/0011247)). One of their routes assumed Green and Gutperle's formula. The other used a count of bound states. In 1999 Bachas, Bain and Green had already linked the divisor sum to the same bulk integral, for the R² coupling ([hep-th/9903210](https://arxiv.org/abs/hep-th/9903210)).
- **The set-up, the k = 1 result and its normalisation** are Scheinpflug, Wang and Yin's. They stand, and we rely on them.
- **The logarithm and the D3 connection** already appear in [Bruzzo, Fucito, Morales and Tanzini](https://arxiv.org/abs/hep-th/0211108), §§3.3–3.4. Carlsson and Okounkov give the general equivariant identity.

For the comparison with 2602.21281 we found no earlier example, searching on 30 December 2026. [PRIOR-WORK.md](../../../explorations/go-for-gold/dinstantons/PRIOR-WORK.md) has the details and the gaps.

## How it was checked

- A second agent was given the question and the papers, not our answer, and got the same result. Its brief did tell it to watch for separated clusters, the order of limits and cluster factorisation, so it wasn't fully blind.
- The lead agent checked the formula for all k up to k = 8 in a different way.
- A referee, another agent, was told to defend p(k)/k and couldn't. It checked the exact formula for where the 1/2 goes, the argument from the compact space and the cusp-form argument, and found them right. The lead agent checked its point about the R² coupling. A final reader then read version 2 in full and asked for six changes of wording, made here.
- Claude agents produced versions 1–3. OpenAI Codex revised version 4. The [audit](reviews/audit-v4/) includes the code, samples, numerical checks and which inputs the two implementations share. A fresh agent rechecked the two SWY equations from the paper. No specialist has reviewed the work.

## What it doesn't show

- For two or more instantons, the step from the matrix integral to the curvature integral is argued, not proved. For three or more, so is the last step for the exact metric. Our Monte Carlo of the matrix integral for three was too noisy to test it.
- It doesn't prove Green and Gutperle's full function. It only compares the first term for each k.
- Whether the discrepancy changes the physical four-photon amplitude depends on how the regulator is removed and on the source reduction.

## Check it yourself

- `python3 check.py` needs sympy and takes a few seconds. It recomputes the exact statements and pools the saved Monte Carlo runs. Its output is in [check-output.txt](check-output.txt).
- `python3 quick_mc.py` needs torch and numpy, and takes two or three minutes. It runs a small fresh Monte Carlo for two instantons. Its output is in [quick-mc-output.txt](quick-mc-output.txt).
- `bash build.sh` rebuilds the PDF. It needs LaTeX.

## What it leaves open

- Does the first string-coupling correction around one D-instanton vanish? The formula says it should.
- Is there a hidden reason for agreement beyond leading order?
- Can someone prove those argued steps?
