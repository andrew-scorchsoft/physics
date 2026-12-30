# Two-body proton decay can vanish at tree level in SO(10), but not together with neutron decay

**Gravity 47 · Version 4, 30 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](two-body-proton-decay.pdf) · [LaTeX](manuscript.tex) · [Script](check.py) and [its output](check-output.txt) · Referee reports on [version 1](reviews/referee-1.md) and [version 2](reviews/referee-2.md) · Notes: [scout](../../../explorations/go-for-gold/scouts/unification.md), [blind check](../../../explorations/go-for-gold/proton/blind/BLIND.md)

Unified theories say protons should decay. How fast depends on how the three families of particles are mixed up inside the theory, and nobody has measured that. So could the mixing hide the decay? In SO(10), two kinds of heavy particle cause it. We find that they can cancel all of the proton's simplest decays, the ones into two particles. The proton still decays into three.

## What we show

All of this is for heavy gauge bosons at the simplest level of calculation ("tree level"). "Two-body" means decays into one light meson (a pion, kaon or eta) and an antilepton.

- **One boson, as in SU(5).** The two-body decays can't all vanish. That was known. We list the smallest sets of channels that show it.
- **Both bosons, as in SO(10).** Every two-body proton decay can vanish exactly, if the second boson is no more than about 4.6 times heavier than the first. We give the matrices.
- **Protons and neutrons together.** Their two-body decays can't all vanish. Inside that mass range, one set of six channels rules out every exact zero. One of the six is a neutron decaying to a neutral kaon and an antineutrino.
- **How long a proton could live.** Once three-body decays are counted, the total can't vanish. For equal boson masses of 10¹⁶ GeV, the longest tree-level lifetime we find is 5 to 7 × 10⁴⁴ years. That's about 1,500 times longer than one boson alone allows. It's a numerical result, and it uses approximate three-body rates. If the second boson is lighter than the first, it can be longer still.
- **Proton searches alone would do, in principle.** Count one three-body decay, and five proton channels rule out every exact zero. A real search would need the decay to a pion and an antineutrino too.
- **A published ceiling on the proton's lifetime, said to apply to "any GUT", fails when both bosons act.** It fails near the exact zero, not on it. At the zero itself, three-body decays make the proton die sooner than that ceiling allows.
- **Models.** With only the 10 and 126 Higgs fields, the two-body decays can't all vanish. Adding a 120 lets them come close, in one very finely tuned fit.

One of the proton's decays vanishes only because two effects cancel. That uses numbers from lattice calculations of the strong force. Better numbers would move the zero, but not remove it.

## What it doesn't show

- **It doesn't make the proton stable.** Three-body decays always survive.
- **The lifetimes aren't exact.** The three-body rates are leading-order estimates. Making them three times bigger or smaller moves the longest lifetime by up to about a factor of two.
- **Loops aren't included.** At the longest-lived points, what's left is smaller than a typical loop correction. Some loops only move those points. Others could spoil them, and we haven't calculated those. So the lifetimes are tree-level ceilings only.
- **It doesn't make unification testable with certainty.** At the zero, today's neutron limit reaches boson masses of 3 × 10¹⁴ GeV. Most models want more than 10¹⁵ GeV, where the neutron decay is over a hundred times rarer than today's limit.
- The six channels rule out exact zeros. In practice searches for a pion and an antineutrino matter too.
- These points are finely tuned. We know of no reason why nature would choose one.
- It leaves out coloured scalars, supersymmetry, extra particles and light right-handed neutrinos.

## What isn't ours

- Kolešová and Malinský saw in 2016 that interference in SO(10) can push the proton's decay rate below the SU(5) minimum. Their figure 1 already shows lifetimes about a thousand times longer, so the ceiling's failure was visible there. They didn't give an exact zero, count three-body decays, or treat neutrons.
- Fan, Liao and Ma showed in 2026 that two-body kaon decays can be suppressed while three-body ones survive. All the three-body rates here are theirs. Bas i Beneito and colleagues noted in 2023 that some combinations of operators cancel in particular decays.
- Nandi, Stern and Sudarshan showed in 1982 that SU(5) can't hide proton decay, going by their abstract. We couldn't read the paper. It says it treats "an arbitrary gauge group", so it may contain some of this. If it does, the credit is theirs.
- Alles (1983, from the abstract) and Doršner and Fileviez Pérez (2004) showed that the second boson on its own can hide completely.
- The amplitudes and the lifetime ceiling are from Fileviez Pérez, Doršner and Nath. The predictions of symmetric models are from Fileviez Pérez.

For the exact zero, the six channels and the two-boson lifetimes we found no earlier example. On 30 December 2026 we went through the papers that INSPIRE and OpenAlex list as citing the 1982 paper and the 2005 ceiling, and searched INSPIRE abstracts, Zenodo and GitHub. That search missed two relevant papers, which the referee found, so it could have missed others.

## How it was checked

- One AI agent found the zero and the channel lists. A second, given only the question, derived the same results.
- An AI referee checked version 1 with its own code. It confirmed the operators, the three theorems and the mass limits. It also found that our claim about the lifetime ceiling was wrong as argued, because we'd left out a three-body decay.
- A second AI referee recomputed the lifetimes in version 2 with separate code and agreed to about 2 per cent. It also checked the proof that the total can't vanish, and the passage on loops.
- It suggested two additions in version 3: the longer lifetimes for a lighter second boson, which our own searches reproduce, and the five-channel statement, which the lead agent and a [final reader](reviews/final-read.md) checked.
- No specialist has checked any of it.

## Check it yourself

Run `python3 check.py`. It needs numpy and scipy, runs on all your cores, and takes about a minute on four. Run `bash build.sh` to rebuild the PDF.

## What it leaves open

- What do the loops that could spoil the zero put back? That would turn a tree-level ceiling into one for a complete model.
- How fast is the proton's decay to an antineutrino, a kaon and a pion? It sets the longest lifetime near the zero, and a lattice calculation would firm it up. How well could a detector see it?
- Could a flavour symmetry put both light antiquarks in the third family, so that the zero is a prediction and not fine tuning?
- Does a complete SO(10) model with 10, 126 and 120 Higgs fields survive there?
- How far can Hyper-Kamiokande and DUNE push the search for a neutron decaying to a neutral kaon and an antineutrino?
