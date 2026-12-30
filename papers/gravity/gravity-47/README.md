# Proton decay can hide in SO(10), but neutron decay can't hide with it

**Gravity 47 · Version 1, 30 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](proton-decay-can-hide.pdf) · [LaTeX](manuscript.tex) · [Script](check.py) and [its output](check-output.txt) · Notes: [scout](../../../explorations/go-for-gold/scouts/unification.md), [blind check](../../../explorations/go-for-gold/proton/blind/BLIND.md)

Unified theories say protons should decay. How fast depends on how the three families of particles are mixed up inside the theory, and nobody has measured that. So could the mixing hide the decay completely? In SO(10), where two kinds of heavy particle cause it, we find that it can for the proton's main decays. It can't for protons and neutrons together.

## What we show

All of this is for heavy gauge bosons at the simplest level of calculation ("tree level"), for decays into one light meson (a pion, kaon or eta) and an antilepton.

- **One boson, as in SU(5).** The decays can't all vanish. That was known. We list the smallest sets of searches that leave no hiding place.
- **Both bosons, as in SO(10).** Every one of these proton decays can vanish exactly, if the second boson is no more than about 4.6 times heavier than the first. We give the matrices.
- **A published ceiling on the proton's lifetime, said to apply to "any GUT", fails in that case.** It still stands for the SU(5) boson alone.
- **Protons and neutrons can't hide together.** Inside that mass range, one set of six searches is needed to close every exact hiding place. One of the six is a neutron decaying to a neutral kaon and an antineutrino.
- **Models.** With only the 10 and 126 Higgs fields, the proton can't hide. Adding a 120 lets it come close, in one very finely tuned fit.

One of the proton's decays vanishes only because two effects cancel. That uses numbers from lattice calculations of the strong force. Better numbers would move the hiding place, but not remove it.

## What it doesn't show

- **It doesn't make the proton stable.** Rarer decays survive, and quantum loops should bring back a little of the rest. We only estimated those.
- **It doesn't make unification testable with certainty.** At the hiding place, today's neutron limit reaches boson masses of 3 × 10¹⁴ GeV. Most models want more than 10¹⁵ GeV, where the neutron decay is over a hundred times rarer than today's limit.
- The hiding places are finely tuned. We know of no reason why nature would choose one.
- It leaves out coloured scalars, supersymmetry, extra particles and light right-handed neutrinos.

## What isn't ours

- Nandi, Stern and Sudarshan showed in 1982 that SU(5) can't hide proton decay, going by their abstract. We couldn't read the paper. It says it treats "an arbitrary gauge group", so it may contain some of this. If it does, the credit is theirs.
- Alles (1983, from the abstract) and Doršner and Fileviez Pérez (2004) showed that the second boson on its own can hide completely.
- Kolešová and Malinský saw in 2016 that interference in SO(10) can push the proton's decay rate below the SU(5) minimum. They didn't give an exact zero, or treat neutrons.
- The amplitudes and the lifetime ceiling are from Fileviez Pérez, Doršner and Nath. The predictions of symmetric models are from Fileviez Pérez.

For the exact zero and the six searches we found no earlier example. On 30 December 2026 we went through the papers that INSPIRE and OpenAlex list as citing the 1982 paper and the 2005 ceiling, and searched INSPIRE abstracts, Zenodo and GitHub.

## How it was checked

- One AI agent found the zero and the channel lists. A second, given only the question, derived the same results.
- The agent that wrote the paper redid the proofs and recomputed every number with one script. It knew the answers, so that isn't an independent check.
- Nobody has refereed the paper itself. No specialist has checked any of it.

## Check it yourself

Run `python3 check.py`. It needs numpy and scipy, and takes about a minute. Run `bash build.sh` to rebuild the PDF.

## What it leaves open

- How much decay do quantum loops put back at the hiding place? That would give a lifetime ceiling that does hold.
- How fast is the proton's decay to a heavier "vector" kaon and an antineutrino? A lattice calculation would show how well proton searches alone can cover the gap.
- Could a flavour symmetry put both light antiquarks in the third family, so that the hiding place is a prediction and not fine tuning?
- Does a complete SO(10) model with 10, 126 and 120 Higgs fields survive there?
- How far can Hyper-Kamiokande and DUNE push the search for a neutron decaying to a neutral kaon and an antineutrino?
