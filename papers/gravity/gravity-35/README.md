# The energy cost of a field receiver

**Gravity 35 · Research draft · 28 December 2026**

[Read the PDF](energy-cost-of-a-field-receiver.pdf) · [LaTeX source](manuscript.tex) · [Literature comparison](SEARCH.md) · [Manuscript review and checksum](REFEREE.md)

An incoming pair can carry a qubit through an increasingly weak interaction if the pair moves fast enough. The question is how fast, when a separate run on empty space has to stay within a fixed energy budget.

The model uses finitely many massive scalar fields in three spatial dimensions. A local quadratic interaction acts within fixed spacetime support, with bounded coefficients and a sharp momentum cutoff Λ on the dynamics. The budget counts the original free energy of all fields throughout a vacuum run. We measure momenta in units of the smallest mass.

* Sections 2–4 prove that a fixed nonzero coupling costs at least a logarithm in integrated free energy even on prepared inputs. Cutoff-dependent controls obey a bound on the change in fixed output modes, without derivative bounds.
* Sections 5–6 show what remains of a qubit encoded in vacuum and a pair in a fixed momentum band. A measurement followed by preparation can match the small improvement over guessing.
* Sections 7–9 identify the threshold. With maximum incoming momentum b the best improvement has order min(1, b²/log Λ) when the pair and probe can be chosen. At a sufficiently large constant times √log Λ there are moving packets that transfer coherently with vanishing error. For true Lorentz boosts the fixed packet and apparatus can be chosen to meet each prescribed accuracy. That last statement allows different designs at different accuracies.

The incoming pair pays a growing energy cost. Sharp compression also introduces spatial tails. We have not priced a fully causal detector, established a steady emission rate or measured a property of gravity.

## Research trail

* [Fixed interactions and rapid switching](../../../explorations/joining-up/d117/README.md)
* [Fine spatial structure and the fixed-band error](../../../explorations/joining-up/d141/README.md)
* [Moving packets and boosts](../../../explorations/joining-up/d144/README.md)
* [Separate test of nonlinear detector currents](../../../explorations/joining-up/d148/README.md)

Run `./build.sh` with pdfLaTeX and the packages listed in [style.tex](style.tex). The manuscript includes its own bibliography. All derivations and reviews are AI-assisted. No external specialist has checked the paper.

## Open questions

[Gravity 38](../gravity-38/) has since shown that the threshold persists with a smooth regulator, and that one fixed packet and laboratory can reach any set tolerance if the cutoff limit is taken first. Can both limits be taken together? What changes when control hardware and transport enter the energy budget?
