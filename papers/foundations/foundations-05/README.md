# How precisely must one count to see a Bell violation?

Andrew Ward · 27 December 2026 · AI-assisted draft, no external specialist review

[Paper](counter.pdf) · [LaTeX](counter.tex) · [Proofs, numerical checks and sources](../../../explorations/bell-settings/counts/)

One laboratory receives only a noisy count across independent Bell pairs. Its partner may measure all its qubits jointly. The fourth root of the pair count sets the order of the tolerable error, measured in counts. The paper includes a circuit for the witness and a separate limitation for independent measurements on disjoint blocks.

Run `./build.sh` with a populated Tectonic cache or a local pdfLaTeX installation with the packages listed in the source. The numerical examples are synthetic.

## What remains open

How large can a fixed multiple of the fourth root be before every violation disappears? For two binned settings it lies [between 0.288 and 0.55](../../../explorations/bell-settings/observers/CRITICAL.md), but the exact value is open. [Foundations 06](../foundations-06/) has since shown that a fixed fraction of the qubits must be measured together.
