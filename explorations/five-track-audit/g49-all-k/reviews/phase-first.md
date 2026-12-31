<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# agentP report: physical action (A) and common basis (B)
Blind derivation: derivation.md (written 22:36 UTC, before opening the audit). Phase 2 run on pinned copy.

Invariants (component form, F in derivation.md): I1=c1c2/c3^2 (adjoint only), I2=c1 m/(n1n2) (adjoint vs mixed), kappa=relative sign of i etabar[a,a] and W in my colour order.
Audit's (ell,q) correspond: ell=1 <-> I1=-C ; q=1 <-> I2=+2C at kappa=-1.

| # | Claim | Verdict | Severity | Witness |
|---|---|---|---|---|
|1| literal (4.11) is the reduction of (4.9) up to rephasing | FAIL | critical | I2 literal = 2iC, needs real +-2C, independent of every raising convention. I1 literal = +C with s=t raising (Billo), -C with s=-t |
|2| literal (4.11) SUSY for some sign flip | FAIL | critical | t2/t3/t11: 0 SUSY; 8 for adjoint chi-vertices x(-i) |
|3| audit's covariant pencil (README) is the unique-SUSY one | PASS | - | t12: 8; C10->-C10: 0; transverse flip: 0; (2.26) mixed order: 8 |
|4| lower-time contraction + A.1 as Lorentzian product => sigma^4=-1, reconciles (3.11),(A.6) | PASS | moderate | cov.py, act.py (six 4i components flip otherwise) |
|5| Wick/orientation/Majorana data select the relative sign | FAIL as selection, PASS as "one explicit choice" | major wording | mut.py: C10->-C10 passes every Clifford, C, MW, chirality, (3.11) assertion in wick.py, yet flips q. The sign is read from printed (A.10) |
|6| published mixed disks fix the phase | OPEN from published text; closed conditionally by crossing | major | mubar w lam needs S^{ad}Th^A x twist-spin OPE and adjoint S_A S_B OPE, neither printed |
|7| worldsheet crossing fixes I2=+2C and, as control, I1=-C | PASS (mine, not refereed) | new | crossing.py, tree.py |
|8| SUSY restricted equivalence | PASS where tested | - | independent solver; all ratios in F_17*, F_41* (a=0 sector) only r=-i; adjoint F_17* only r=-1 |
|9| DHKM supports fermion phases, not full normalised action | PASS | - | run/dhkm_coefficients.out; gauge multiplier 4 is inserted by hand |
|10| (4.19) exponent sign | paper wrong, harmless | minor | exp(-2kC J^2); (4.20) unchanged |

Tautological/shared: mixed_dotted_check.py only multiplies printed coefficients; wick.py and wick_disk_check.py repeat one construction with same (A.10) input; wick.py end block uses certificate entries; susy_scope.py reuses rank.py/allphases.py; bridge.py uses source_matrix.py + certificate target. None evaluates a disk.
Inputs still assumed: exp(+disk)=exp(-S); positive kinetic (2.8),(2.16) with same h; k_chi=8Ch,k_a=2h,k_w=h; colour reading of notebook (w_i carries column index) - other reading gives 0 SUSY (kappa); D contour imaginary; absolute external disks not checked.
Colour: "(W^c)_i^j=wbar^j tau w_i" does not say which index is the row.
Billo cubic action, read with its own stated raising rule (s=t=+1), has I1=+ sign too (hand calculation only).
Not run: full check.py/g49-finite-fi suite, susy_scope.py, normalisation.py, notebook, k>2.

Commands: cd agentP; ../venv/bin/python act.py | cov.py | t1.py | t11.py | t12.py | crossing.py | tree.py | mut.py <pin>/.../wick.py ; PRIME=17 (41) ../venv/bin/python t8.py ; PRIME=17 ../venv/bin/python t9.py
