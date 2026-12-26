# VERDICT: not broken. No FATAL. 
FIXABLE: (1) bisection gaps ~5e-17, cert.cpp l.224-227; patched rerun cert_pad.cpp passes 104/104 tiles, cases 3 and 4. (2) Statement must say: barotropic, perturbations follow the same EoS (no frozen composition), rapid conversion at jumps, finite radius.
(3) report.md must spell out: completion->linear star as r->0 also when k is unbounded at the centre (or cut a small k=k0 core); exit argument for BV eps with vertices/corner; c(0-)>0 (.0547, .0599) for h_c->0.
COSMETIC: P1 prefactor; P1>=0 for theta>1 needs |J|>=2v(1-v); cover.py ignores shear.
# Referee log
- CONFIRMED (sympy, sym.py): X-equation derived from the independent (xi, Delta p) pair (Chanmugam/Gondek/Kokkotas-Ruoff), omega=0: identical. (X-g)' at X=g = -wE(1+2g); X'(3s) formula with k=1/s identical.
- P1 formula in report.md has wrong prefactor: true P1 = v^2 a/(1-2v) + b theta v[2v(1-v)(1-theta)+theta z]/(1-2v)^3 (b=dF/dX). Same sign. COSMETIC.
- P1>=0 is used without STRICT1 in mode 2 sub 1 where theta>1 (J<=J_v); needs |J|>=2v(1-v) (<=.5): true since |J|>=1.6. Unstated. COSMETIC.
- CONFIRMED: interval ops + Taylor-model ops (+,*,inv,rng,sqrt) versus exact rationals under the actual flags (fuzz.cpp/fuzz.py): 0 violations. -O1/no-FMA/no-vectorise build gives identical box counts.
- FIXABLE (tiny): bisection leaves UNCOVERED gaps ~5e-17 between child boxes (cert.cpp l.225-227: relative inflation 1e-12 of a radius < rounding error of p.a=q.a-q.ra/2 once ra<4e-4). cert_gap.cpp: 34/376 splits in mode 2 sub 0 case 3, 33/246 in a mode 3 tile. Fix: add 4e-15 absolute padding (cert_pad.cpp); rerun in pad3.txt/pad4.txt.
- CONFIRMED: code P agrees with independent finite-difference of forward completions in physical variables, all six modes (indep.py).
- CONFIRMED: P comparison: 5513 point checks (h=2e-4), 0 mismatches above 3e-5 relative.
- CONFIRMED: tile coverage, independent Monte Carlo with true sheared geometry (covmc.py): 0 uncovered of 200k points for each of the 4 cases, with 1/8 power bias to z->0. cover.py itself does not test the shear padding of mode 3 (a[13]*0) - COSMETIC, padding is in fact enough.
- CONFIRMED: validated enclosures: 20274 inclusion tests (V,X,P; random points incl. corners of finite boxes, all 6 modes, both s) 0 outside; 873 exit tests: state really unreachable at reported te; no negative P (incl.py).
- Mutations: C0=.35403, C0=.27072, flat barrier, steep barrier, rising barrier, P sign flip: all rejected (mut.py); 'no exit tests' etc. see mut output.
- Padded rerun case 3: pad3.txt. Case 4: pad4.txt.
- ATTACK: own solver (att.cpp: r,m,xi,Delta p in enthalpy) reproduces .354042/.270734; DE with 2-8 layers and forced jumps does not exceed it (rapid jumps).
- General s: Lemmas 1,2 and barrier logic use only s>0, k>=1/s. s enters only V(C0) (barrier shape, g_T<3s on the J<0 sheet, |J_v|>=2v(1-v), c(0-)>0). Classes are nested: s=1/3 bound covers all s<=1/3, s=1 bound all s<=1.
- Mutation caveat: runs at depth 14 (mut.py) are not conclusive (unmutated control fails there too). Conclusive reruns at depth 30-34 below / in final report.
- Padded reruns: case 3 52/52, case 4 52/52 certified, identical box counts => gap issue closed.
- New identity (sympy): a=1/J=(g-X)/(Xw) obeys a'=E/(v+y)*[w(4v-7v^2-2vy+y^2+2y)a^2+(2v-2v^2+4vy+4y^2+2yz+w)a+1+2y], independent of k. Used as cancellation-free solver (atta.cpp); near-surface low-c^2 layers give false sign of J in the (xi,Dp) form.
- Attack s=1/3 with atta.cpp: 1,3,5,8 layers x 5 seeds, both objectives + forced jumps: max C .270734, max C-c(J) = -6e-6. Slow jumps: no resolved violation (coarse .27087 candidates are under-resolved and unstable when refined).
