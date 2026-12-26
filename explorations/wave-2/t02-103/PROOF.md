# What the computation shows, and why

This is a computer calculation with a written argument for what it decides. It is **not** a full written proof, and the README labels it NUMERICAL.

*26 December 2026. Written by one AI agent. A second AI agent read it line by line and rebuilt Part A with its own code ([REFEREE.md](REFEREE.md)). After that, the text on reflection symmetry in the set-up and in Part B changed, and so did the meaning of the counts 8 and 6. The calculations themselves didn't change. No fresh referee has read the new wording. **No specialist has checked this.***

## Set-up

Planar tree amplitudes in four dimensions, coupling g = 1. Particles are exactly those of N=4 super-Yang-Mills, and the two-derivative theory is N=4 super-Yang-Mills. Twelve supercharges carry three of the four labels. Assumed throughout:

- **SU(3) R-symmetry**, which rotates the three kept labels. The published work assumes SU(4) in the same way (arXiv 2601.11705, abstract and introduction).
- **Not reflection symmetry.** An earlier version listed it here, but no script imposes it. Part A holds with or without it. Part B is shown only without it, and is undecided with it.
- **Scalar parity of Z1** = A[z^12 z^13 z^14 z^23 z^34 z^24] (2601.11705 eq. (1.8)): no Levi-Civita term.

Each leg is in a multiplet P (label 4 absent) or M (label 4 present). Four gluons need two functions, both of the form -1/(su) + f:

- neighbours alike, f_adj, any polynomial;
- alternating, f_alt, symmetric in s and u.

At order K, f has degree K (operator Tr D^(2K) F^4). Sixteen supercharges force f_adj = f_alt.

"Label L dropped" means the kept labels are the other three. In Z1 the M legs are then 1,2,3 (L=1), 1,4,6 (L=2), 2,4,5 (L=3) and 3,5,6 (L=4). Reflection maps the problem for L=2 to the one for L=3, so there are three inequivalent cases. That only relabels the problem. It isn't a constraint on each solution.

## Part A: order K = 2

**The unknowns.** One superamplitude is δ^6(Q) times a cubic with four coefficients. With SU(3), its scalar components are fixed sums of six. Each of the six is written as

(three-particle poles, fixed by products of four-point amplitudes) + (any numerators over any compatible set of two-particle poles) + (any polynomial), with and without Levi-Civita factors.

The five-point amplitudes are unknown too: 7 numbers for neighbouring M legs, 9 for separated ones, all found by solving their own poles.

**The equations.** All are necessary.

1. At each two-particle pole the residue is (five-point) x (three-point), in both helicity branches. Every sign is fixed by the two-derivative theory.
2. At any momenta, six numbers built from four coefficients obey two linear relations.
3. When two like legs (both P or both M) become collinear in one chirality, the six components stop fixing the superamplitude. One more relation then holds, with the known residue if the legs are neighbours and zero if they aren't.

Leaving out item 3 lets in fake solutions, and that error gave us a wrong answer at first (LOG entries 8 and 9).

**Why we trust that nothing is missing or extra.** With Levi-Civita terms allowed, the solutions number exactly 5 (four-gluon) + 8 (five-field) + 6 (six-field). The 8 takes equal coefficients for the two helicity types and ignores reflection. Untied there are 16, or 12 with reflection. Tied with reflection there are 6. The 6 six-field terms are for one pattern of tagged legs. All patterns together give 22, or 13 with reflection. A separate count, acting with twelve supercharges on every operator, gives 6 six-field terms at K = 2 and 90 at K = 3. The linear system gives the same 6 and 90. It has no relation on the four-gluon numbers.

**The result.** Remove Levi-Civita terms from Z1. Whichever label is dropped,

adj20 = adj02 = (2/5) a00^2, adj11 = (1/10) a00^2,

where a00 is the F^4 number of f_adj. This is the published sixteen-supercharge result (2601.11705 eq. (1.11)). For the alternating function: L=1 leaves it untouched, L=4 fixes alt20 + alt11 = (1/2) a00^2, and L=2, 3 fix alt20 = (2/5) a00^2 and alt11 = (1/10) a00^2. For L = 2, 3, 4, either a00 = 0 or the F^4 numbers of the two functions agree. If all six-scalar components of the L=2 or L=4 superamplitude are parity-even, everything takes its published value.

**What is missing for a proof.** The linear algebra is exact, but at random momenta modulo a prime. The rational numbers 2/5 and 1/10 come out the same for 2147483647 and 4194301. A relation that held modulo both primes but failed over the rationals would need coefficients divisible by about 9 x 10^15. That's not excluded formally.

## Part B: order K = 6

At linear order the question splits in two. The open string is a theory with sixteen supercharges that obeys the parity condition. Add to it

(linear sixteen-supercharge deformation with four-gluon function f) - 2 x (six-scalar terms with all twelve supercharges acting).

The second part has no poles and doesn't touch four or five gluons. The sum has twelve supercharges. The condition is that the Levi-Civita part of Z1 cancels.

**Result without reflection symmetry, L = 1, 2, 4** (and so 3). At K = 6 it cancels for f = c (stu)^2 = c s^2 u^2 (s+u)^2, any c, and for no other f when only six-scalar terms are added. The solutions are saved in `data/`. The program that checks it evaluates the amplitudes with different code from the program that found it, at fresh momenta. So without reflection symmetry the sixteen-supercharge relations do *not* all survive at this order. The same code gives no free number with sixteen supercharges, which is KNOWN (2601.11705, section 1.1, up to k = 7).

**With reflection symmetry the question is undecided.** The sixteen-supercharge part of each saved solution breaks reflection (`certificate.py` prints this). For L = 1 the mirror image of Z1 sits in the same superamplitude, and there the Levi-Civita term doesn't cancel (`referee/claim2b.py`). Averaging with the mirror image breaks the rule on Z1. When reflection is imposed from the start, the same type of terms leaves 0 of 4 numbers free for L = 1 and L = 4 (`referee/mirror6.py`). L = 2 wasn't run. That isn't a proof that reflection forbids the change, because five-field terms, terms on fields with spin, and different functions for the two helicity orderings were left out.

**An extra condition.** The published method uses the six cyclic images of Z1 and one relation between them. We computed the common factors of the relevant determinants: exactly [14][25][36] and <14><25><36>. So the images obey a second relation when opposite legs are collinear. It has to be imposed separately, or fake solutions appear. We impose it. Relations found without it, including the published ones, still stand, because they need fewer conditions. "Free" directions found without it may not be real.

**Why this is enough at every multiplicity, to first order in c.** To first order, a deformation only has to be invariant in the N=4 theory on shell. All supercharges acting on a gauge-invariant operator at zero momentum is such a deformation. Both pieces above are of this type, assuming the five- and six-field pieces of the sixteen-supercharge part are, which we have not checked separately. Nothing is claimed at order c^2, or at orders above K = 6 with c non-zero.
