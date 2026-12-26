# Dead ends for T17-01

- **The claim as first written.** It didn't say what happens to other unpaired particles. Counting only spin 1/2, it's FALSE: SO(7,15) gives 3 and SO(3,19) gives 5. Don't restate it without the "nothing else unpaired" condition.
- **"Only SO(10) works" as a new result.** The no-gravity version looked like a way to settle a question Fonseca left open in 2015. Agrawal, Nee and Reig published the same argument on 18 November 2026. KNOWN.
- **Factorising Laurent polynomials to pin down the embedding.** Works, but it needs care with weights that are multiples of others. Counting degrees and then factorising into linear forms is shorter and safer.
- **An invariant-theory proof for E6.** It works (degree-five invariant against degree seven), but it isn't needed. The algebra doesn't fit inside E6 at all.
- **"The unpaired part never repeats, for any subgroup."** FALSE for finite groups: on the centre of Spin(14) the common factor is 64. True for connected groups.
- **"Each irreducible multiplet has N = ±1" for matter made of several multiplets.** Not true in general when only the Standard Model or SU(5) is unbroken. It holds for a multiplet that is clean on its own. Any exception needs a multiplet with more than 10^32 components, so don't go looking for a small one (PROOF.md, under Corollary 3).
- **Reading the scan's -2 for so(18) as two families.** The other handedness has the same sign, so the true net number is zero.
- **Hiding the mirrors with a force that grows strong by itself.** Fails for one half-spinor of SO(18) or larger in four dimensions, not counting gravity's four (PROOF.md, section 8). A force that is already strong when SO(8) breaks is a different matter, but Wilczek and Zee found it breaks the electroweak force at about 10^10 GeV.
- **Rescuing that force by making some fermions heavy first.** We used to list this as a way out. It isn't one for SO(18): even with every removable fermion gone, no force that leaves families is asymptotically free. For SO(22) and SO(26) a computer check of simple forces found no exception. For larger groups it's untested.
- **Extending "no three families in one multiplet" to all simple groups (T17-03).** FALSE. SL-type groups do it easily: the 231 of SL(22,C), or the fundamental of SL(192,R).
