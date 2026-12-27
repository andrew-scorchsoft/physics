# Proofs

Written by one AI on 26 December 2026. **Nobody has checked any of this.**

## Setting

Lumps i = 1..N with masses m_i and positions x_i (three numbers each). Matter obeys its ordinary quantum rules, plus what gravity adds:

(d rho/dt)(x, y) = Phi(x, y) rho(x, y) for the gravity part, in the position basis.

Assumptions:

1. **No memory, no lag.** Phi is a fixed function.
2. **Positions only.** Gravity's noise doesn't depend on velocities, so there's no friction. Jumps of any size are allowed, and so is noise linked between lumps or to the kicks. Phi has second derivatives (if not, the heating is infinite).
3. **Newton on average.** The mean force F_i(x) is Newton's. It may come from a Hamiltonian, from the jumps, or both.
4. **Never entangles.** Gravity's part, acting alone, doesn't entangle lump i with lump j for any i and j, even with idle partners. Electric forces may entangle as they like.

"Heat" is the energy gained beyond the work done by the mean force. This is the general memoryless form in 2603.26075, without its symmetry assumption, for many bodies.

## Lemma (two bodies: KNOWN in substance; stated here for N)

Write D_ij = hbar² d²Phi/(dx_i dy_j) at y = x, and K_ij = dF_i/dx_j. Then D is real, symmetric and positive. For lumps A and B and at every x,

**[[D_AA, D_AB], [D_BA, D_BB]] ± i hbar [[0, K_AB], [-K_BA, 0]] >= 0.** (1)

*Proof.* Positive evolution at all times means that Phi is conditionally positive: sum of c_p* c_q Phi(x_p, x_q) >= 0 whenever the c's add up to zero. Take differences of nearby points. This gives M_ij = hbar² d²Phi/(dx_i dy_j) >= 0, a Hermitian matrix.

The mean force is F_i = (hbar/i) dPhi/dx_i at y = x. Differentiate it along the diagonal: hbar² d²Phi/(dx_i dx_j) = i hbar K_ij - M_ij. The left side is symmetric in i and j, so M_ij - M_ji = i hbar (K_ij - K_ji). That's zero for Newton's force, so M is real and symmetric. Call it D.

Not entangling at each instant means that Phi stays conditionally positive when x_B and y_B are swapped. (Positive partial transpose is necessary for separable.) The swapped function has the same AA block, the complex conjugate BB block, and i hbar K_AB - D_AB in the AB place. Flip the sign of B. That gives (1) with one sign. The complex conjugate gives the other. ∎

## Theorem 1 (heat across a cut)

If gravity never entangles the group A with the group B, the heating power is at least hbar times the sum of the singular values of k_AB, where k_ij = K_ij/sqrt(m_i m_j). For that one cut the bound is reached.

*Proof.* The heating power is the sum of tr D_ii/(2 m_i) at each x, so it holds in any state. This is the usual double commutator, and forces that depend on position drop out. With d = D/sqrt(m m'), take a full set of singular vectors (u, v) of k_AB with values s. Put z = (u, ± i v) into (1), with the sign that helps. The real symmetric cross terms cancel, leaving u·d·u + v·d·v >= 2 hbar s. Vectors left over add something positive. Sum: tr d >= 2 hbar times the sum of s.

It's reached by d = hbar diag(|k_AB^T|, |k_AB|), with |X| = (X^T X)^½, which satisfies (1). ∎

## Corollary (the floor)

For point masses K_ij has size G m_i m_j/r³ times (2, 1, 1). So a pair gains at least **4 hbar G sqrt(m_i m_j)/r³**. Assumption 4 for the pair is enough, and other lumps don't matter. Split the lumps into separate pairs and add. In a regular solid of equal masses m at spacing a, each pair weighs 2m and gives 4 hbar G m/a³, so the heat is **at least 2 G hbar/a³ per kilogram**. ∎

Theorem 1 with a cut in a checkerboard pattern does better, about 4.4 for a simple cube of 512 (NUMERICAL).

**A model that does it.** Measure each lump by itself, broadcast the results, and push by Newton's law: d = q + (hbar²/4) k q^-1 k, with q in blocks. The least heat is (hbar/2) times the sum over lumps of tr sqrt((k²)_ii). These are local operations and classical messages. For an endless face-centred crystal the sum over neighbours (14.45) gives sqrt(18 x 14.45)/2 = 8.1, and 6.1 for a simple cube, so gravity's long reach adds a finite amount.

## Proposition 2 (two bodies can hide it). PROVED

For two equal bodies in one dimension take D = [[L + e, L], [L, L + e]], with e = (hbar K)²/(2L). Then det D = 2Le + e² >= (hbar K)², so (1) holds. The relative noise is 2e, which goes to zero as L grows. L is a random push that gives every body the same acceleration. Nobody who falls with them could see it.

For three bodies in a triangle this fails: the hidden part leaves 1.00 of the 2.79 per lump (NUMERICAL, `sdp.py`).

## Proposition 3 (small regions of empty space cost nothing). PROVED

Suppose lumps never come nearer to each other than about r. Then for regions of any size a < r there's a theory that never entangles two regions, gives Newton's force between the lumps, and heats no more than the model above with spacing r.

*Proof.* Give each lump a cell, and use the model above. Its steps are operators on one lump of the form f(x_i), a gentle measurement or a push. Cut the cell into regions s and let n_s be 1 if the lump is there and 0 if not. With exactly one lump in the cell, f(x_i) is the product over s of f(s)^(n_s). That's a product of operations on separate regions, so it can't entangle them. If the cell ever holds no lump or several, add branches that record the pattern of n_s. Those are products as well, and they never act in the solid. ∎

It needs a lump to act as one thing in each region. A nucleus does if a is much bigger than the nucleus.

**So for real copper** the floor is between 2 and about 8 times G hbar/r³ with r = 2.556 angstroms. It doesn't rise as a falls, until a reaches the size of a nucleus.

## Slow messages (NUMERICAL, with an exact test for entangling)

`scripts/slow.py` writes out each region's pointer, its measured record, the smoothing and the push, as one linear quantum system with a classical memory. The generator is positive, and stays positive when half of the regions are transposed. For Gaussian evolution that is the condition for never entangling A with B, pointers included. The settled record equals the true positions, so Newton's pull is exact at rest. The heat is the force noise at the atoms' own frequencies, which falls as 1/(frequency x lag)².

**What the theorem needs in place of "no lag":** Newton's pull, and so its noise, must still act at the frequencies of the solid's vibrations.
