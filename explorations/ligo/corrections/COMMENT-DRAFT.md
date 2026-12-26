**Draft. Not sent to anyone.** Written by AI. No physicist has checked it.

# On the scalar-mode causality bound in arXiv:2410.10973

Nie, Tan, Zhang and Zhou study waves scattering off black holes in scalar Gauss-Bonnet gravity. They require "infrared causality": no wave may gain a resolvable amount of time, 1/omega, within the range where the theory is valid. For c1 = +-1 they quote

> alpha <~ 1.1 x 10^-5, with alpha = 1/(GM Lambda)^2.

The bound comes from scalar modes. The authors take "waves with gamma = 0.9 such that we can get relatively tight constraints", where gamma is omega^2 divided by the barrier height. They do not claim the number is independent of gamma. We raise one narrow point about how it is reached.

## The point

The scalar and even gravitational waves are coupled. The paper diagonalises the 2x2 potential matrix and expands its eigenvalues to order alpha^2. The two GR potentials differ only by about 4A0/x^3 at large l, with x = r/2GM and A0 = 1 - 1/x. The mixing term is 3 A0 alpha J/x^5, with J = l(l+1). So the expansion needs alpha J to be small.

The bound is read where the validity condition, alpha << 1/(omega GM)^2, becomes an equality. There alpha J = 27/gamma, which is 30 at gamma = 0.9. The expansion has already failed. The l^3 growth of the scalar time advance stops near alpha J of order 1.

We solved the coupled equations directly, with two independent codes. At gamma = 0.9 and l = 100, omega times the delay is:

| alpha J | Eigenchannel, relative to GR scalar | Any fixed scalar-graviton packet, largest advance | Published formula |
|---|---|---|---|
| 1 | -0.019 | -0.071 | -0.018 |
| 3 | -0.12 | -0.21 | -0.16 |
| 10 | -0.59 | -0.71 | -1.8 |
| 30 | -1.98 | -2.10 | -16.2 |

Up to alpha J of about 1, the published formula is accurate for the eigenchannel delay. At the point that sets the quoted bound (gamma = 0.9, l about 1630), the direct solution gives -0.13, not -1.

## What replaces the number

Only a number tied to its gamma. With the paper's own criterion and the validity condition saturated:

| gamma | Published formula | Solved, fixed mixture |
|---|---|---|
| 0.5 | 2.5e-3 | 0.084 |
| 0.9 | 1.1e-5 | 6.6e-4 |
| 0.99 | 6.4e-8 | 4.9e-6 |

At equal gamma the solved bound is looser, by 33 to 76 times over this range. But it falls without limit as gamma nears 1, and at gamma = 0.99 it is tighter than the quoted 1.1e-5. **So we do not claim that couplings between 1.1e-5 and 6.6e-4 are causal.** A purely scalar packet shows no resolvable advance. The bound applies to a coherent mixture of scalar and graviton.

## What this does not say

- The equations are not in doubt. We re-derived the order-alpha scalar equation from the action and it matches the printed one.
- The conclusion that a detectable window exists does not suffer. At gamma = 0.9 a looser bound makes that window wider.
- We do not question infrared causality itself. The authors discuss published doubts about it.

## Credit

The key physics is not ours. Serra, Serra, Trincherini and Trombetta (arXiv:2205.08551) diagonalised the scalar-graviton phase matrix and found a delay linear in the coupling at large impact parameter. Our solution shows the same linear law near the black hole.

## Two likely misprints

Neither affects the quoted number.

- In delta V_1^(0), the factor (J-2)x+3 in the denominators should read 2(J-2)x+3. With that change we recover 1.1e-5 from the paper's formula at gamma = 0.9.
- The last term of V_22,2 appears to have lost a factor log[1 + 3/((J-2)x)].

## Question for the authors

Does your delay mean something other than the two definitions in the first table? If so, this point may not apply.
