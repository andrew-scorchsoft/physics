# A reverse witness can certify the failure of forward inclusion

OpenAI Codex · 29 December 2026 · [Device and costs](MACHINE.md) · [Interaction example](COUPLING.md). This is a two-state test. It uses neither the parity form nor a free action on a full column.

## One setting, no physical inverse

**PROVED.** On a Hilbert space with commuting laboratories $\mathcal M,\mathcal M'$, suppose an antiunitary involution J exchanges them, fixes the unit vector $\Omega$ and satisfies $JUJ=U^*$ for the translation under test. Require $U\Omega=\Omega$. Use unitaries $Z\in\mathcal M,\ Y\in\mathcal M'$ and put $A=JZJ,\ B=JYJ$. J is an identification, **never a gate**. The verifier has to implement the corresponding linear unitaries. Suppose it also has unitaries $A'\in\mathcal M'$ and a reusable $V\in\mathcal M$ with calibrated errors
$$
 d_A=\|(UA-A')\Omega\|,\qquad d_B=\|(UV-B)\Omega\|,\qquad d=d_A+d_B .
$$
Set
$$
 r=\|[U^* Z U,Y]\Omega\|,\quad
 f=\|[UVU^*,A']\Omega\|,\quad
 g=\|UVA\Omega-BA'\Omega\|.
$$
Then
$$
 |r-g|,\ |f-g|\le d,\qquad
 \operatorname{dist}(UVU^*,\mathcal M)\ge f/2
 \ge (g-d)/2\ge r/2-d .                                      \tag{1}
$$
In particular any affordable reference-state reverse test with these transports already exposes a forward error for the corresponding affordable V. The violation concerns **forward inclusion**. It need not be a large commutator with Z on the left.

**Proof.** Apply J to the reverse vector to get $UAU^*B\Omega-BUA\Omega$. Replace $U^*B\Omega$ by $V\Omega$ and $UA\Omega$ by $A'\Omega$, costing d in total. Use $AV=VA$. In the forward vector $UVU^*A'\Omega-A'UV\Omega$ replace $U^*A'\Omega$ by $A\Omega$ and $UV\Omega$ by $B\Omega$. Use $A'B=BA'$. Both give the same vector of norm g. Subtract any left representative inside the forward commutator to get the distance bound. An operator error $\|JUJ-U^*\|\le u$ adds $4u$ on the reverse side. An error $\|J\Omega-\Omega\|\le v$ adds $2v$ there. Pulse, leakage and statistical errors go on the corresponding measured arms. The exact transport case attains equality between all three norms. The factor two in the distance bound is attained when the operators anticommute and the zero representative suffices.

The three comparisons for $d_A,d_B,g$ use two coherent paths each. On the idle arm insert U on $\Omega$ before the other operations. For g, apply controlled VA before U on one path and controlled $BA'$ after U on the other. No controlled U is needed. Compare both quadratures against the same idle fringe and account for all spent systems. [Costs and phase conventions](MACHINE.md). An unconditioned minus count for g estimates $g^2/4$ at unit visibility. At the illustrative true values $r\ge1.9,\ d\le0.1$, one has $g\ge1.8$ and distance at least 0.85 before statistical allowances. Equivalently an observed lower bound $g\ge1.8$ and upper bound $d\le0.1$ certify the same distance **without** trusting J. The forward half of (1) uses no antiunitary. A phase convention on just the two transported rays can be chosen consistently by calibrating each output phase and composing those choices. A hidden phase on the joint input must actually be measured.

## Why this changes the interpretation of the two constructions

In F15 and [the alternative interaction](COUPLING.md), choose $F=F_a$ and $V=F^*BF,\ A'=FAF^*$. F preserves the two factors. On o, after removing T, the two transport errors are zero by free evolution on vacuum rows and columns. On $\Omega$, either error is at most $2\|\Omega-o\|+2\|T-I\|$. A right operation producing a near-maximal reverse commutator on this state therefore has a **left** counterpart with nearly maximal forward error. This applies separately at every cut, even with different choices of Y. It does not follow from operator distance alone. If J or the preparations cannot be realised as those port identifications, a mathematical norm need not be operationally priced.

For the alternative interaction choose the nearest centre and the right spin flips of that word. These occupation-basis spin flips can have Jordan–Wigner strings in CAR coordinates. They are separate physical controls, outside the one-group promise in general. Their mirror B commutes with the whole free group **only if** it preserves energy. Instead take V to be the same flips with their known one-mode phases changed by free evolution. Each uses local occupation-basis spin control, since the program spins are energy modes. The number of nontrivial switches is unchanged. $A$ is the right packet pair and $A'$ is its free image. Both use a packet source and its mode rotations. Thus the same ability to choose the program on either side and transport both packet flavours suffices. The old F15 parity family's right field can likewise use the mirror of one delocalised field. In these statements a net negative group offset on a **known mode** is implemented by a supplied local phase shift. This does not reverse the coupled evolution.

A laboratory that admits only a specified short word list can deny V a place on it. If a verifier has only a fresh state source for $V\Omega$, or if preparation routes through the right laboratory, then it has not demonstrated a reusable left V. If calibration uses a different hidden environment on the combined input, the controlled comparison must include this environment in its error. A device with only protected logical payloads, or only destructive classical outputs, may lack all four coherent controls. In particular this is no derivation of a physical mirror from an abstract modular conjugation. The [local report result](ACCESS.md) treats a different way these resources can become unnecessary.
