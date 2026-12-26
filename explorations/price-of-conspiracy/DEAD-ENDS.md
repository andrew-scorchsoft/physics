# Dead ends

- **Khot-Vishnoi noise for the tight bound.** Counting only wins, it gives at most ρ²(1-ρ)/(1+ρ) bits per unit of entanglement, which peaks at φ^-5 = 0.090. You can't have a high quantum score and a tiny classical one with noise that hits each sign independently.
- **A Pauli measurement game.** Two players measure stabiliser bases sharing most of their stabilisers. Quantum players always win. We couldn't bound the classical score: the second eigenvalue only gives "at most about 1". **Revived:** the fourth moment gives a real bound, now Theorem F. Whether the classical chance falls as fast as 2^-n is still open.
- **Hoping the price grows exponentially, like messaging does.** It can't. Letting the hidden variable be the outcomes themselves already costs no more than their entropy.
- **Entanglement as the exact price with independent settings.** FALSE. Theorem I caps it at half.
- **Reaching half with the finite-field square.** Its outcomes share exactly the right amount, so we hoped a better classical bound would get there. It can't when the number of pairs is a multiple of 4, because a classical strategy using a smaller field wins too often (Theorem K).
- **Squares built from two larger spaces, U tensor W.** Dropped on paper, without a full proof: the winning rule depends on the questions in too simple a way, and classical players seem to win about as often as in the small version.
- **The Clifford game beyond about 24 pairs on today's machines.** In simulation the extra gates cost more than the extra pairs bring.
