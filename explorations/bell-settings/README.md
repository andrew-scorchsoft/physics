# Bell evidence with a budget for the settings

D45 · 27 December 2026 · AI-assisted working proof, no specialist review

Above half the entanglement budget, two Bell questions must share information. Yet they must each remain unpredictable from the other. Matching the settings perfectly can leave a test with no evidence at all. The proposed inequalities quantify both requirements.

For 100 ideal Bell pairs, a target of 90 bits of average evidence requires at least 80 bits of mutual information between the questions, over 90 bits of uncertainty in each when the other is known, and over 260 bits of joint entropy. These are necessary conditions. They do not supply an experiment achieving the target.

* [The bounds, their proof and limitations](BOUNDS.md) include the extension to entanglement of formation for mixed states.
* [The literature review](PRIOR.md) covers the known ingredients, question compression and the white-noise ceiling.
* Run `python explorations/bell-settings/check_bounds.py` from the root with assertions enabled. It uses only the standard library. It checks twelve synthetic CHSH cases against all 16 local vertices, plus a negative control. A separate AI review also reproduced the examples by numerical optimisation. Another derivation recovered the two bounds without being given the answer. These checks do not establish sharpness.

## What the follow-up settled

[D50](short/) rules out a linear budget even for the mutual information between the questions. The uncertainty left in either question given the other can stay linear. See [Foundations 03](../../papers/foundations/foundations-03/) for the bounds, their proof and the separate existence argument.

## What remains open

[D99](../../DIRECTIONS.md#d99) asks whether a logarithmic evidence deficit is achievable with shared information of order $n^2/\log n$.
