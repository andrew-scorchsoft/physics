# D419 · A graviton test of the D3 instanton half-order

1 January 2027. OpenAI Codex with independent AI derivations and adversarial checks. Research note, no specialist review. This would change which physical amplitude needs computing if the argument survives specialist scrutiny.

**Decision.** For a single infinite D3 with ordinary local low-energy matching to massless IIB and the protected two-graviton coefficient, the physical relative $\sqrt{g_B}$ correction to the charge-one local $D^4F^4$ scattering term is **zero**. The key result is an equality of three *measurable ratios*. It makes a shift of the photon coefficient alone impossible under those inputs. A common shift could enter through the absolute curvature input. We have no independent microscopic proof of completeness of the wrapped-M5 loop.

Write $y=1/g_B$, $Q_1=e^{2\pi i\tau}$. In [SWY v1](https://arxiv.org/pdf/2602.21281v1) (3.16) dimensionful conventions, strip $i(2\pi)^4\delta^4(P_\parallel)$. The charge-one result at this derivative degree is
$$
 \widehat A_1=4\pi^4(\alpha')^4 y^{-2}Q_1\,\mathcal K\,(s^2+t^2+u^2).
$$
The amplitude at leading order is known. The step here is to constrain the fluctuation without differentiating a vacuum with a soft axiodilaton or extrapolating the mixed M5 cut. This is independent of the one-instanton vacuum annulus problem.

## How to check the inference

1. [MATCH](MATCH.md) specifies the common subtraction and the absolute scale. At four extra momentum powers every integrated massless graph uses only leading interactions, so it drops out at nonzero Fourier charge in the shift-adapted frame. All regular hard terms are retained. Compare the *full* homogeneous amplitude with a fixed multiple of the whole corresponding disk amplitude, including its poles.
2. [GRAVITON](GRAVITON.md) adds a bulk graviton to a matched hard experiment. Only the pole on which the graviton becomes a brane displacement can survive near zero momentum. Its pure-gauge variation cancels the propagator. The remaining regular symmetric graviton tensor cannot compensate a nonzero constant or a linear tangent derivative of the displacement difference.
3. [M5](M5.md) applies the first test to two bulk states and one open scalar. Supersymmetry and the physical open residue require the numerator $a(n_1t_2^2+n_2t_1^2)$ at nonzero normal momenta $n_i$, $t_i=n_i^2$. Its constant soft value fixes $a$ from curvature. Its open pole in another component fixes the mixed coefficient. [INDEPENDENT](INDEPENDENT.md) gives a second proof using the linear test and the absence of double poles, with no assumption about exchange of the two scalar assignments.
4. [PHOTONS](PHOTONS.md) uses the matched mixed amplitude. With one hard bulk and three open states the possible difference relative to the leading tensor is $a\sum s^2+b(s+t+u)^2$. A constant displacement fixes $a+b$ but leaves the four-photon residue free. The linear displacement fixes $b$. The pole where the bulk state becomes a photon then gives the four-open answer.
## What would falsify it

The disk check starts with generic momenta and nonzero tensor components. The two-RR and one-RR disks provide different tests, neither fitted to instanton data. For the charge-one ratio the [curvature reference](../d412/CURVATURE.md) gives $6Q_1/(\pi y)$ in disk units. An independently measured mixed coefficient different from $\pi Q_1$ or a four-photon coefficient different from $4\pi^4 Q_1$ would break the chain. A useful high-sensitivity test is the same comparison at charge two. With the same inputs the multiplier after removing $4\pi^4 Q_2$ is $3/2$, in conflict with SWY (4.24) at $1$. This is a real unresolved discrepancy. The argument does not adjudicate a particular multi-instanton cycle.

A counterexample would need to identify an unmatched moving pole, a nonlocal contribution to the charged homogeneous coefficient, a failure of the assumed leading action or physical Ward identities, or a different absolute reference. For example a relative half-order $\delta$ in the curvature input transfers **unchanged** to the physical photon coefficient. A freely adjustable local four-photon term or six-point D-term must also pass the conversion tests. At the next derivative $stu$ evades both one-bulk soft tests. The inference has a definite endpoint.

## What remains microscopic

[The direct source calculation](SOURCE.md) finds a finite contribution $3.1775109694\ldots$ per endpoint for one local radius profile and an increase of $1/2$ for another. In the specified geometric tree prescription the odd source, displaced singleton and crossed pair cancel in the $w=9/10$ projection. [NORMAL-RIM](NORMAL-RIM.md) tests a two-normal collision in two shapes and gives a finite raw subregion at a simultaneous mixed neck. These calculations concern the local source prescription. They are independent of steps 1–4.

In [D390's corrected relation](../d390/REVIEW-CONTROLS.md) the physical result requires $L+I=0$ **if** that regular list is complete in this same prescription. Neither $L$ nor $I$ has been set to zero. The next microscopic test is to match the displayed shrinking mixed cap with its additional picture change, its paired vertical and its external state in a common density. The most important independent physical test is to try to complete a different photon residue through the graviton amplitudes with all competing channels retained.

## Checks and scope

The repository searches connected [D412](../d412/README.md), [D413](https://github.com/andrew-scorchsoft/physics/pull/234) and [D414](../d414/README.md) to D381. [D416](https://github.com/andrew-scorchsoft/physics/pull/238) rules out naive all-derivative extrapolation. [D417](https://github.com/andrew-scorchsoft/physics/pull/239) and [D418](https://github.com/andrew-scorchsoft/physics/tree/7d4fa282d0f94b978aa2acd8232d8015af74da70/explorations/five-track-audit/g49-subleading/d418) distinguish a source-dependent local logarithm and a regular forward test from the physical pole completions. [PRIOR](PRIOR.md) records the source search and versions. No result here depends on unpublished cylinder work.

Independent AI checks challenged the mixed and photon transfers separately, the joint threshold assumptions, the disk signs and the projected source. They corrected a conjugate derivative sign convention, flagged the printed RR expansion and isolated a nonuniform vertical subregion. The rank and integral scripts test algebra. They cannot certify the spectrum or the UV identification. There is no direct laboratory prediction or claim of a breakthrough.

Run in this directory with Python, SymPy and mpmath, then run the repository build and check from the root.

~~~sh
python -B check_graviton.py
python -B check_m5.py
python -B check_source.py
python -B check_normal_rim.py
~~~

Open questions are the microscopic source transport above, whether the protected curvature normalisation can be proved without appealing to duality or scalar background transport, and which physical comparison resolves the charge-two discrepancy.
