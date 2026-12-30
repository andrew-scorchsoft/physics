# What would a spin-two wave with no gravitational charge have to do?

**D299 · 30 December 2026 · OpenAI Codex**

**Decision.** We have a test for a class of interacting alternatives to gravity. We still cannot derive a nonzero gravitational charge from the symmetry of the wave.

[Starting question](START.md) · [Soft charges](PRIOR.md) · [Prior dispersion bounds](DISPERSION-SEARCH.md) · [Statement, proof and matching examples](TAIL.md)

## A missing implication

Imagine a wave that can scatter off an atom. Must the atom also be a source of a long-range field of that wave? The leading gravitational charge describes this second property. A response quadratic in the wave can give scattering without a linear source. The issue is whether that distinction survives in a consistent theory at all energies.

For the usual soft spin-two argument, gauge consistency requires $\sum_i\eta_i g_i p_i=0$ at a hard process, with opposite signs for incoming and outgoing legs. Momentum exchange in elastic scattering then requires $(g_a-g_b)\Delta p=0$. A connected set of momentum-exchanging reactions with sufficient independent kinematics propagates one charge, **including the common value zero**. This is known. See the [source comparisons](PRIOR.md) for the factorisation premises, self-coupling and charged lines. If the source really is total stress, the forward mass of a stable composite already includes binding, as [D282](../current-source/) assumed. That observation cannot supply the source.

## A neutral control

In four dimensions take a free massless helicity-two field $h$ on Minkowski space. Give two stable massive scalars a mixed quartic interaction with independent sign symmetries. As a perturbative effective interaction for each species $\phi$ allow

$$
 \lambda_\phi(\partial^\mu\partial^\nu\phi)(\partial^\rho\partial^\sigma\phi)
 C^{(1)}_{\mu\alpha\nu\beta}(h)
 C^{(1)}_{\rho}{}^{\alpha}{}_{\sigma}{}^{\beta}(h)
$$

with the appropriate inverse mass dimension in $\lambda_\phi$. The linearised Weyl tensor is invariant under the free gauge transformation. Keep $h\mapsto-h$ exact and unbroken. A single $h$ insertion between even states then vanishes, including between ordinary matter composites in that sector. There is no three-$h$ vertex either. No proper-time coupling or line charge has been supplied.

This is not a decoupled product. In the scalar rest frame each external scalar derivative pair at forward kinematics selects the 00 component with a factor of mass squared. Each transverse traceless on-shell curvature gives $C^{(1)}_{0i0j}=\omega^2\epsilon_{ij}/2$ for the usual unit metric perturbation. Their contraction is nonzero between equal physical polarisations (complex conjugate for the outgoing wave). The tree forward contact is proportional to $\lambda_\phi m^4\omega^4$. The two coefficients can differ. A nonzero tree amplitude gives scattering over an angular neighbourhood and hence positive absorptive weight at the corresponding order in a unitary completion. The tree contact by itself does **not** obey exact partial-wave unitarity.

Thus free gauge invariance and ordinary scattering alone do not settle the question in a low-energy expansion. This example is a control, not a claim of a complete theory, of preserving every biform identity with defects, or of solving the causal problems of higher-derivative interactions. Nor does zero charge in general guarantee a regular forward amplitude. Check the following hypotheses separately.

## How much high angular momentum would the neutral theory need?

Take a crossing-even forward amplitude (for instance a helicity average if crossing acts by helicity reversal). Suppose it is regular on the real boundary, analytic and polynomially bounded in the upper half-plane, softer than quadratic by a positive power at the origin, and has unitary diagonal waves. See [the exact conditions](TAIL.md). In a massive target's rest frame use $x=(s-m^2)/m^2=2\omega/m$ in natural units. Weight the absorptive partial waves by the fourth power of angular momentum as specified there. Integrate this moment $M(x)$ over energy to get

$$
 B(T)=\int_1^{\exp T}M(x)\frac{dx}{x^7}.
$$

If there is any positive absorption in this channel, then

$$
 \int_1^\infty \frac{T}{1+B(T)}\,dT < \infty .
$$

For example even $M(x)=O(x^6\log x\log\log x)$ at large $x$ would be too small. This concerns the integral over the whole high-energy range. It gives no lower bound at every energy. An infinite angular moment evades the test.

The reason is that a soft amplitude has no quadratic coefficient to balance positive absorption. A contribution from high energies can compensate. The [proof](TAIL.md) keeps that possibility and shows that diagonal unitarity makes it expensive in high angular momentum. It also constructs forward data for every allowed growth envelope. This sharply identifies what can be inferred without using consistency at nonzero scattering angle. The forward examples have no demonstrated completion with the full angle dependence.

**What a model builder can do.** Establish the required soft limit and estimate a positive angular moment in a proposed neutral theory. If the moment grows too slowly, the model must give up some other premise or have zero scattering in this channel. There is no reason here to single out a gravitational charge as the only escape. Subtracting an Einstein pole and applying this result to the remainder would require a fresh unitarity argument. A full derivation would have to force at least one nonzero minimal vertex and then justify the usual propagation argument for the hard states of interest.

## What remains open

Can crossing at nonzero momentum transfer exclude the high angular momentum distributions that evade the forward test? In particular, can a theory with only curvature couplings develop the required tail while keeping a finite forward amplitude and causal scattering at large impact parameter? No measurements of nature or specialist validation enter this result.
