# One web, one history, no independent resets

28 December 2026. Conditional extension of [the finite certificate](WEB.md). [Prior art and failure tests](ONE-PRIOR.md). A cosmological test cannot simply ask for a second universe. This version spends spatial extent and calibration instead.

## First try to break the null hypothesis

If every setting in every region can have its own unknown mean and the quiet model constrains only the variance about that mean, testing can fail completely. Consider one quadrature per region and a product alternative across regions. Such laws occur for a regular Gaussian with covariance $cI$ on a finite point list and $c>\|i\Delta\|_{\rm op}/2$. It satisfies the covariance inequality and has no cross-covariance for disjoint supports. Its restrictions to the spacelike regions are independent. Sample a classical table, one quadrature value for every local choice, independently using these marginals. Each **fixed** table has zero conditional variance at each setting. Averaging tables gives exactly the same one-setting-per-region observations as the alternative, also after local randomisation. A level-$\alpha$ test for all tables has at most $\alpha$ power against that alternative. This argument concerns the specified readout, even with unlimited calculations. It leaves open tests with extra assumptions on the means.

## Change the comparison, retain arbitrary correlations

Take $J$ finite regions on one web. Require each profile support in a region to be spacelike separated from every support in other regions. Use the link commutator and commuting local algebras with joint probabilities $\omega(\prod_j E_j)$ for chosen effects, without factorising $\omega$. Assume an instrument implementing those statistics. Choose a finite menu per region with a state-independent [certificate](WEB.md) $D_j\ge d>0$ at a common frequency $\lambda$. Draw settings locally and independently of the state and each other. Declare reference values $\mu_{ji}$ in advance.

The quiet model requires only the marginal mean square bound

$$
 \frac1J\sum_{j,i}p_{ji}\,\mathbb E[(X_{ji}-\mu_{ji})^2\mid i\text{ chosen in }j]\le V.
$$

No conditional independence between regions and no Gaussian law is required. A vacuum with known zero mean is one motivation. Incorrect centring spends this budget.

In region $j$ take one binary reading with click effect
$E_{ji}=(1-\operatorname{Re}[e^{-i\lambda\mu_{ji}}U_{ji}])/2$.
For a regular field this is the randomised click probability $(1-\cos(\lambda(X_{ji}-\mu_{ji})))/2$ given a quadrature value. Declare web if **any** region clicks.

## Explicit risks

The false positive probability is at most $J\lambda^2 V/4$ by a union bound and $1-\cos u\le u^2/2$. For the alternative, set $A_j=\sum_i p_{ji}E_{ji}$. In **every** state of the regional algebra,

$$
 \omega(A_j)\ge \tfrac12\sum_i p_{ji}(1-|\omega(U_{ji})|)
 \ge \tfrac14 D_j\ge d/4 .
$$

Hence $A_j\ge(d/4)I$ by the vector state test. Independence of the *choices* and commutation give
$\Pr(\text{no click})=\omega(\prod_j(I-A_j))\le(1-d/4)^J$.
Entanglement across the regions is allowed. Independence of outcomes would be an unjustified shortcut. With worst-case absolute per-region click errors $\eta$ in the quiet marginals and operator norm errors $\eta$ in the averaged web effects, retaining the joint measurement assumption, the bounds become $J(\lambda^2V/4+\eta)$ and $(1-d/4+\eta)^J$.

For desired errors $\alpha,\beta\in(0,1)$ take ideal readout, $J=\lceil4\log(1/\beta)/d\rceil$ and require $\lambda^2 V\le4\alpha/J$. This is a check on the **same** menus. Lowering the frequency on a fixed slab can destroy the certificate. In [the increasing-slab construction](WEB.md) use $d=d_*$ and $\lambda^2=t/(\kappa T)$, hence $T\ge JtV/(4\kappa\alpha)$ in addition to passing the geometric tests. There is no numerical bound here on the duration needed to pass them.

For any fixed such $J$ and large enough integer $T$, place equal spatial cubes of side $S$ with gaps larger than $T$ plus twice the profile radius. Their expanded supports are spacelike between boxes. At fixed $T$, by translation invariance the failure probability per box tends to zero as $S$ grows. A union bound suffices for all $J$ without assuming independent webs, so there is a passing finite layout almost surely somewhere in the slab (the event of none is contained in failure for each attempted size). This argument does not promise success for a particular small apparatus. It uses knowledge of the web to certify or select menus, and is a statement about geometry before any conditional test of the field.

**Physical cost.** One history of duration $T$ supplies the spacelike probes. A final observer must wait for the results to arrive. In the stated chart in units with light speed one, a cube array of diameter $D$ requires a common future event, with collection possible after a further $D$ for ideal light-speed channels and an endpoint collector. The binary OR can be aggregated in a tree. Coupling to a smeared observable, preselection of random centres in time, accuracy of the reference field and access to the whole region are assumptions. This is no telescope proposal. Can a concrete local field-probe interaction meet these assumptions with bounded energy?
