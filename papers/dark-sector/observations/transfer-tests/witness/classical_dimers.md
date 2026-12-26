## A classical point process with the same gravitational noise

Take exactly $N=2K$ equal positive point masses in a periodic square of side $L=2\pi/k$. Put the particles into pairs, separated by $L/3$ along either coordinate axis. Give each pair an independently and uniformly translated centre. Its two particles may travel with the same constant velocity, so the separation persists without a binding force. This ensemble is homogeneous. Randomising the separation axis and the velocity direction gives the square's discrete rotation and reflection symmetries.

For $\mathbf q=(\pm k,\pm k)$ and separation $\mathbf d$, the two masses give a single-pair density amplitude $2\cos(\mathbf q\cdot\mathbf d/2)\exp(-i\mathbf q\cdot\mathbf R)$. Its squared modulus is $2+2\cos(\mathbf q\cdot\mathbf d)=1$. Uniform independent centres remove contributions between distinct pairs in the Fourier covariance, so $S(\mathbf q)=K=N/2$ on all four diagonals, with zero number variance. This equality is exact at arbitrary $K$.

The moving example also reproduces the symmetrised recoil spectrum. Let each centre move independently at speed $v=2\hbar k/m$ in one of the four axis directions with equal probabilities. Set $u=E_R t/\hbar$, where $E_R=\hbar^2 k^2/(2m)$. Since $|\mathbf q\cdot\mathbf v|=4E_R/\hbar$ on these diagonals, the classical covariance is

$$
 C_{\rm cl}(\mathbf q,t)=K\,\cos(4u).
$$

This equals the alternating-pair state's symmetrised covariance at all times. The quantum state's ordered recoil spectrum instead has weight $K$ at positive energy transfer $4E_R$. The classical covariance has equal weights $K/2$ at both frequency signs. Ordered spectra and symmetrised noise describe different measurement responses. A linear gravitational readout that measures only this symmetrised covariance would retain the ambiguity. For the relation between density correlations and energy-resolved scattering, see [Van Hove (1954)](https://doi.org/10.1103/PhysRev.95.249).

A separate wavevector breaks this particular equality. At $\mathbf q=(2k,2k)$ the classical model predicts $S=K$ and $C_{\rm cl}=K\cos(8u)$. For the quantum state, adding that momentum always leaves the input shell; half the quanta recoil through energy $4E_R$ and half through $12E_R$ in expectation. Hence $S=2K$ and $C_{\rm sym}=K[\cos(4u)+\cos(12u)]$. This cross-check rejects the specific dimer model. A measurement at one time, even of arbitrarily many density modes, can always be matched by drawing classical particle positions from the quantum state's joint position distribution. Additional independently certified input constraints or measurement responses are essential.

The classical model falls outside the conditional four-mode quantum theorem. Perfectly localised point positions have no four-plane-wave support as quantum states, and the moving construction uses twice the shell's particle speed. The direct spatial variance alone establishes neither support nor velocities. A gravitational application also needs a model for transferring symmetrised source noise to tidal data. The tidal covariance scales as $G^2$ when the tidal field is linear in $G$.

### Reproduce

Run `python classical_dimers.py --csv classical_dimers.csv` with Python 3. The script enumerates pair centres on a $3\times3$ grid and both separation axes and all four velocity directions. Equal grid weights exactly integrate the centre phases of each Fourier mode tested. The continuum model has uniform translation invariance; the grid is just an exact quadrature for these observables. Enumeration covers 72 configurations for one pair and $72^2$ for two pairs. Over 50 wavevector, occupation and time combinations, the largest numerical deviation from the analytic classical covariance was $2.4\times10^{-15}$. Direct evaluation using the quantum recoil code independently verified all 50 quantum covariances to $9\times10^{-16}$.
