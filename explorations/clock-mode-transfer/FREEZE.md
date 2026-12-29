# Synthetic test fixed before generating spectra

29 December 2026 · D245 · This tests a mathematical design. No clock measurements or evidence of gravitational conversion.

In common frequency units let the Hamiltonian have top left entry x, fixed off-diagonal vector g and fixed hidden block B. Require the full matrix positive semidefinite at the smallest setting. Set y = a x, d = 1/a − 1, X = min x, n = number of settings and

    T = 2 n d − d² sum(y)/X
    t = (sqrt(T² + 4d² (sum(y) sum(1/y) − n²)) − T)/2
    G = t I + d 11ᵀ
    K = t diag(y) + d(1yᵀ + y1ᵀ)

Take columns V with V*V = G. Solve V*g = d y and V* B V = K. For x=(1,2,4), a=4/5, predict that the least *total* unit-probe spectral weight at the designated frequencies lies in (0.710,0.713). At each setting sum the weights of all lines in a half-width 0.0001 about its own y. Even optimising over other stable baths, predict that the least such band weight is below 0.72. Test the latter exclusion by forming the energy Gram matrix with the trial weight 0.72 and bounding all entry changes due to bands. For the two additional designs x=(1,1.25,2,3,5), a=3/4 and x=(2,3,4,5,6,7,8,9), a=9/10, predict that the minimum designated line weight equals 1/(1+d+t). In every design the lowest eigenvalue at X should be zero.

Use a separate full diagonalisation. Fail on any stated threshold or if a target frequency is absent at tolerance 1e-9, a minimum weight differs by over 1e-8 from its formula or the lowest eigenvalue at X has modulus over 1e-9. Report conditioning problems separately. This is a reproducibility check, not a statistical inference.
