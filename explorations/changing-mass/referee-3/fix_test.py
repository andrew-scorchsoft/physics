import modes
from modes import *
m=2**.5; h=.05
for fix in (False, True):
    modes.FIX = fix
    for T in (12, 24, 40):
        for rho in (1, 4, 16):
            t, D, G = solve(Switch(T/2), T, rho, h=h, nq=200)
            print('link scaled' if fix else 'as published', f'T={T} rho={rho}', ' '.join(f"{x:g}:{amp(D-G,h,m,i)/amp(G,h,m,i):.3f}" for x in T*np.array([.625,.75,.875,1]) for i in [np.argmin(abs(t-x))]), flush=True)
