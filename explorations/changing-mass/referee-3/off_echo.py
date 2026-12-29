"""Same as blur_noise.py with the detector away from T = 2 x switch time, where a time-mirror echo of the true wave boosts the signal."""
from blur_noise import *
from noise_sig import sig
for frac in (.35, .75):
    for rho in (1, 4, 16):
        for T in (12, 20, 30, 40, 60, 80):
            ts = round(frac*T, 1); x = noise(T, ts, rho); s = sig(ts, T); print(f"switch at {frac}T rho={rho:3d} T={T:3d} inserted-point noise={np.sqrt(sum(x)):.2e} signal={s:.2e} ratio={np.sqrt(sum(x))/s:.3f}  (signal at 2 ts={sig(T/2,T):.2e})", flush=True)
