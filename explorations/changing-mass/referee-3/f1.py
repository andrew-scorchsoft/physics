"""F1: blurred average of the frozen rule against the true wave. Late error/signal = rms over the last period (of mass^2=2)
ending at T, both. Also the rivals: ref=0 step by step, ref=1 old mass, ref=2 new mass."""
import sys
from modes import *
m = 2**.5
def row(tag, T, rho, mf, ref, h, Ts):
    t, D, G = solve(mf, T, rho, ref=ref, h=h, nq=200)
    r = []
    for x in Ts:
        i = np.argmin(abs(t-x)); r.append(amp(D-G, h, m, i)/amp(G, h, m, i))
    i = np.argmin(abs(t-T))
    print(f"{tag:22s} rho={rho:5g} " + ' '.join(f"{x:g}:{v:9.4f}" for x, v in zip(Ts, r)) + f"  err_amp={amp(D-G,h,m,i):.3e} sig_amp={amp(G,h,m,i):.3e}", flush=True)
job = sys.argv[1]
if job == 'main':
    for T in (12, 24, 40):
        Ts = [T*.5, T*.625, T*.75, T*.875, T]
        for rho in (1, 4, 16, 256):
            h = .05 if rho < 100 else .025
            row(f'switch@{T//2} T={T}', T, rho, Switch(T/2), None, h, Ts)
            row(f'drift 1->2 T={T}', T, rho, drift(T), None, h, Ts)
            row(f'const2 T={T}', T, rho, Switch(-1e9), None, h, Ts)
if job == 'rivals':
    for T in (12, 24, 40):
        Ts = [T*.5, T*.625, T*.75, T*.875, T]
        for rho in (1, 4, 16):
            for ref in (0, 1, 2):
                row(f'switch ref={ref} T={T}', T, rho, Switch(T/2), ref, .05, Ts)
                row(f'drift ref={ref} T={T}', T, rho, drift(T), ref, .05, Ts)
if job == 'wait':
    for rho in (1, 4, 16):
        for ts in (6, 12): row(f'switch@{ts} wait', 60, rho, Switch(ts), None, .05, [ts*1.5, 2*ts, 2.5*ts, 3*ts, 4*ts, 5*ts])
