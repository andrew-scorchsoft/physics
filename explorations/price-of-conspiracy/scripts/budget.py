"""If hidden variables hold at most B bits per run about the settings, how often can they win? The largest w with kl(w, omega) <= B."""
from spectral import omega, kl
from field_square import kst
def cap(om, B):
    lo, hi = om, 1.
    if kl(1., om) <= B: return 1.
    for _ in range(80):
        mid = (lo+hi)/2
        if kl(mid, om) <= B: lo = mid
        else: hi = mid
    return lo
if __name__ == "__main__":
    print("Largest win chance allowed by a budget of B bits per run")
    print("game                 no conspiracy  B=0.1   B=0.5   B=1     B=2     B=5")
    for n in (10, 16, 20, 24, 30, 40, 60): o = omega(n, n//2); print(f"Clifford, {n} pairs   {o:9.2e}  "+"  ".join(f"{cap(o, B):.4f}" for B in (.1, .5, 1, 2, 5)))
    for k in (3, 4, 5, 6, 7): o = kst(2**k+1)/(2**k+1)**2; print(f"Field, {2*k:2d} pairs       {o:9.2e}  "+"  ".join(f"{cap(o, B):.4f}" for B in (.1, .5, 1, 2, 5)))
