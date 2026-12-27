"""Shape exponent p with s = time/T, from the 'mean radius by time' lines already printed in bundle/results.txt (16 folded bins), against p with s = step number."""
import re, sys, numpy as np
NS = 16; cur = None
def bm(p, k, q):   # bin average of [s(1-s)]^p for a mean radius, or root of the average of the square for an rms
    s = (k+(np.arange(20)+.5)/20)/(2*NS); return ((s*(1-s))**(q*p)).mean()**(1/q)
P = np.arange(.3, .9, .002)
def fit(y, z0, q):
    G = np.array([[bm(p, k, q) for k in range(z0, NS)] for p in P]); r = np.log(y[z0:])-np.log(G); r -= r.mean(1)[:, None]; return P[(r**2).sum(1).argmin()]
for l in (open(sys.argv[1]) if __name__ == "__main__" else []):
    m = re.match(r'(\d\+1) T=(\d+) ', l)
    if m: cur = m.groups()
    if 'rms relative' in l: a = np.array(l.split(':')[1].split(), float)
    if 'mean radius by time' in l and cur:
        b = np.array(l.split(':')[1].split(), float)
        print(cur[0], 'T =', cur[1], '| by step number (rms) smin .031 %.3f, .125 %.3f | by time (mean radius) smin .031 %.3f, .125 %.3f' % (fit(a, 1, 2), fit(a, 4, 2), fit(b, 1, 1), fit(b, 4, 1)))
