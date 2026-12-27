# Reads eps*.npz in this folder and prints the slopes in slopes.out
import numpy as np,os
C={'K5':1.259324,'K7':1.039823}
HERE=os.path.dirname(os.path.abspath(__file__))
rng=np.random.default_rng(0)
print('Slopes of log against proper time, per smearing length. Errors: 400 bootstrap resamples of the sprinklings.')
for e in (.05,.1,.2,.3):
    z=[np.load(f'{HERE}/eps{e}.npz')];t=z[0]['rec']
    for k in C:
        F=np.concatenate([q[k] for q in z]);n=len(F)
        for lo,hi in ((4,7),(t[-1]/2,t[-1])):
            i=(t>=lo)&(t<=hi)
            def sl(G): return [np.polyfit(t[i],y[i],1)[0] for y in (.5*np.log((G**2).mean(0)),np.log(np.median(abs(G),0)))]
            B=np.std([sl(F[rng.integers(0,n,n)]) for _ in range(400)],0);s=sl(F)
            r=np.median(abs(F),0)[i]/np.sqrt((F**2).mean(0))[i]
            print(f'eps {e:<4} {k} n={n} tau {lo}-{hi}: rms {s[0]:.3f}+-{B[0]:.3f} median {s[1]:.3f}+-{B[1]:.3f} | c sqrt(eps) {C[k]*e**.5:.3f} | median/rms {r.min():.2f}-{r.max():.2f}, mean {r.mean():.2f}')
