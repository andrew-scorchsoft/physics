from deep import *
import csv
def aend(De,q,N,kap,dm):
    o=deep(P(N,De,kap),q,dm,log=False); d=np.array([x['delta'] for x in o]); a=np.array([x['a'] for x in o]); o=[x for x in o if x['zz']<1e-3]
    d=d[:len(o)];a=a[:len(o)]; k=d<d[-1]+3; c=np.polyfit(np.exp(d[k]/2),a[k],2); 
    f=lambda D0:np.interp(D0,d[::-1],a[::-1])
    dl=(np.log(f(d[-1]+.01))-np.log(f(d[-1]+1)))/(-.99); 
    return d[-1],a[-1],c[-1],dl,o[-1]
which=sys.argv[1]
S={'A':[(4,2.9),(4,3.0),(4,3.1),(4,3.2),(6,5.4),(6,5.7),(6,6.0),(6,6.1),(6,6.2),(8,7.2),(8,7.6),(8,8.0),(8,8.4),(8,8.8),(8,9.0)],
   'C':[(6,6.0),(8,8.0)]}
for De,q in S[which]:
    for N,kap in ([(100,5)] if which=='A' else [(50,4),(70,4),(90,4),(110,5)]):
        try: r=aend(De,q,N,kap,21); print('De %d q %.3f q/qW %.4f N %d: delta %.2f a %.6f extrapolated a_end %.6f  dln a/d(-delta) %.5f  Kax %.1f Kmax %.1f phi0 %.4f zz %.0e sz %.0e'%(De,q,q/De,N,*r[:4],r[4]['Kax'],r[4]['Kmax'],r[4]['phi0'],r[4]['zz'],r[4]['sz']),flush=True)
        except Exception as e: print(De,q,N,'err',e,flush=True)
