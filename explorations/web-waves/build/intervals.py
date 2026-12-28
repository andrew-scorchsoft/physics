"""Second method: independent single intervals of an expanding universe. usage: intervals.py exe n reps_per_core"""
import sys,subprocess,numpy as np
import profile as P,trees as TT,analyse as A
from concurrent.futures import ThreadPoolExecutor
def run(a,n,R,S,seed,np_=3):
    tab='\n'.join('%.12g'%x for x in a(np.linspace(0,1,4001)))
    f=lambda s:np.array([[float(x) for x in l.split()] for l in subprocess.run([sys.argv[1],str(n),str(R),str(s),str(S)],input=tab,capture_output=True,text=True).stdout.strip().split('\n')])
    with ThreadPoolExecutor(np_) as ex: o=list(ex.map(f,range(seed,seed+np_)))
    return np.mean([k[0] for k in o],0),np.sum([k[1:] for k in o],0)/np_**2
if __name__=="__main__":
    x,w=np.polynomial.legendre.leggauss(64)
    n,R=int(sys.argv[2]),int(sys.argv[3]); rl=[('T2',TT.T2),('T4',TT.T4),('G4',TT.G4),('T6',A.t6())]
    for name,a in (('flat',lambda t:1+0*t),('z=1',P.lcdm(1)[0]),('z=2',P.lcdm(2)[0])):
        for S in ((0,) if name=="flat" else (0,.003,.03)):
            m,M=run(a,n,R,S,11)
            # exact R at thickness S: a_x a_y / sqrt(V/Vflat), V by quadrature over the exact interval
            h=(x+1)/2; Wt,H=np.meshgrid(h,h,indexing='ij'); W2=np.outer(w,w)/4; r=np.sqrt(1-S); t=(Wt*(1+r)+H*(1-r))/2 if S else Wt
            # midpoint over a fine grid (kink at w+h=1)
            g=(np.arange(1500)+.5)/1500; w1,h1=np.meshgrid(g,g,indexing='ij'); t1=(w1*(1+r)+h1*(1-r))/2 if S else w1; q=np.minimum(w1*h1,(1-w1)*(1-h1)); V=np.sum(q*a(t1)**4)/np.sum(q); Rr=float(a(np.array(0.))*a(np.array(1.)))/np.sqrt(V)
            print('%-5s s2/D2=%.2f n=%d intervals %d links %.5f |'%(name,S,n,3*R,Rr),' '.join('%s %.5f+-%.5f'%(k,Rr*(1+A.vec(b)[1:]@m),Rr*np.sqrt(A.vec(b)[1:]@M@A.vec(b)[1:])) for k,b in rl),'| theory',' '.join('%.5f'%TT.strength(a,b) for k,b in rl),flush=True)
