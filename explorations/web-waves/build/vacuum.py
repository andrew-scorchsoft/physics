"""Empty curved space (vacuum plane wave). Theory from Jacobi determinants b(t,s)=sqrt(det E): c = 6 int b(1,w)b(w,0)/b(1,0),
van Vleck^(1/2) = 1/b(1,0), R = (Delta c)^(-1/2). usage: vacuum.py exe n reps_per_core"""
import sys,subprocess,numpy as np,trees as TT,analyse as A
from scipy.special import beta
from concurrent.futures import ThreadPoolExecutor
x,w=np.polynomial.legendre.leggauss(80); x=(x+1)/2; w=w/2
def theory(k,rules):
    b=lambda t:np.sqrt(np.sin(k*t)*np.sinh(k*t))/k
    C=lambda t:6*np.sum(w*x*0+w*b(t*x)*b(t*(1-x)))*t/(b(t)*t**2)*1.0          # c(0,t), interval of affine length t: flat value 1
    c=C(1.); R=1/np.sqrt(c)*b(1.); q=lambda j,l:sum(np.sum(w*b(x)*b(1-x)/b(1.)*(x**2*np.array([C(t) for t in x]))**p*((1-x)**2*np.array([C(1-t) for t in x]))**r) for p,r in((j,l),(l,j)))/2/beta(2+2*j,2+2*l)/c**(1+j+l)
    return R,[R*sum(v*(1 if z==(0,0) else q(*z)) for z,v in B.items()) for B in rules]
if __name__=="__main__":
    n,N=int(sys.argv[2]),int(sys.argv[3]); rl=[('T2',TT.T2),('T4',TT.T4),('G4',TT.G4)]
    for k in(1.,1.8,2.3):
        R,th=theory(k,[b for _,b in rl]); f=lambda s:np.array([[float(z) for z in l.split()] for l in subprocess.run([sys.argv[1],str(n),str(N),str(s),str(k)],capture_output=True,text=True).stdout.strip().split('\n')])
        with ThreadPoolExecutor(3) as ex: o=list(ex.map(f,(1,2,3)))
        m=np.mean([z[0] for z in o],0); M=np.sum([z[1:] for z in o],0)/9
        print('k=%.1f links %.5f (leading term %.5f) |'%(k,R,1-19/2520*k**4),' '.join('%s theory %.5f sprinkled %.5f+-%.5f'%(a,t,R*(1+A.vec(b)[1:]@m),R*np.sqrt(A.vec(b)[1:]@M@A.vec(b)[1:])) for (a,b),t in zip(rl,th)),flush=True)
