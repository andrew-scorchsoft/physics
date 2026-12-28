# topa.py file name [da0] : follow the fold in the amplitude of a fixed edge-field shape until dq_fold/da=0
import light; from search import *
def topa(b,da=.02,tol=2e-6,itmax=9):
    """returns list of (a factor, q, dq/dln a)"""
    c0=np.array([t[0] for t in light.NN]); f=1.; L=[]
    assert refold(b)
    for it in range(itmax):
        G,X=grad(b,light.NN); c=np.array([t[0] for t in light.NN]); g=float(G@c); L.append((f,b.g.q/b.g.De,g)); print('A %.6f q %.6f dq/dlna %+.5f K %.4g'%(f,b.g.q/b.g.De,g,b.g.diag(b.U,b.a)['Kmax']),flush=True)
        if len(L)>1: h=(L[-1][2]-L[-2][2])/(np.log(L[-1][0]/L[-2][0])); 
        else: h=float(os.environ.get('H0','-1.5'))
        h=min(h,-.3); x=float(np.clip(-g/h,-.12,.12)); 
        if (len(L)>1 or 'H0' in os.environ) and .5*g*g/abs(h)<tol: L.append((f*np.exp(x),L[-1][1]+.5*g*g/abs(h),0.)); break
        S=(b.g,b.U,b.g.q,b.g.Ur,light.NN,b.tan); ok=move(b,c*(np.exp(x)-1),X,G) and refold(b)
        if not ok:
            b.g,b.U,b.g.q,_,sp,b.tan=S; setspec(b,sp); x/=3; print('halve'); ok=move(b,c*(np.exp(x)-1),X,G) and refold(b); assert ok
        f*=np.exp(x); g0=b.g; grid(b); refold(b)
    return L
if __name__=='__main__':
    b=start(sys.argv[1],sys.argv[2]); A0=[t[0] for t in light.NN]; L=topa(b); out(b,'top'); print('TOP q %.6f at factor %.5f; first coefficient %.5f; grid %dx%d'%(L[-1][1],L[-1][0],A0[0]*L[-1][0],b.g.ny,b.g.nt),flush=True)
