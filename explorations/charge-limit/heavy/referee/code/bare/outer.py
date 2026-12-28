# where does the outer scalar solution (decaying at the boundary) have its first zero down the throat? -> lapse there
from thr import *
import scalar_ref
def lapse(G,q,zh):
    p=np.sqrt(1+6*G.R**2); nm=G.hole[0][0]; o=[]
    for nm,k in G.hole:
        e=G.els[nm]; ed=e.edge(k); w=quadw(e.y)*(e.Y2.max()-e.Y2.min())/2
        o.append(np.dot(w*np.sin(e.Y2[ed]),(e.ref.nb.a[0]+p*e.Y1)[ed]+q[nm][ed,0])/2)
    return sum(o)-np.log(zh)
def qm(G0,q0,L,m2,N=14):
    p=np.sqrt(1+6*G0.R**2); scalar_ref.RL[0]=min(3.2,5/p) if hasattr(scalar_ref,'RL') else 0
    import cold; cold.RL[0]=min(3.2,5/p)
    G=throatgrid(G0,L,N); q={nm:evalpts(G0,q0,e) for nm,e in G.els.items()}
    QQ[0]=0.
    K,W=assemble2(G,q,m2); lu=sl.lu_factor(K-60*W); x=np.random.default_rng(1).random(len(K)); mu=0
    for k in range(80):
        y=sl.lu_solve(lu,W@x); m=np.dot(x,y)/np.dot(x,x); x=y/np.linalg.norm(y)
        if abs(m-mu)<1e-11*abs(m): break
        mu=m
    return np.sqrt(60+1/m),lapse(G,q,G0.zhv)
import scalar as sc0
assemble2=lambda G,q,m2: sc0.assemble(G,q,m2,True)
if __name__=='__main__':
    q=float(sys.argv[1])*8; 
    for fn in sys.argv[3:]:
        G0,q0,a,zh=load(fn); G0.zhv=zh; p=np.sqrt(1+6*G0.R**2); pts=[]
        for Ls in map(float,sys.argv[2].split(",")):
            x,l=qm(G0,q0,Ls/p,40.); pts.append((l,x)); print(f'{fn} R={G0.R:g} a={a:.5f} Ls={Ls} q_min/8={x/8:.6f} ln lapse={l:.3f}',flush=True)
