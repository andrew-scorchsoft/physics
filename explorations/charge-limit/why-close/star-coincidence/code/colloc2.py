from colloc import *
import warnings;warnings.filterwarnings('ignore')
d=int(sys.argv[1]);N=int(sys.argv[2]);ref={}
for l in open(f'd{d}.jsonl'):
    r=json.loads(l);ref[round(r[1],5)]=r
D,z=cheb(N);r=ref[4.0];u=guess([r[2],r[3]],r[4],d,4.,z);u,g=solve(u,[r[2],r[3]],d,4.,D,z);De=4.;prev=None
while De<15:
    De+=1.;r=ref[round(De,5)];g0=u if prev is None else 2*u-prev
    un,g=solve(g0.copy(),[r[2],r[3]],d,De,D,z);prev,u=u,un
    if De in(6.,10.,15.):
        p=np.array(r[2:4])*[1.0005,.9995];uu,g=solve(u.copy(),p,d,De,D,z)
        for it in range(6):
            H=np.empty((2,2))
            for i in range(2):
                h=1e-4*p[i];q=p.copy();q[i]+=h;_,g1=solve(uu,q,d,De,D,z);q[i]-=2*h;_,g2=solve(uu,q,d,De,D,z);H[:,i]=(g1-g2)/(2*h)
            dp=np.linalg.solve(H,-g);p+=dp;uu,g=solve(uu,p,d,De,D,z)
            if max(abs(dp))<1e-8:break
        print(d,De,N,p,"e2=%.10f shoot=%.10f rel=%.1e"%(uu[-1],r[4],uu[-1]/r[4]-1),flush=True)
