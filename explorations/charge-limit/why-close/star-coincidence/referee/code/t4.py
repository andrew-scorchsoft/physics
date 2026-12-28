from saddle import *
import pickle,sys
d=int(sys.argv[1]);c=float(sys.argv[2])
f="sad_%d_%.4f.pkl"%(d,6. if d==4 else 4.)
_,De,N,u,X=pickle.load(open(f,"rb"))
def interp(v,N0,N1):
    from numpy.polynomial import chebyshev as C
    z0=np.cos(np.pi*np.arange(N0+1)/N0);z1=np.cos(np.pi*np.arange(N1+1)/N1)
    return C.chebval(z1,np.linalg.solve(C.chebvander(z0,N0),v))
def rescale(u,N0,De0,N1,De1):
    # map x-> tan scaled
    from scipy.interpolate import BarycentricInterpolator as B
    n0=N0+1;j=np.arange(n0);x0=np.pi/4*(1-np.cos(np.pi*j/N0));x1=np.pi/4*(1-np.cos(np.pi*np.arange(N1+1)/N1))
    xs=np.arctan(np.tan(np.minimum(x1,np.pi/2-1e-12))*np.sqrt(De1/De0))
    out=[]
    for i,sc in enumerate((np.sqrt(De0/De1),np.sqrt(De1/De0)**1,De1/De0,1.)):
        v=B(x0,u[i*n0:(i+1)*n0])(xs)
        if i==3:v=v+(De1-De0)
        out.append(v*sc)
    return np.concatenate(out+[[u[-1]*De1/De0]])
for D2,N2 in [(5.,60),(6.,64),(7.,70),(8.,76),(10.,84),(12.,90),(14.5,96),(17.,102),(20.,108),(23.,114),(26.,120),(30.,126)]:
    if D2<=De:continue
    s=Star(d,D2,N2);ug=rescale(u,N,De,N2,D2);Xg=np.array([X[0]*np.sqrt(De/D2),X[1]+D2-De])
    try:u,X,det,g=saddle(s,ug,Xg)
    except Exception as ex:print(D2,"fail",repr(ex));break
    De,N=D2,N2;o=s.obs(u);r=u[-1]/s.bal()
    print(d+1,De,N,"ratio %.8f (r-1)*D=%.7f  ((r-1)D-c)*D=%.5f"%(r,(r-1)*De,((r-1)*De-c)*De),X,"f0=%.5f q=%.5f"%(o['gtt0'],o['q']),flush=True)
