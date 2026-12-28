# G2 with an arbitrary reference metric (an earlier solution). Same equations (eqsG == eqs checked in hovcheck.py).
from fd2 import *; from hov import eqsG
def prefold(z,De):
    p2=1/(z*z*(1-z*z)); d=2*z-4*z**3; pz=-d*p2*p2; pzz=-(2-12*z*z)*p2*p2+2*d*d*p2**3; z2,d2,dd2=z**-2.,-2*z**-3.,6*z**-4.; O=1+0*z; Zr=0*z
    J=lambda p,dz,dzz,k:[p,k*p,dz,k*k*p,k*dz,dzz]
    return [J(-z2,-d2,-dd2,2),J(z2,d2,dd2,0),J(p2,pz,pzz,0),J(z2,d2,dd2,0),J(z2-1,d2,dd2,0),J(O,Zr,Zr,1),J(z**(De-1.),(De-1)*z**(De-2.),(De-1)*(De-2)*z**(De-3.),0)]
class G3(G2):
    Ur=None; ref=None
    def setref(s,Ur): s.Ur=Ur; s.ref=None
    def F(s,U,a,jac=False):
        if s.Ur is None: return G2.F(s,U,a,jac)
        z=np.tile(s.z[1:],s.ny-2); P=prefold(z,s.De); pick=lambda W:np.moveaxis(s.jets(W)[:,1:-1,1:],3,1).reshape(6,nf,-1)[[0,2,1,5,4,3]]
        if s.ref is None:
            w=pick(s.Ur); w[:,5:]=0; _,d=eqsG(P,w,s.q,s.De,None); s.ref=(d['G'],d['dG'])
        v=pick(U); F0,d=eqsG(P,v,s.q,s.De,s.ref); R=U-s.dbc(a); R[1:-1,1:]=np.moveaxis(F0.reshape(nf,s.ny-2,s.nt-1),0,2)
        if not jac: return R,d
        M=v.shape[2]; c=np.zeros((6,nf,nf,M)); h=1e-30; gi=d['gi']; pn=[-.5]*5+[1.,1.]
        for e in range(nf): c[3,e,e]=pn[e]*gi[2,2]; c[5,e,e]=pn[e]*gi[1,1]; c[4,e,e]=2*pn[e]*gi[1,2]
        km={0:0,2:1,1:2}  # new order index -> old order index  (0:f, 1:f_s->old 2, 2:f_z->old 1)
        CH=300
        for b in range(0,M,CH):
            sl=slice(b,b+CH); vc=v[:,:,sl].astype(complex); Ps=[[k[sl] for k in f] for f in P]; rf=(s.ref[0][...,sl],s.ref[1][...,sl])
            for k,ko in ((0,0),(1,2),(2,1)):
                for f in range(nf): vc[k,f]+=1j*h; c[ko,:,f,sl]=eqsG(Ps,vc,s.q,s.De,rf)[0].imag/h; vc[k,f]-=1j*h
        return R,d,c.reshape(6,nf,nf,s.ny-2,s.nt-1)
if __name__=='__main__':
    rng=np.random.default_rng(1); g=G3(10,ygrid(15),5,5.5); U=g.ads()+.05*rng.random(g.shape); U[...,6]+=.2; U[[0,-1]]=g.dbc(1.)[[0,-1]]; U[:,0]=g.dbc(1.)[:,0]
    A=g.F(U,1.)[0]; g.setref(g.ads()); print('same as AdS ref',np.abs(g.F(U,1.)[0]-A).max()); V=g.ads()+.05*rng.random(g.shape); V[[0,-1]]=g.dbc(1.)[[0,-1]]; V[:,0]=g.dbc(1.)[:,0]; g.setref(V)
    R,d,c=g.F(U,1.,True); X=rng.random(g.shape); e=1e-6; JX=(g.F(U+e*X,1.)[0]-g.F(U-e*X,1.)[0])/2/e; nb=g.nt*nf; Y=np.zeros(g.n)
    for i in range(g.ny):
        for j,B in g.rowblocks(c,i): Y[i*nb:i*nb+nb]+=B@X.ravel()[j*nb:j*nb+nb]
    print('jac',np.abs(Y-JX.ravel()).max()/np.abs(Y).max())
