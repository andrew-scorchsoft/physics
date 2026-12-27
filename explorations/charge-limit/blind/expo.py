# static source-free perturbations eta^s F(z) about scale-invariant solutions (DeTurck gauge); flags pure gauge modes
from pde import *; from ir import scale_sol
def modes(s,U,a,smax=3.2):
    v=s.jets(U)[:,:,s.it]; z=s.Z[s.it]; n=s.M; h=1e-30; vc=v.astype(complex)
    Mm=[np.zeros((nf,n,nf,n)) for _ in range(3)]; Dz=s.ops[1];I=np.eye(n)
    op={0:(0,I),1:(0,Dz),2:(1,I),3:(0,s.ops[3]),4:(1,Dz),5:(2,I)}
    for k in range(6):
        for f in range(nf):
            vc[k,f]+=1j*h; c=eqs(z,vc,s.q,s.De)[0].imag/h; vc[k,f]-=1j*h
            p,O=op[k]
            for e in range(nf): Mm[p][e,s.it,f,:]+=c[e][:,None]*O[s.it]
    for f in range(nf): Mm[0][f,s.bi,f,s.bi]=1
    N=nf*n; M0,M1,M2=[m.reshape(N,N) for m in Mm]
    A=np.block([[np.zeros((N,N)),np.eye(N)],[-M0,-M1]]); B=np.block([[np.eye(N),np.zeros((N,N))],[np.zeros((N,N)),M2]])
    w,V=sl.eig(A,B); ok=np.isfinite(w)&(abs(w)<smax+1)&(w.real>-smax-1)&(w.real<smax); w=w[ok];V=V[:N,ok]
    out=[]
    for i in np.argsort(w.real):
        # xi of perturbation: complex-step along Re part is awkward for complex w; use linear response of xi via finite difference in jets
        d=V[:,i].reshape(nf,n); lam=w[i]; d=d/np.abs(d).max()
        jv=np.array([d,(Dz@d.T).T,lam*d,(s.ops[3]@d.T).T,lam*(Dz@d.T).T,lam**2*d])[:,:,s.it]
        eps=1e-6; E0,D0=eqs(z,v.astype(complex),s.q,s.De); E1,D1=eqs(z,v+eps*jv,s.q,s.De); E2,D2=eqs(z,v-eps*jv,s.q,s.De)
        # gauge-invariant: delta F2 * dz(Phi or K) - ...
        dF=(D1['F2']-D2['F2'])/2/eps; dK=(D1['Rtr']*0+np.einsum('ab...,ab...->...',D1['g'],D1['gi'])*0)
        def KK(D): 
            from pde import kret
            return kret(D)
        dK=(KK(D1)-KK(D2))/2/eps; K0=KK(D0).real; F0=D0['F2'].real
        dd=lambda y: np.gradient(y,z)
        xi=np.abs((D1['xi2']-D2['xi2'])).max()
        # xi vector itself
        def xiv(D,E): G=D['G']; return G
        inv=np.abs(dF*dd(K0)-dK*dd(F0))[2:-2].max()/ (np.abs(dF).max()*np.abs(dd(K0)).max()+np.abs(dK).max()*np.abs(dd(F0)).max()+1e-30)
        out.append((lam,inv,np.abs(d[6]).max()))
    return out
if __name__=='__main__':
    import sys
    for a,q,De in ((.2,0,2),(.5,0,2),(.65,0,2),(.8,2,2),(1.,2,2),(1.2,2,2),(1.,1.8,2),(.8,4,4)):
        for nz in (18,26):
            s,U=scale_sol(a,q or .01,De,nz,hair=q>0)
            o=modes(s,U,a); print('a',a,'q',q,'De',De,nz,'s:',' '.join('%.4f%+.3fi(%s)'%(l.real,l.imag,'g' if inv<1e-3 else 'P') for l,inv,_ in o if -2.6<l.real<1.6 and abs(l.imag)<8 and l.imag>=-1e-9),flush=True)
