
# gauge-vector sector (generator xi of h=L_xi g, a=A.xi+theta left out) on the ln R, z/R grid with the same gauge condition and damping
from ko import *
class VK(KO):
    def __init__(o,bg,Ns,Nx,m,smin,smax,eps,kap,wR=1.5,p=3,**k):
        op.ONLYV[0]=1
        Op.__init__(o,bg,Ns,Nx,m,smin=smin,smax=smax,eps=eps,kap=kap,wR=wR,p=p,verb=False);op.ONLYV[0]=0
        B=o.B;g,dg,dd=B[:3];gi,G,dG,dgi=gamma(g,dg,dd);R=o.R;M=len(R);one=np.zeros((6,M));one[0]=1
        tr=es('aabm->bm',G);Ric=es('cabcm->abm',dG)-es('ccabm->abm',dG)+es('cm,cabm->abm',tr,G)-es('dcam,cdbm->abm',G,G)
        Gc=es('bcm,ebcm->em',gi,G);al=.5*dg[0,0]/g[0,0];dal=.5*dd[0,0]/g[0,0]-.5*es('am,bm->abm',dg[0,0],dg[0,0])/g[0,0]**2
        if len(o.ref)>9: al,_=o.ref[9](al,dal)
        ww=o.ref[10][0] if len(o.ref)>10 else 1.;au=es('abm,bm->am',gi,al);nt=-1/g[0,0]
        def eqv(t):
            v,d1,d2=t;w=d1-es('eabm,em->abm',G,v);dw=d2-es('eabcm,em->abcm',dG,v)-es('eabm,ecm->abcm',G,d1)
            N=dw-es('ecam,ebm->abcm',G,w)-es('ecbm,aem->abcm',G,w)
            r=es('bcm,abcm->am',gi,N)+es('abm,bcm,cm->am',Ric,gi,v);h=w+es('abm->bam',w);r=r.copy()
            if SYM_(): 
                r=r-nt*al*h[0,0];r[0]-=2*es('im,im->m',au,h[0]);r=r-op.DAMP[0]*nt*ww*h[0]*np.array([.5,1,1,1])[:,None]
            return r
        K=np.zeros((10,4,4,M),complex);nm=['t','s','+','-']
        Z=np.zeros(M);th=np.arcsin(o.rho*0+np.clip(2*o.rho/2,0,1));c=o.sc_R/R;si=np.sqrt(1-c*c);Rj=o.Rj;sj=np.array([si,Z,c,Z,Z,-si]);cj=np.array([c,Z,-si,Z,Z,-c]);iz=jm(jp(Rj,-1),jp(cj,-1))
        f1={'t':{0:one+0j},'s':{1:Rj+0j},'+':{2:Rj+0j,3:1j*jm(Rj,sj)},'-':{2:Rj+0j,3:-1j*jm(Rj,sj)}}
        for f,n in enumerate(nm):
            w_=one if powr(('A'+n),m)==0 else jp(sj,float(powr('A'+n,m)))
            comp={k:jm(jm(jm(v,w_+0j),iz),jp(one+jm(Rj,Rj)/9.,wR)+0j) for k,v in f1[n].items()}
            for k in range(10):
                v=np.zeros((4,M),complex);d1=np.zeros((4,4,M),complex);d2=np.zeros((4,4,4,M),complex);U=o.ujets(k)
                for c_,j in comp.items(): a_,b_,cc=o.prod(j,U);v[c_]+=a_;d1[c_]+=b_;d2[c_]+=cc
                r=eqv((v,d1,d2))
                for e,ne in enumerate(nm): K[k,e,f]=sum(x*r[a] for a,x in o.V[ne].items())
        o.imag=np.abs(K.imag).max()/np.abs(K).max();K=K.real;K=K/np.maximum(np.abs(K[4:]).max((0,2)),1e-300)[None,:,None]
        if m==0:
            T=np.zeros((4,3));T[0,0]=T[1,1]=T[2,2]=T[3,2]=1;L=np.array([[1,0,0,0],[0,1,0,0],[0,0,.5,.5]]);K=es('ei,kijm,jf->kefm',L,K,T);o.names=['At','As','A+']
        else: o.names=['At','As','A+','A-']
        o.K=K;o.nf=K.shape[1];o.gs=np.zeros((o.nf,M));o.gx=0*o.gs;o.Gs=np.zeros((Ns,Ns));o.Fx=np.zeros((Nx,Nx))
        L=slice((Ns-1)*Nx,Ns*Nx);o.K[:,:,:,L]=0;I_=np.eye(o.nf)[:,:,None];h1=(R*R/np.sqrt(R*R+9.))
        o.K[1][:,:,L]=I_*(R-h1)[L];o.K[2][:,:,L]=I_*np.ones(Nx);o.stencil()
def SYM_(): return op.SYM[0]
def vroots(f,N,m,kw,sh,k=12):
    kw=dict(kw);op.SYM[0]=kw.pop('sym',0);op.DAMP[:]=kw.pop('damp',[0.,0.]);op.CUT[:]=(kw.pop('cut',[0.,.4,1.])+[0])[:4];ads=kw.pop('ads',0);b=Bg(f if '/' in f else D_+f+'.npz')
    if ads: b.u=0*b.u;b.J=0*b.J
    d=dict(smin=-2.5,smax=5.5,wR=1.5,kap=4.,eps=.08);d.update(kw);o=VK(b,N[0],N[1],m,**d);print('## VECTOR',f,N,m,kw,op.DAMP,'ads' if ads else '','imag %.0e'%o.imag)
    for s in sh:
        s=s if complex(s).imag else complex(s).real
        l,V=eigs_near(o,s,k);print('  shift',s,'covers %.2f'%abs(l-s).max(),np.array2string(np.array(sorted([x for x in l if x.real>.004 and x.imag>-1e-9],key=lambda x:-x.real)),precision=3),flush=True)
if __name__=='__main__': exec(sys.argv[1])
