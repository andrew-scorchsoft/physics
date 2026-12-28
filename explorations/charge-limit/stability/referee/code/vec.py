# gauge/constraint vector sector: box v_a + R_ab v^b = 0 on the background, same grid and slices as Op2
from ev import *
SY=1
class VecOp(Op2):
    def __init__(o,*a,**k):
        super().__init__(*a,**k);B=o.B;g,dg,dd=B[:3];gi,G,dG,dgi=gamma(g,dg,dd)
        tr=es('aabm->bm',G);Ric=es('cabcm->abm',dG)-es('ccabm->abm',dG)+es('cm,cabm->abm',tr,G)-es('dcam,cdbm->abm',G,G)
        Gc=es('bcm,ebcm->em',gi,G)
        S0=2*o.bg.z0/((1-o.X)**2+o.Y**2)
        # w_ab=d_b v_a - G^e_ab v_e ; d_c w_ab ; nabla_c nabla_b v_a
        def eqv(t):
            v,d1,d2=t   # v[a], d1[a,b]=d_b v_a, d2[a,b,c]
            w=d1-es('eabm,em->abm',G,v);dw=d2-es('eabcm,em->abcm',dG,v)-es('eabm,ecm->abcm',G,d1)
            N=dw-es('ecam,ebm->abcm',G,w)-es('ecbm,aem->abcm',G,w)
            r=es('bcm,abcm->am',gi,N)+es('abm,bcm,cm->am',Ric,gi,v)
            if SY:
                al=.5*dg[0,0]/g[0,0];au=es('abm,bm->am',gi,al);h=w+es('abm->bam',w);r=r.copy()
                r=r-(-1/g[0,0])*al*h[0,0]; r[0]-=2*es('im,im->m',au,h[0])
            return r
        M=len(o.X);n0=o.names0 if o.m==0 else o.names;K=np.zeros((10,4,4,M),complex);nm=['At','As','A+','A-'];Y=o.Y
        V=[{0:S0+0j},{1:1+0j*Y},{2:.5+0j*Y,3:-.5j/Y},{2:.5+0j*Y,3:.5j/Y}]
        for f,n in enumerate(nm):
            for k in range(10):
                v=np.zeros((4,M),complex);d1=np.zeros((4,4,M),complex);d2=np.zeros((4,4,4,M),complex)
                for c,j in o.comps[n].items(): a_,b_,c_=o.prod(j*1.,o.UJ[k]);v[c]+=a_;d1[c]+=b_;d2[c]+=c_
                r=eqv((v,d1,d2))
                for e in range(4): K[k,e,f]=sum(x*r[a] for a,x in V[e].items())
        K=K.real;K=K/np.maximum(np.abs(K[4:]).max((0,2)),1e-300)[None,:,None]
        if o.m==0:
            T=np.zeros((4,3));T[0,0]=T[1,1]=T[2,2]=T[3,2]=1;L=np.array([[1,0,0,0],[0,1,0,0],[0,0,.5,.5]]);K=es('ei,kijm,jf->kefm',L,K,T);o.names=['t','s','+']
        else: o.names=['t','s','+','-']
        o.K=K;o.nf=K.shape[1]
if __name__=='__main__':
    b=Bg(sys.argv[1] if '/' in sys.argv[1] else D_+sys.argv[1]+'.npz')
    for N in ((40,20,.06),):
        o=VecOp(b,N[0],N[1],0,eps=N[2],verb=False)
        for s in (.6+1.3j,.1,.3+.5j): print(N,s,np.round(eigs_near(o,s,6)[0],4),flush=True)
