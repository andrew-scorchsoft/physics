"""Kill test 3 on sprinklings, link rule, SJ state. All chances quoted without g^2/n!."""
import sys
from lib import *
def diam(p,c,H):  # smooth window on a diamond of height H centred c
    q=p-c;r=np.linalg.norm(q[:,1:],axis=1);u=(q[:,0]+r)/(H/2);w=(q[:,0]-r)/(H/2)
    return np.where((abs(u)<1)&(abs(w)<1),(np.cos(np.pi*u/2)*np.cos(np.pi*w/2))**2,0)
names=[]
for s in sys.argv[1].split(','):
    N,Rp=map(int,s.split('x'));acc=[]
    for r in range(Rp):
        o={};rng=np.random.default_rng(31000+N*7+r);p,T=sprinkle(N,rng)
        C,n,s2=order(p);R=R_link(C,n);del C,n,s2
        D=R-R.T;Ab,l,V=absD(D);d=Ab.diagonal()/2;W=((Ab+1j*D)/2).astype(np.complex64)
        h,mid=window(p,T);o['w']=d[mid].mean()
        # (a) two windows
        cT=np.array([T/4,0,0,0]);cX=np.array([0,T/4,0,0]);H=T*.49
        t1,t2,x1,x2=[diam(p,c,H) for c in(-cT,cT,-cX,cX)]
        for k in(2,3,4):
            Wk=W**k;P=lambda a,b:(a@Wk@b).real
            o[f'a_time_cross{k}']=2*P(t1,t2)/(P(t1,t1)+P(t2,t2));o[f'a_space_cross{k}']=2*P(x1,x2)/(P(x1,x1)+P(x2,x2))
            rad=abs(p[:,0])+np.linalg.norm(p[:,1:],axis=1)
            for f in(.5,.7,.85,1.):
                b=(rad<f*T/2).astype(float);o[f'a_sharp{k}_f{f}']=P(b,b)/(b*d**k).sum()
            # split of the non-contact part
            del Wk
        # (c) smooth modes. sign: which of e^{-+iwt} is positive energy in this convention
        for Om in(.5,1.,2.):
            dk=2*np.pi/T*.9;g=np.arange(-int(Om/dk)-1,int(Om/dk)+2)*dk
            K=np.stack(np.meshgrid(g,g,g,indexing='ij'),-1).reshape(-1,3);kk=np.linalg.norm(K,axis=1);K=K[(kk<Om)&(kk>0)];kk=np.linalg.norm(K,axis=1)
            if len(K)==0:continue
            best=None
            for sg in((1,-1) if Om==.5 or 'sgn' not in dir() else (sgn,)):
                F=np.exp(1j*(p[:,1:]@K.T+sg*p[:,0][:,None]*kk));G=W@F;val=np.einsum('ij,ij->',F.conj(),G).real
                if best is None or val>best[0]:best=(val,sg,F,G)
            _,sgn,F,G=best;M=F.conj().T@G;e,U=np.linalg.eigh((M+M.conj().T)/2);kp=e>1e-6*e.max();X=(G@U[:,kp])/np.sqrt(e[kp])
            o[f'c_nmodes{Om}']=len(K);o[f'c_wOm_over_cont{Om}']=(abs(X)**2).sum(1)[mid].mean()/(Om**2/8/np.pi**2)
            Y=h[:,None]*X
            for k in(3,4):
                Wk=W**(k-1);Q=np.einsum('ij,ij->',Y.conj(),Wk.conj()@Y).real;tot=(h@(Wk*W)@h).real
                o[f'c_share{k}_Om{Om}']=Q/tot;o[f'c_rate{k}_Om{Om}']=Q/(h@h);o[f'c_vs_volrule{k}_Om{Om}']=Q/((h*h*d**(k-1)).sum()*Om**2/8/np.pi**2);del Wk
        # SJ bands by eigenvalue
        for c in(.1,.2):
            kp=l>c*T;Pm=V[:,kp];AbB=(Pm*l[kp])@Pm.T;DB=Pm@(Pm.T@D);WB=((AbB+1j*DB)/2).astype(np.complex64);o[f'c_SJnum_{c}']=kp.sum()/2
            for k in(3,4):o[f'c_SJshare{k}_lam>{c}T']=(h@(W**(k-1)*WB)@h).real/(h@(W**k)@h).real
            o[f'c_SJ_w_{c}']=AbB.diagonal()[mid].mean()/2
        del V,AbB,DB,WB,Pm
        # free field: spectral density at smooth test functions, per unit norm
        k0=1.
        def S(om,q,win=h):
            f=win*np.exp(1j*(p[:,1:]@np.array(q)+sgn*om*p[:,0]));return (f.conj()@W@f).real/(win@win)
        dirs=[(1,0,0),(0,1,0),(0,0,1)]
        o['free_on+']=np.mean([S(k0,np.array(q)*k0) for q in dirs]);o['free_on-']=np.mean([S(-k0,np.array(q)*k0) for q in dirs])
        o['free_neg_rest_om2']=S(-2.,(0,0,0));o['free_pos_rest_om2']=S(2.,(0,0,0));o['free_space_k2']=np.mean([S(0,np.array(q)*2.) for q in dirs])
        # (b) second field, later points only. phi^3 glow in an early window he, order g^2, exact in-in
        he=diam(p,np.array([-.2*T,0,0,0]),.5*T);t0=.05*T;rr=np.linalg.norm(p[:,1:],axis=1);tt=p[:,0]
        hl=np.where((tt>t0)&(rr<T/2-tt),(np.sin(np.pi*(tt-t0)/(T/2-t0))*np.cos(np.pi*rr/2/np.maximum(T/2-tt,1e-9)))**2,0)
        ReW=W.real;RH=R*he[None,:];noise=.5*(RH@(W**2))@RH.T
        X2=(RH@(R*ReW))*he[None,:];Z=X2@W;dW=noise+Z+Z.conj().T;del X2,Z
        con=(RH*(.5*d**2)[None,:])@RH.T;con=con.real;hh=hl@hl
        o['b_psi1_base']=(hl@(W*W)@hl).real/hh;o['b_psi1_exc']=(hl@(dW*W)@hl).real/hh;o['b_psi1_volrule']=(hl@(con*W)@hl).real/hh
        o['b_psi2_base']=(hl@(W**3)@hl).real/hh;o['b_psi2_exc']=(hl@(dW*W**2)@hl).real/hh;o['b_psi2_volrule']=(hl@(con*W**2)@hl).real/hh
        for E in(1.,2.):   # cold smooth detector with gap E at rest, spread smoothly over the late window
            f=hl*np.exp(-1j*sgn*E*p[:,0]);o[f'b_smooth_base_E{E}']=(f.conj()@W@f).real/hh;o[f'b_smooth_exc_E{E}']=(f.conj()@dW@f).real/hh;o[f'b_smooth_volrule_E{E}']=(f.conj()@con@f).real/hh
        # smooth on-shell detector: absorbs quanta with |k|=1
        v=[]
        for q in dirs:
            f=hl*np.exp(1j*(p[:,1:]@np.array(q)*1.-sgn*1.*p[:,0]));v.append([(f.conj()@M@f).real/hh for M in(W,dW,con)])
        o['b_shell_base'],o['b_shell_exc'],o['b_shell_volrule']=np.mean(v,0)
        acc.append(o);names=list(o)
        del W,Ab,D,R,dW,noise,con,RH,ReW
    print(f"== N={N} T={T:.2f} runs={Rp} sgn={sgn}")
    for k in names:
        v=[a[k] for a in acc if k in a];print(f"   {k:26s} {np.mean(v):.4e} +- {np.std(v)/max(1,len(v)-1)**.5:.1e}")
    sys.stdout.flush()
