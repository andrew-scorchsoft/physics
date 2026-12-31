"""A-posteriori check only (couplings were NOT fitted to this): do the cubic couplings admit 8 supercharges
together with S_bos=-2Tr[chi,chi]^2-Tr[chi,a]^2+Tr chi wbar w chi + (1/16) Tr P^cP^c ?  C=1, k=2, natural colour order.
Linear solve for transformation coefficients: conditions O(f b^3) and O(f^3)."""
import numpy as np, itertools
from cubic import Sig,Sib,sg,sgb,tau
k=2; rng=np.random.default_rng(2)
cr=lambda *s: rng.normal(size=s)+1j*rng.normal(size=s)
def up(l,sd=1): return sd*np.stack([l[1],-l[0]])       # psi^{ad} from psi_{ad}
def lowu(t,su=1): return su*np.stack([-t[1],t[0]])     # th_al from th^al
def rb(): return dict(x=cr(6,k,k),a=cr(4,k,k),w=cr(2,1,k),v=cr(2,k,1))         # v=wbar_{ad} lower
SH=dict(l=(2,4,k,k),t=(2,4,k,k),m=(4,1,k),b=(4,k,1)); NF=sum(int(np.prod(s)) for s in SH.values())
def unpack(f):
    o={};i=0
    for n,s in SH.items(): m=int(np.prod(s)); o[n]=f[i:i+m].reshape(s); i+=m
    return o
def pack(d): return np.concatenate([d[n].reshape(-1) for n in SH])
def asl(a): return np.einsum('mij,mkl->ijkl',sg,a)       # a_{al ad}
def Sf(c,b,f,g,sd=1,su=1):
    """ordered bilinear form f(left) g(right)"""
    x,a,w,v=b['x'],b['a'],b['w'],b['v']; lu=up(g['l'],sd); A=asl(a); tl=lowu(g['t'],su); s=0
    s+=c['ll']*(np.einsum('aAB,dAij,ajk,dBki->',Sib,f['l'],x,lu)-np.einsum('aAB,dAij,dBjk,aki->',Sib,f['l'],lu,x))
    s+=c['tt']*(np.einsum('aAB,dAij,ajk,dBki->',Sig,f['t'],x,tl)-np.einsum('aAB,dAij,dBjk,aki->',Sig,f['t'],tl,x))
    s+=c['a']*(np.einsum('eAij,edjk,dAki->',f['t'],A,lu)-np.einsum('edij,eAjk,dAki->',A,f['t'],lu))
    s+=c['m']*np.einsum('aAB,Aiu,Buj,aji->',Sig,f['b'],g['m'],x)
    s+=c['1']*np.einsum('Aiu,duj,dAji->',f['b'],w,lu)+c['2']*np.einsum('diu,Auj,dAji->',v,f['m'],lu)
    return s
def P(b,kap,sd=1):      # traceless P^{ad}_{bd}, k x k
    vu=up(b['v'],sd); W=np.einsum('diu,euj->deij',vu,b['w'])
    ab=np.einsum('mij,mkl->ijkl',sgb,b['a']); W2=np.einsum('dAij,Aejk->deik',ab,asl(b['a']))
    X=W+kap*W2; return X-np.einsum('de,ccij->deij',np.eye(2),X)/2, W-np.einsum('de,ccij->deij',np.eye(2),W)/2, W2-np.einsum('de,ccij->deij',np.eye(2),W2)/2
def Sb(b,kap,q=1/16.,sd=1):
    x,a=b['x'],b['a']; s=0
    cm=lambda A,B:A@B-B@A
    for i in range(6):
        for j in range(6): z=cm(x[i],x[j]); s-=2*np.trace(z@z)
        for m in range(4): z=cm(x[i],a[m]); s-=np.trace(z@z)
        s+=np.trace(x[i]@sum(up(b['v'],sd)[d]@b['w'][d] for d in(0,1))@x[i])
    p=P(b,kap,sd)[0]; return s+2*q*np.einsum('deij,edji->',p,p)
def dB(xi,f,sd=1,su=1):
    """boson variations; list of 4 separate structures. xi[ad,A] lower"""
    z=lambda: dict(x=np.zeros((6,k,k),complex),a=np.zeros((4,k,k),complex),w=np.zeros((2,1,k),complex),v=np.zeros((2,k,1),complex))
    L=[z() for _ in range(4)]
    L[0]['x']=np.einsum('aAB,dA,dBij->aij',Sib,xi,up(f['l'],sd))
    # delta a_mu ~ xi^{ad}... sgb_mu^{ad al} th_al xi_ad
    L[1]['a']=np.einsum('mde,dA,eAij->mij',sgb,xi,lowu(f['t'],su))
    L[2]['w']=np.einsum('dA,Auj->duj',xi,f['m']); L[3]['v']=np.einsum('dA,Aiu->diu',xi,f['b']); return L
def dF(xi,b,sd=1,su=1):
    x=b['x']; xu=up(xi,sd); z=lambda:{n:np.zeros(s,complex) for n,s in SH.items()}; L=[z() for _ in range(6)]
    cx=np.einsum('aij,bjk->abik',x,x); cx=cx-cx.transpose(1,0,2,3)
    L[0]['l']=np.einsum('aAB,bBC,abij,dC->dAij',Sig,Sib,cx,xi) if False else np.einsum('aAB,bBC,abij,dC->dAij',Sig,Sib.transpose(0,1,2),cx,xi)
    _,W,W2=P(b,1,sd)
    # delta lam_{ad A} ~ xi_{bd A} P^{bd}_{ad}
    L[1]['l']=np.einsum('eA,edij->dAij',xi,W); L[2]['l']=np.einsum('eA,edij->dAij',xi,W2)
    A=asl(b['a']); c=np.einsum('aij,edjk->aedik',x,A)-np.einsum('edij,ajk->aedik',A,x)
    r=np.einsum('aAB,aedij,dB->eAij',Sib,c,xu)      # th_al^A lower
    L[3]['t']=su*np.stack([r[1],-r[0]])             # th^al : th^1=th_2, th^2=-th_1
    L[4]['m']=np.einsum('aAB,duj,ajk,dB->Auk',Sib,b['w'],x,xu)
    L[5]['b']=np.einsum('aAB,aij,dju,dB->Aiu',Sib,x,b['v'],xu); return L
def grad(b,dbs,kap,q,sd):
    out=[]
    for d in dbs:
        h=1e-3; f=lambda t: Sb({n:b[n]+t*d[n] for n in b},kap,q,sd)
        # exact for quartic polynomials (5-pt stencil)
        out.append((f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h))
    return out
def system(c,kap,q=1/16.,sd=1,su=1,nb=2):
    rows=[]
    for _ in range(nb):
        b=rb(); xi=cr(2,4)
        E=np.eye(NF); Fd=[unpack(pack(d)) for d in dF(xi,b,sd,su)]
        for p in range(NF):
            e=unpack(E[p].astype(complex))
            rows.append(grad(b,dB(xi,e,sd,su),kap,q,sd)+[Sf(c,b,y,e,sd,su)-Sf(c,b,e,y,sd,su) for y in Fd])
        # O(f^3)
        for _ in range(12):
            fs=[unpack(cr(NF)) for _ in range(3)]; r=np.zeros(4,complex)
            for p in itertools.permutations(range(3)):
                sgn=np.linalg.det(np.eye(3)[list(p)]); 
                for j,d in enumerate(dB(xi,fs[p[0]],sd,su)): r[j]+=sgn*Sf(c,d,fs[p[1]],fs[p[2]],sd,su)
            rows.append(list(r)+[0]*6)
    M=np.array(rows); M=M/np.linalg.norm(M,axis=1,keepdims=True).clip(1e-12)
    return M
def nulls(c,kap,**kw):
    u,s,vh=np.linalg.svd(system(c,kap,**kw)); return s, vh[-1].conj()
if __name__=="__main__":
    DER={'ll':-1,'tt':1,'a':1,'m':2,'1':1j,'2':1j}; SWY={'ll':-1,'tt':-1,'a':-1,'m':-2j,'1':1j,'2':1j}
    def show(nm,c,kap,**kw):
        s,v=nulls(c,kap,**kw); full=np.sum(np.abs(v)>1e-6)
        print("%-58s smallest singular values %s  nonzero coeffs in null vec %s"%(nm,np.array2string(s[-3:],precision=2),full if s[-1]<1e-6 else '-'))
        return v
    v=show("derived, kappa=+1",DER,1)
    print("    transformation coefficients",np.round(v/v[2],4))
    show("derived, kappa=-1",DER,-1)
    show("derived with I2->-I2 (c_m=-2), kappa=-1",dict(DER,m=-2),-1)
    show("derived with I2->-I2 (c_m=-2), kappa=+1",dict(DER,m=-2),1)
    show("derived with I1->-I1",dict(DER,tt=-1),1)
    show("printed, uniform raising (sd=-1,su=1), kappa=+1",SWY,1,sd=-1)
    show("printed, uniform raising, kappa=-1",SWY,-1,sd=-1)
    show("printed, c_m -> +2, kappa=+1",dict(SWY,m=2),1,sd=-1)
    show("printed, c_ll->-iC,c_tt->-i,c_a->-i (Psi terms times i), k=+1",dict(SWY,ll=-1j,tt=-1j,a=-1j),1,sd=-1)
    show("printed, c_ll->+iC,c_tt->+i,c_a->+i, k=+1",dict(SWY,ll=1j,tt=1j,a=1j),1,sd=-1)
    show("derived, P^2 coefficient 1/8 instead of 1/16",DER,1,q=1/8.)
