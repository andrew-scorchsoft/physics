"""Independent route at the Kaehler-Einstein point: Martin-Reall (0810.2707) spectrum from Laplacians on SU(3)/T^2.
Uses only d, d^dagger, J, Lichnerowicz operators; no reduced action."""
import numpy as np
from flag import *
np.set_printoptions(linewidth=150,precision=10,suppress=True)
F=Flag(2.,2.); c2=2/F.L2; c=sqrt(c2); print('c^2=',c2,' Ric/2c^2=',np.diag(F.Ric)/(2*c2),' b_N')
a=F.a2
Jm=np.zeros((6,6))                      # J=a1^2 j1+a2^2 j2-a3^2 j3 (closed since coefficients sum to zero); orthonormal comps:
for (i,j,s) in [(0,1,1),(2,3,-1),(4,5,-1)]: Jm[i,j]=s; Jm[j,i]=-s
def coord(basis): 
    A=np.array([b.ravel() for b in basis]); n=(A**2).sum(1)
    return lambda t:(A@t.ravel())/n
from math import factorial
basis=[F.equiv(form_tensors(p)) for p in range(5)]
for p in range(5):
    for i in range(len(basis[p])): basis[p][i]=basis[p][i]*sqrt(factorial(p)/ (basis[p][i]**2).sum())
co=[coord(b) for b in basis]
d=[np.array([co[p+1](F.d(b)) for b in basis[p]]).T for p in range(4)]
print('d^2:',[np.abs(d[p+1]@d[p]).max() for p in range(3)])
tJ=F.d(Jm[...,None]*np.ones(1)) if False else None
# dJ=0 and G = c J^J check with trivial rep
T=Flag(2.,2.,rep='triv'); dJ=T.d(Jm[...,None]); print('dJ',np.abs(dJ).max())
JJ=np.einsum('ab,cd->abcd',Jm,Jm); JJ=2*(JJ-np.einsum('abcd->acbd',JJ)+np.einsum('abcd->acdb',JJ))  # (J^J)_{abcd}
JJ=2*(np.einsum('ab,cd->abcd',Jm,Jm)-np.einsum('ac,bd->abcd',Jm,Jm)+np.einsum('ad,bc->abcd',Jm,Jm))
r=(F.G*JJ).sum()/(JJ*JJ).sum(); print('G=r J^J, r=',r,'c=',c,'resid',np.abs(F.G-r*JJ).max())
Lap=[None]*4
for p in range(4):
    L=d[p].T@d[p]
    if p>0: L=L+d[p-1]@d[p-1].T
    Lap[p]=L
# type operator: derivation action of J on forms,  eigenvalue i(p-q)
def Jder(t):
    r=t.ndim-1; o=np.zeros_like(t)
    for ax in range(r): o+=np.moveaxis(np.einsum('ab,b...->a...',Jm,np.moveaxis(t,ax,0)),0,ax)
    return o
JD=[np.array([co[p](Jder(b)) for b in basis[p]]).T for p in range(4)]
def restr(p,mats,k2):
    """eigenvalues of Laplacian on ker(mats) with (p-q)^2=k2"""
    A=[m for m in mats]+[JD[p]@JD[p]+k2*np.eye(len(basis[p]))]
    P=null_space(np.vstack(A),rcond=1e-9)
    if P.shape[1]==0: return np.array([]),P
    M=P.T@Lap[p]@P; leak=np.abs(Lap[p]@P-P@M).max(); assert leak<1e-9,leak
    ev,v=np.linalg.eigh(M); return ev,P@v
Tr2=np.array([co[0](np.einsum('ab,abv->v',Jm,b)) for b in basis[2]]).T
Tr3=np.array([co[1](np.einsum('ab,abcv->cv',Jm,b)) for b in basis[3]]).T
dd=lambda p:d[p-1].T
lam0=np.linalg.eigvalsh(Lap[0])
# (1,0) transverse means both dagger pieces vanish: d^dag v=0 and d^dag(Jv)=0
lam1,_=restr(1,[dd(1),dd(1)@JD[1]],1)
lam11,V11=restr(2,[Tr2,dd(2)],0)
lam20,_=restr(2,[Tr2,dd(2)],4)
lam21,_=restr(3,[Tr3,dd(3),dd(3)@JD[3]],1)
lam30,_=restr(3,[Tr3,dd(3)],9)
# transverse anti-hermitian tensors: h_{ab} J J = -h ; traceless automatically
H=F.equiv(sym_tensors()); Hm=np.array([h.ravel() for h in H])
def lich(h):
    n=F.nab(F.nab(h)); 
    dv=np.einsum('aab v->bv'.replace(' ',''),F.nab(h)); t=np.einsum('aav->v',h)
    # Delta_L h = 2 dRic + nab_a nab^c h_cb + nab_b nab^c h_ca - nab nab t   (definition of dRic)
    nd=F.nab(dv); gt=F.nab(F.nab(t))
    nn=F.nab(F.nab(h))
    dR2=np.einsum('cabcv->abv',nn)+np.einsum('cbacv->abv',nn)-np.einsum('ccabv->abv',nn)-gt
    return dR2-nd-np.swapaxes(nd,0,1)+gt
LH=np.array([Hm@lich(h).ravel() for h in H]).T
cons=[]
for h in H:
    dv=np.einsum('aabv->bv',F.nab(h)); ah=np.einsum('am,bn,mnv->abv',Jm,Jm,h)+h
    cons.append(np.concatenate([dv.ravel(),ah.ravel()]))
P=null_space(np.array(cons).T,rcond=1e-9); lamT=np.linalg.eigvalsh(P.T@LH@P) if P.shape[1] else np.array([])
if P.shape[1]: print('leak',np.abs(LH@P-P@(P.T@LH@P)).max())
for n,l in [('0',lam0),('(1,0)',lam1),('(1,1)',lam11),('(2,0)',lam20),('(2,1)',lam21),('(3,0)',lam30),('AH Delta_L',lamT)]: print('lambda',n,'/c^2 =',l/c2)
# generic-table prediction (Table 3 of 0810.2707, all entries)
def scal(l): return [l+4,l+6+sqrt((l+6)**2-l*(l-4)),l+6-sqrt((l+6)**2-l*(l-4))]
tab=[]; phys=[]
for l in lam0/c2:
    x=scal(l); tab+=x; phys+=x[:2] if abs(l-4)<1e-9 else x      # at lambda=4c^2 nabla_a nabla_b Y=0: V_- has no harmonic
for l in lam1/c2:
    x=[(sqrt(l+1)+1)**2,(sqrt(l+1)-1)**2]; tab+=x; phys+=x[:1] if abs(l-8)<1e-9 else x  # at lambda_1=8c^2 nabla_(a V_b)=0
rest=[]
for l in lam11/c2: rest+=[l+2+sqrt(16*l+4),l+2-sqrt(16*l+4)]
rest+=list(lam20/c2)+list(lam21/c2)+list(lamT/c2-4)
tab=np.sort(np.array(tab+rest))*2; phys=np.sort(np.array(phys+rest))*2
print('M-R table as printed: ',len(tab),'\n',tab)
ev=np.sort(Quad(F).physical()*F.L2); print('reduced action: ',len(ev),'\n',ev)
print('M-R minus modes whose harmonic vanishes: max diff',np.abs(phys-ev).max())
# check the two vanishing statements: norms of the anti-hermitian part of nabla_(m V_n)
def AH(h): return 0.5*(h-np.einsum('am,bn,mnv->abv',Jm,Jm,h))
l0,v0=np.linalg.eigh(Lap[0])
for k in range(2):
    Y=sum(v0[i,k]*basis[0][i] for i in range(2)); print('scalar lambda/c2',l0[k]/c2,'|AH nab nab Y|^2/(lam(lam-4c2))',(AH(F.nab(F.nab(Y)))**2).sum(),l0[k]*(l0[k]-4*c2)/2)
l1,V1=restr(1,[dd(1),dd(1)@JD[1]],1)
for k in range(V1.shape[1]):
    v=sum(V1[i,k]*basis[1][i] for i in range(6)); n=F.nab(v); print('vector lambda1/c2',l1[k]/c2,'|AH sym nab V|^2',(AH(n+np.swapaxes(n,0,1))**2).sum())
print('lowest: %.13f   30-6 sqrt33 = %.13f'%(ev[0],30-6*sqrt(33)),' lambda_(1,1)/c^2 = %.13f  9-sqrt33 = %.13f'%(lam11[0]/c2,9-sqrt(33)))
