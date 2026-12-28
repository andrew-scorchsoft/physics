"""Independent check of claim 3 (Law 4). 1+1 dimensions, periodic box, exact time evolution
in a truncated Fock space. H = H0 + xi*s(t)*J, J = int dx :phi1^2::phi2^2:, xi = +-sqrt(lam) with equal odds.
s(t) switches on and off smoothly (Gaussian). Nothing here uses the first-order formula.
"""
import numpy as np, itertools, math
from scipy.sparse import coo_matrix, diags
m1,m2,Lb=1.0,2.0,6.0
NM=2; modes=list(range(-NM,NM+1)); nm=len(modes)
kk=2*np.pi/Lb
def w(m,n): return math.sqrt(m*m+(kk*n)**2)
W1=[w(m1,n) for n in modes]; W2=[w(m2,n) for n in modes]
def occs(maxn):
    for n in range(maxn+1):
        for c in itertools.combinations_with_replacement(range(nm),n):
            o=[0]*nm
            for i in c:o[i]+=1
            yield tuple(o)
def basis(P,par,maxt):
    B=[]
    A=list(occs(maxt))
    for a in A:
        if sum(a)%2!=par[0]: continue
        for b in A:
            if sum(b)%2!=par[1] or sum(a)+sum(b)>maxt: continue
            if sum((x+y)*n for x,y,n in zip(a,b,modes))==P: B.append((a,b))
    return B
def phi2(o,Wm):
    """terms of :phi^2:_q acting on occupation o -> list (o', q change, amp)."""
    out={}
    def add(o2,dq,amp): out[(tuple(o2),dq)]=out.get((tuple(o2),dq),0)+amp
    for i in range(nm):
        for j in range(nm):
            c=1/(2*Lb*math.sqrt(Wm[i]*Wm[j]))
            l=list(o)                       # a_i a_j
            if l[j]>0:
                f=math.sqrt(l[j]); l[j]-=1
                if l[i]>0:
                    f2=f*math.sqrt(l[i]); l2=l[:]; l2[i]-=1; add(l2,-(modes[i]+modes[j]),c*f2)
                l3=l[:]; l3[i]+=1; add(l3,modes[i]-modes[j],2*c*f*math.sqrt(l3[i]))  # 2 a+_i a_j
            l=list(o); l[j]+=1; f=math.sqrt(l[j]); l[i]+=1; f*=math.sqrt(l[i]); add(l,modes[i]+modes[j],c*f)
    return out
def build(P,par,maxt):
    B=basis(P,par,maxt); ix={b:i for i,b in enumerate(B)}
    E=np.array([sum(x*y for x,y in zip(a,W1))+sum(x*y for x,y in zip(b,W2)) for a,b in B])
    c1={};c2={};R=[];C=[];V=[]
    for (a,b),i in ix.items():
        if a not in c1:c1[a]=phi2(a,W1)
        if b not in c2:c2[b]=phi2(b,W2)
        by={}
        for (b2,d),v in c2[b].items(): by.setdefault(d,[]).append((b2,v))
        for (a2,d),v in c1[a].items():
            for b2,u in by.get(-d,[]):
                j=ix.get((a2,b2))
                if j is not None: R.append(j);C.append(i);V.append(v*u*Lb)
    J=coo_matrix((V,(R,C)),shape=(len(B),)*2).tocsr()
    assert abs(J-J.T).max()<1e-12
    return B,ix,E,J
def run(E,J,psi,xi,T=8.0,dt=0.01):
    """interaction picture final state, Strang split with exp of J by Taylor"""
    t=-5*T; psi=psi.astype(complex)
    n=int(round(10*T/dt)); ph=np.exp(-1j*E*dt/2); psi=np.exp(-1j*E*t)*psi
    for k in range(n):
        tm=t+(k+.5)*dt; g=xi*math.exp(-tm*tm/(2*T*T))*dt
        psi=ph*psi; term=psi; acc=psi.copy()
        for q in range(1,6):
            term=(-1j*g/q)*(J@term); acc=acc+term
        psi=ph*acc
    return np.exp(1j*E*(t+n*dt))*psi
def occ(*l):
    o=[0]*nm
    for n in l:o[modes.index(n)]+=1
    return tuple(o)
z=occ()
def report(name,P,par,maxt,vecs,lams=(0.02,0.005)):
    B,ix,E,J=build(P,par,maxt)
    psi=np.zeros(len(B)); 
    for (a,b),c in vecs.items(): psi[ix[(a,b)]]=c
    psi/=np.linalg.norm(psi)
    for lam in lams:
        o=[run(E,J,psi,s*math.sqrt(lam)) for s in (1,-1)]
        leave=np.mean([1-abs(np.vdot(psi,x))**2 for x in o])
        print(f"{name:34s} dim {len(B):6d} lam {lam:.3f}  P(changed)/lam = {leave/lam:.3e}",end="")
        if len(vecs)==2:
            i,j=[ix[k] for k in vecs]
            r=np.mean([x[i]*np.conj(x[j]) for x in o]); r0=psi[i]*psi[j]
            lk=np.mean([1-sum(abs(x[k])**2 for k in (i,j)) for x in o])
            print(f"  d(coherence)/lam = {(r-r0)/lam:.4f}  leak/lam={lk/lam:.1e}",end="")
        print()
report("vacuum",0,(0,0),4,{(z,z):1})
report("one particle of 1, p=0",0,(1,0),5,{(occ(0),z):1})
report("one particle of 1, p=1",1,(1,0),5,{(occ(1),z):1})
report("one of each, (1,-1)",0,(1,1),4,{(occ(1),occ(-1)):1})
print("two 1s, total energy", 2*W1[2],2*W1[3],"threshold for a pair of 2:",2*m2)
report("two 1s: (0,0)+(1,-1), 2 absent",0,(0,0),6,{(occ(0,0),z):1,(occ(1,-1),z):1})

# second method: second-order energy shifts by a sum over states, self-energies and vacuum taken off
def shift(P,par,maxt,st):
    B,ix,E,J=build(P,par,maxt); i=ix[st]; v=np.asarray(J[:,i].todense()).ravel()
    deg=abs(E-E[i])<1e-9
    print("   first-order diagonal",v[i],"  coupling to other states of equal energy",abs(v[deg]).max())
    return -sum(v[~deg]**2/(E[~deg]-E[i]))
e0=shift(0,(0,0),4,(z,z)); s0=shift(0,(1,0),5,(occ(0),z)); s1=shift(1,(1,0),5,(occ(1),z))
a=shift(0,(0,0),6,(occ(0,0),z)); b=shift(0,(0,0),6,(occ(1,-1),z))
T=8.0; I=math.sqrt(math.pi)*T
print("energy shift / lam: vacuum %.5f, one particle (less vacuum) %.5f %.5f"%(e0,s0-e0,s1-e0))
ia=a-2*s0+e0; ib=b-2*s1+e0
print("interaction of two 1s with species 2 absent / lam: (0,0) %.5f   (1,-1) %.5f"%(ia,ib))
print("predicted d(coherence)/lam = %.4fj ; part from the 1-1 interaction alone = %.4fj"%(-(a-b)*I/2,-(ia-ib)*I/2))
