"""P3: for a lift, list the fixed loci of Q8-type R-symmetries (fermion lifts allowed) and count all massless states there."""
import sys, math
from collections import Counter
from search_r import *
from closeB import attempt
def good(c):
    """right-moving spinor lift normalises that of the orbifold group with the same map as l"""
    a,b,d=c[2]
    return {'1':a==b==d,'ij':b*d==-1 and a*d==-1,'jk':a*b==-1 and a*d==-1,'ki':a*b==-1 and b*d==-1}[c[0]]
def rvec(nm):
    e={'i':(1,0,0),'j':(0,1,0),'k':(0,0,1)}; return np.array(e[nm]) if len(nm)==1 else np.array(e[nm[0]])+(1 if nm[1]=='+' else -1)*np.array(e[nm[2]])
def minus(s,hs):
    """orthogonal basis (ambient) of the part of I moved by the h's"""
    I=sp.Matrix([list(v) for v in s.Ibasis()]).T; Q=sp.Matrix(s.Q.tolist()); A=sp.Matrix.vstack(*[sp.nsimplify(sp.Matrix((2*h).astype(int).tolist()))/2-sp.eye(3) for h in hs])
    fx=[I*v for v in A.nullspace()]; allv=[I[:,a] for a in range(3)]; out=[]
    if len(fx)==3: return []
    C=sp.Matrix([[(f.T*Q*v)[0] for v in allv] for f in fx]); mv=[I*v for v in C.nullspace()]
    for v in mv:
        for u in out: v=v-u*(u.T*Q*v)[0]/(u.T*Q*u)[0]
        v=v*sp.ilcm(*[x.q for x in v]); v=v/sp.igcd(*[int(x) for x in v]); out.append(v)
    return [[F(int(x.p),int(x.q)) for x in v] for v in out]
def exact_light(s,extra):
    """all sector momenta orthogonal to the unmoved part of I, norm<=1 (no grid)"""
    Qm=sp.Matrix(s.Q.tolist()); I=[sp.Matrix(list(v)) for v in s.Ibasis()]
    if extra: comp=[sum((I[a]*w[a] for a in range(3)),sp.zeros(s.N,1)) for w in sp.Matrix([[(sp.Matrix([sp.Rational(x.numerator,x.denominator) for x in f]).T*Qm*v)[0] for v in I] for f in extra]).nullspace()]
    else: comp=I
    def light(sec,c,axes):
        XA=sp.Matrix([[sp.Rational(x.numerator,x.denominator) for x in s.amb(sec.X,[int(a==k) for a in range(sec.r)])] for k in range(sec.r)]).T
        rows=[]
        for u in comp:
            v=(XA.T*Qm*XA).inv()*(XA.T*Qm*u); assert XA*v==u; v=v*sp.ilcm(*[x.q for x in v]); rows.append([int(x) for x in v])
        B=nullspace_int(np.array(rows,dtype=object)); g=-np.array([[float(x) for x in r] for r in sec.gi]); Bf=B.astype(float); q=Bf.T@g@Bf
        ch=np.linalg.cholesky(q+1e-13*np.eye(len(q))).T; d=len(q); out=[]
        def rec(k,x,left):
            if k<0:
                mm=[int(v) for v in B.dot(np.array(x,dtype=object))]; n=-sum((mm[a]*sec.gi[a][b]*mm[b] for a in range(sec.r) for b in range(sec.r)),F(0)); zz=c[sec.index(mm)]
                if n<=1 and abs(zz)>1e-8: out.append((None,n,zz))
                return
            o=sum(ch[k,l]*x[l] for l in range(k+1,d))/ch[k,k]; R_=math.sqrt(max(left,0)+1e-9)/ch[k,k]
            for v in range(math.ceil(-o-R_),math.floor(-o+R_)+1):
                y=list(x); y[k]=v; rec(k-1,y,left-(ch[k,k]*(v+o))**2)
        rec(d-1,[0]*d,1.0); return out
    return light
def full(s,i,j,extra):
    s.light=exact_light(s,extra); r=full_(s,i,j,extra); del s.light; return r
def full_(s,i,j,extra):
    base=list(s.ax); s.ax=base+extra; ex=list(range(3,3+len(extra))); S=s.secs(i,j); T=lambda sec,a,b,ax:np.array(s.count(sec,a,b,ax))
    out={'-1':(sum(T(S['-1'],1,b,[0,1,2]+ex) for b in (0,1))+sum(T(S[x],2,b,[a]+ex) for a,x in enumerate('ijk') for b in (1,3)))/8}
    for a,x in enumerate('ijk'): out[x]=sum(T(S[x],1,b,[a]+ex) for b in range(4))/4
    s.ax=base; return {x:(round(float(v[1].real)/4,3),round(float(v[0].real)/4,3)) for x,v in out.items()}
if __name__=='__main__':
    nm,box=sys.argv[1],int(sys.argv[2]); s=Setup(*FR[nm]); L=dict(enumerate(s.lifts())); nh,C=candidates(s,box); C=[c for c in C if good(c)]; Qm=sp.Matrix(s.Q.tolist())
    print(nm,'isometries',nh,'fermion-allowed candidates',len(C),flush=True)
    for t in map(int,sys.argv[3:]):
        k,i,j=L[t]; G=Group([i,j]).el; ok=[c for c in C if normalises(s,c[4],G,(i,j)) is not None]; seen={}
        g=full(s,i,j,[]); print('lift',t,'usable',Counter((c[0],c[1]) for c in ok),'generic',5+sum(v[0] for v in g.values()),sum(v[1] for v in g.values()),flush=True)
        for c1 in ok:
            for c2 in ok:
                if rvec(c1[1])@rvec(c2[1])!=0 or (c1[0]!='1' and c2[0]!='1'): continue
                f=minus(s,[c1[3],c2[3]])
                if any((sp.Matrix(v).T*Qm*sp.Matrix(v))[0]>=0 for v in f): continue
                key=str(f)
                if key in seen or len(seen)>7: continue
                r=attempt(s,i,j,c1,c2)
                if not r: continue
                seen[key]=1; d=full(s,i,j,f); V=5+sum(v[0] for v in d.values()); H=sum(v[1] for v in d.values())
                print('   locus',[[str(x) for x in v if x] and [str(x) for x in v[:2]+v[-4:]] for v in f],'norms',[str((sp.Matrix(v).T*Qm*sp.Matrix(v))[0]) for v in f],c1[:3],c2[:3],'nV',V,'nH',H,'EVEN' if round(V+H)%2==0 else 'ODD',d,flush=True)
