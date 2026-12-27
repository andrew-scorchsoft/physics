"""Wider search: symmetries R = (x -> l x r^-1 on D4_L) + (signed permutation of the three axes) + (finite-order isometry of I),
normalising the orbifold group with phases. r runs over the pi-rotations of the binary octahedral group; l over 2-power classes mod Q8."""
import sys
from rsym import *
def qm(a,b):
    a0,a1,a2,a3=a;b0,b1,b2,b3=b
    return (a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0)
E4=[tuple(int(a==b) for a in range(4)) for b in range(4)]
# QI: e0->e1, e2->e3 is left multiplication by i with e=(1,i,j,k); QJ: e0->e2, e1->-e3, e3->e1: left multiplication by j
lm=lambda q:m([[qm(q,E4[b])[a] for b in range(4)] for a in range(4)]); rm=lambda q:m([[qm(E4[b],q)[a] for b in range(4)] for a in range(4)])
one,qi,qj,qk=E4; add=lambda a,b,s=1:tuple(x+s*y for x,y in zip(a,b))
assert (lm(qi)==m(QI)).all() and (lm(qj)==m(QJ)).all()
unit={'i':qi,'j':qj,'k':qk}
def candidates(s,box):
    Q=sp.Matrix(s.Q.tolist()); ax=[sp.Matrix(a) for a in s.ax]; nrm=[(a.T*Q*a)[0] for a in ax]
    I=s.Ibasis(); GI=sp.Matrix(3,3,lambda a,b:(sp.Matrix(I[a]).reshape(1,s.N)*Q*sp.Matrix(I[b]).reshape(s.N,1))[0])
    # finite-order isometries of the lattice spanned by I with bounded entries (halves allowed), positive line kept in orientation
    g=np.array(GI.tolist(),dtype=float); vecs=[np.array(v)/2 for v in itertools.product(range(-2*box,2*box+1),repeat=3)]
    byn=[[v for v in vecs if abs(v@g@v-g[a,a])<1e-9] for a in range(3)]; hs=[]
    w,U=np.linalg.eigh(g); pos=U[:,-1]
    for a in byn[0]:
        for b in byn[1]:
            if abs(a@g@b-g[0,1])>1e-9: continue
            for c in byn[2]:
                if abs(a@g@c-g[0,2])>1e-9 or abs(b@g@c-g[1,2])>1e-9: continue
                H_=np.array([a,b,c]).T
                if pos@g@H_@pos<=0: continue
                X=np.eye(3)
                for o in range(1,13):
                    X=X@H_
                    if np.abs(X-np.eye(3)).max()<1e-9: hs.append(H_); break
    B=sp.Matrix.hstack(*ax,*[sp.Matrix(v).reshape(s.N,1) for v in I]); E=sp.zeros(s.N,4)
    for t in range(4): E[2*s.r+t,t]=1
    W=sp.Matrix.hstack(E,B); Wi=W.inv(); Pl=np.array((s.Pi*W).tolist(),dtype=object); Pr=np.array((Wi*s.P).tolist(),dtype=object)
    Pl=np.array(Pl,dtype=float); Pr=np.array(Pr,dtype=float)
    pi_=[('1',one,(0,1,2)),('jk',add(qj,qk),(0,2,1)),('ki',add(qk,qi),(2,1,0)),('ij',add(qi,qj),(1,0,2))]
    out=[]
    for ln,l,perm in pi_:
        rs=[(a,unit[a]) for a in 'ijk'] if ln=='1' else [(a+sg+b,add(unit[a],unit[b],1 if sg=='+' else -1)) for a,b in ('ij','jk','ki') for sg in '+-']
        for rn,r in rs:
            D=np.array(lm(l).dot(rm(r)),dtype=float)/(1 if ln=='1' else 2)
            for sg in itertools.product((1,-1),repeat=3):
                A=np.zeros((3,3))
                for a in range(3): A[perm[a],a]=sg[a]
                for H_ in hs:
                    if np.linalg.det(A)*np.linalg.det(H_)<0: continue
                    T=np.zeros((10,10)); T[:4,:4]=D;T[4:7,4:7]=A;T[7:,7:]=H_
                    M=Pl@T@Pr; Mi_=np.rint(M)
                    if np.abs(M-Mi_).max()<1e-9:
                        M=m([[int(x) for x in row] for row in Mi_])
                        if (M.T.dot(s.L.G).dot(M)==s.L.G).all(): out.append((ln,rn,sg,H_,M))
    return len(hs),out
def normalises(s,M,group,gens):
    """phases b with R g R^-1 in the orbifold group, for both generators; else None"""
    L=s.L;n=s.N;I=m(np.eye(n,dtype=int)); rows=[];rhs=[]; Mv=np.rint(np.linalg.inv(M.astype(float))).astype(int).astype(object)
    for g in gens:
        T=M.dot(g.M).dot(Mv); h=[x for x in group if (x.M==T).all()]
        if not h: return None
        R0=El(L,M,[0]*n); x=(R0*g).a; y=(h[0]*R0).a     # b + ... : a(Rg)=a_g+M_g^T b ; a(hR)=b+M_R^T a_h
        rows.append(g.M.T-I); rhs+=[q-p for p,q in zip(x,y)]
    return solvemod1(np.vstack(rows),rhs)
if __name__=='__main__':
    box=int(sys.argv[2]) if len(sys.argv)>2 else 2
    s=Setup(*FR[sys.argv[1]]); nh,C=candidates(s,box); print(sys.argv[1],'isometries of I tried',nh,'lattice candidates',len(C),flush=True)
    from collections import Counter
    print(Counter((c[0],c[1]) for c in C),flush=True)
    for t,(k,i,j) in enumerate(s.lifts()):
        if not all(s.levelmatch(x) for x in s.secs(i,j).values()): continue
        r=s.spectrum(i,j); nV=round(5+sum(r[x][1].real for x in ('-1','i','j','k'))/4); nH=round(sum(r[x][0].real for x in ('-1','i','j','k'))/4)
        G=Group([i,j]).el; ok=Counter()
        for c in C:
            if normalises(s,c[4],G,(i,j)) is not None: ok[c[0],c[1]]+=1
        print(t,'nV',nV,'nH',nH,'right rotations available',dict(ok),flush=True)
