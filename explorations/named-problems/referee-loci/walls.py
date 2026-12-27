# All elementary walls: charges q in I (projection of p) with massless half-hypers, by class mod L1 and norm.
from exact import *
def perp2(q):   # two independent integer combos of I0 orthogonal to q
    w=[q.dot(et).dot(v) for v in I0]; D=math.lcm(*[t.denominator for t in w]); w=np.array([[int(t*D) for t in w]],dtype=object)
    U,S,W=smith(w); return [sum((int(W[a,c])*I0[a] for a in range(3)),0*q) for c in (1,2)]
def table(l,N=6,name=''):
    M=Model(*l); g=[Lift(Mi,l[0]),Lift(Mj,l[1])]
    L1=sub_trivial(V0,[[h.s(V0[:,b]) for b in range(3)] for h in g]); Gk=L1.T.dot(Gf).dot(L1); Gi=inv(Gk); d=det(Gk)
    # charges q: which lattice? collect from enumeration; all lie in L1* (p.l integral up to phases that vanish on L1)
    print(name,'L1 Gram',Gk.astype(int).tolist(),'|L1*/L1|=',d)
    seen={}; amb1=[Bf.dot(L1[:,a]) for a in range(3)]
    tried=0; done=set()
    for n in itertools.product(range(-N,N+1),repeat=3):
        if n<=(0,0,0): continue
        c=Gi.dot(np.array(n,dtype=object)); q=c.dot(Gk).dot(c)
        if not -1<=q<0: continue
        mu=tuple(t%1 for t in c); neg=tuple((-t)%1 for t in c); key=(min(mu,neg),q)
        if len(seen.get(key,[]))>=3: continue
        qv=sum((t*v for t,v in zip(c,amb1)),0*amb1[0]); H=M.hypers(perp2(qv)); tried+=1
        seen.setdefault(key,[]).append(({h:H[h].get(tuple(qv),0) for h in ('-1','i','j','k')},[str(t) for t in qv]))
    return seen,Gk
if __name__=='__main__':
    for nm,l in (('lift21',file21),('lift0',file0)):
        s,Gk=table(l,name=nm); cnt=Counter()
        for k,v in sorted(s.items(),key=lambda t:-t[0][1]):
            assert all(x[0]==v[0][0] for x in v),('not a class function',k,v)
            if any(v[0][0].values()): print(' class',[str(t) for t in k[0]],'q^2',k[1],'half-hypers',v[0][0],'(%d samples)'%len(v),'e.g.',v[0][1])
        print(' classes x norms tested',len(s))
