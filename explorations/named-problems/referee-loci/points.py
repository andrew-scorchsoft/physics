# (1) finite check of every root wall; (2) all points f^2=4 in a box: count, closing Q8_R, c on the -1 sector scalars there.
from allsym import *
def rootsperp(f):   # reflections s_a with a in f-perp: a^2=-4 (all roots have norm -4)
    c=perp2(f); out=[]; Q=[[-(x.dot(et).dot(y)) for y in c] for x in c]
    for z in shell(Q,[F(0)]*2,F(4)):
        a=sum((t*v for t,v in zip(z,c)),0*c[0]); h=refl(a)
        if h is not None and not any(hkey(h)==hkey(g) for g in out): out.append(h)
    return out
def wall_exhaustive(l):
    g=[Lift(Mi,l[0]),Lift(Mj,l[1])]; L1=sub_trivial(V0,[[h.s(V0[:,b]) for b in range(3)] for h in g]); M=Model(*l)
    C=[[int(t) for t in r] for r in inv(np.array(V0.T.dot(V0),dtype=object)).dot(V0.T).dot(L1)]; C=np.array(C,dtype=object)   # L1 in I coordinates
    assert (V0.dot(C)==L1).all(); U,S,V=smith(4*C); d=[abs(int(S[k,k])) for k in range(3)]; Ui=pinv(U); allc=Counter()
    Qd4=[F(a,4) for a in range(-4,5)]; xs=ax
    # p=p_I+sum c x in K_-1*+v or K_h*+v_h : c_a in Z/4 because 4c_a=-p.(4x_a) with 4x_a in Gamma and trivial phase; checked here
    for a,h in enumerate('ijk'):
        w=toI2(Binv.dot(4*xs[a])); assert M.m.s(w)==0 and M.o4[h].s(w)==0
    def Dq(q):      # half-hypers with charge in the class of q, norm required q2 (norm of q itself ignored)
        def f(q2):
            t=0j
            for c in itertools.product(Qd4,repeat=3):
                if sum(x*x for x in c)!=1+q2: continue
                p=q+sum((x*v for x,v in zip(c,xs)),0*q)
                if incoset(M.m,p):
                    t+=2
                    for b,h in enumerate('ijk'):
                        if all(c[k]==0 for k in range(3) if k!=b): t+=trace(('x',h),M.o4[h],p)
            t/=4; assert abs(t-round(t.real))<1e-7; n=round(t.real); e=0
            for b,h in enumerate('ijk'):
                for x in Qd4:
                    if x*x==F(1,2)+q2 and incoset(M.o4[h],q+x*xs[b]): e+=1
            return n,e
        return f
    for r in itertools.product(*[range(x) for x in d]):
        n=Ui.dot(np.array(r,dtype=object)); q=n.dot(GI).dot(n); w=GI.dot(n)
        if math.gcd(*[int(x) for x in n],2)!=1 or (q+4)%16!=0 or any(int(t)%2 for t in w): continue
        a=sum((x*v for x,v in zip(n,I0)),0*I0[0]); div=4 if all(int(t)%4==0 for t in w) else 2
        A=Dq(a*F(1,2))(F(-1)); C_=Dq(a*F(1,4))(F(-1,4)); allc[(div,A[0]+A[1]+C_[0]+C_[1],'q=a/2: %d+%d, q=a/4: %d+%d'%(A+C_))]+=1
    return allc
toI2=lambda v:np.array([int(x) if F(x).denominator==1 else 1/0 for x in v],dtype=object)
if __name__=='__main__':
    l=file21
    if sys.argv[1]=='walls':
        print('all classes of roots a mod 4 L1: (divisor, n_H, split -1 sector + i,j,k sectors)'); [print('  ',k,v) for k,v in wall_exhaustive(l).items()]
    else:
        G=group(*l); gens=[Lift(Mi,l[0]),Lift(Mj,l[1])]; M=Model(*l); cache={}; N=int(sys.argv[2]); done=0
        for n,f,hm in roots(N,False):
            w=[f.dot(et).dot(v) for v in I0]; V,H,_,hh=M.count([f]); rs=[a for a in rootsperp(f)]
            hs=[('1',IdI),('-1',hm)]+[('s%d'%k,h) for k,h in enumerate(rs)]
            cl=[]
            for (a,h1),(b,h2) in itertools.product(hs,hs):
                fixed=[h for h in (h1,h2) if hkey(h)!=hkey(IdI)]
                if not fixed or (len(fixed)==1 and h2 is IdI): continue
                r=closing(h1,h2,f,G,gens,cache)
                if r: cl.append((a,b,r[0]))
            print('f',n,'f^2',int(nrm(f)),'div',math.gcd(*[int(t) for t in w]),'(n_V,n_H)',(V,H),'-1 sector',sum(hh['-1'].values())//2,'reflections fixing f',len(rs),'Q8_R from h-pairs',[(a,b) for a,b,_ in cl],flush=True)
            if done<int(sys.argv[3]):
                for a,b,(R1,R2) in cl:
                    r=analyse_pair(gens,G,R1,R2,f,[f],M,levels=False); print('    ',a,b,'phase components',len(r[0]),'c on scalars',Counter(str(D['c on scalars']) for D in r[0]),'p=0 vectors: commutator',set(D['T commutator at p=0'] for D in r[0]),flush=True)
                done+=1
