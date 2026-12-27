"""Lift 21: absolute last bit of the lifted Q8_R, from the ground states of its central-element sector at group-fixed momenta."""
from extgroup import *
def groundtraces(s,a,b,I0,fixdirs):
    g=a*a; ab=a*b; S={}
    for nm,h_,n in (('g',g,2),('a',a,4),('b',b,4),('ab',ab,4)):
        bl,br=twists(h_)
        S[nm]=(h_,bl,br,n)
    out=Counter(); pts=[]
    for t in itertools.product((-4,-2,0,2,4),repeat=len(fixdirs)): pts.append([sum((F(x,4)*v[u] for x,v in zip(t,fixdirs)),F(0)) for u in range(s.N)])
    data=[]
    for nm in ('a','b','ab'):
        for (A,B,which) in ((2,0,'1'),(2,2,'g'),(2,1,nm)):
            if nm!='a' and which!=nm: continue
            h_,bl,br,n=S[nm]; sec=Sector(s.L,h_.e,bl,br,4) if which==nm else Sector(s.L,g.e,[2*x for x in bl],[2*x for x in br],2)
            data.append((which,sec)+(sec.transform(2,1) if which==nm else sec.transform(1,int(which=='g'))))
    for eL in (F(-1,2),F(0)):
        for eR in (F(-1,2),F(0)):
            for tl in (0,1):
                for tr in (0,1):
                    rows=[]
                    for which,sec,c,l,r in data:
                        w=gso_series(l,tl,eL).get(eL,0)*np.conj(gso_series(r,tr,eR).get(eR,0))
                        XX=[s.amb(sec.X,[int(q_==k) for q_ in range(sec.r)]) for k in range(sec.r)]; col=[]
                        for p in pts:
                            mm=[sum((F(p[u])*int(s.Q[u,v])*x[v] for u in range(s.N) for v in range(s.N) if s.Q[u,v] and p[u]),F(0)) for x in XX]
                            col.append(complex(np.round(c[sec.index([int(q_) for q_ in mm])]*w,4)) if all(isint(q_) for q_ in mm) else 0)
                        rows.append(col)
                    for tup in zip(*rows):
                        if abs(tup[0])>1e-6 or any(abs(x)>1e-6 for x in tup): out[(str(eL),str(eR),tl,tr)+tuple(complex(x) for x in tup)]+=1
    return out
def mults(t):
    d,mm,a,b,c=[complex(x) for x in t]; return [ (d+mm+2*(a+b+c))/8,(d+mm+2*(a-b-c))/8,(d+mm+2*(b-a-c))/8,(d+mm+2*(c-a-b))/8,(d-mm)/4]
if __name__=='__main__':
    s=Setup(*FR['5d-111p']); lifts=dict(enumerate(s.lifts())); t=21; k,i,j=lifts[t]; G=Group([i,j]).el; n=s.N
    c1,c2=setup(s,i,j,G); (a,b,sol),=attempt(s,i,j,c1,c2); x0,tors,conn=sol; w=1/math.sqrt(2); g=lambda a,b:GAM[a]@GAM[b]
    Xi,Xj=X(i,f(qi),f(one),g(1,2)),X(j,f(qj),f(one),g(2,0)); S2=(GAM[0]+GAM[1])@GAM[3]*w; inn=elements([Xi,Xj])[0]; kk=lambda y:y.key()
    P=np.array(s.P.tolist(),dtype=object); Pi=np.array(s.Pi.tolist(),dtype=object)
    for co in itertools.product(*[range(max(y.denominator for y in v)) for v in tors]):
        if co[2]%2: continue
        x=[(u+sum((c*v[a_] for c,v in zip(co,tors)),F(0)))%1 for a_,u in enumerate(x0)]
        X1=X(El(s.L,c1[4],x[:n]),f(one),f(qk),np.eye(4,dtype=complex)); X2=X(El(s.L,c2[4],x[n:]),tuple(w*q for q in f(add(qi,qj))),tuple(w*q for q in f(add(qi,qj))),S2)
        sec=[(a,b) for a in (X1*u for u in inn) for b in (X2*v for v in inn) if kk(a*a)==kk(b*b) and kk(a*b*a)==kk(b)]
        for a,b in sec[:2]:
            A=[(sp.Matrix(P)*sp.Matrix(y.e.M.tolist())*sp.Matrix(Pi)-sp.eye(n)) for y in (a,b)]
            fx=A[0].col_join(A[1]).nullspace(); fx=[[F(int(q_.p),int(q_.q)) for q_ in v*sp.ilcm(*[z_.q for z_ in v])] for v in fx]
            print('choice',co,'l,r of a:',a.l,a.r,'b:',np.round(b.l,3),np.round(b.r,3),'a^2 translation',[str(u) for u in (a*a).e.a],'fixed dirs',len(fx))
            for q_,v in groundtraces(s,a,b,None,fx).items(): print('   ',q_[:4],'(1,g,a,b,ab)',q_[4:],'mult',[complex(np.round(y,3)) for y in mults(q_[4:])],'x',v,flush=True)
