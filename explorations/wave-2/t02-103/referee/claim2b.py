import sys;args=sys.argv
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'claim2.py')).read().split("rnd.seed(77)")[0])
rnd.seed(5)
from n4 import order_sign
T3,Sm=cert.drop(o.lab);S=tuple(i-1 for i in Sm)
# all (S,pi) images of Z1 for this label that share the same tagged legs S
from orbit import orbit
own=[J for J in I0 if J!=S]
for (S2,pi) in sorted(orbit(o.lab)):
    if S2!=S:continue
    I=states(S,pi)
    same=sorted(I[:3])==sorted(own)
    # 16-susy part of this component: solve the quartic from the six cyclic images, evaluate this component
    vals=[]
    for _ in range(3):
        def comp(K):
            M=M4(K,[c[0] for c in comps]);T=[comps[r][1]*Z(rot(K,[(i+r)%6 for i in range(6)]))%P for r in range(6)]
            AA=[M[r]+[T[r]] for r in range(6)]
            # gaussian solve
            A=[x[:] for x in AA];rr=0
            for c in range(5):
                p=next(i for i in range(rr,6) if A[i][c]%P);A[rr],A[p]=A[p],A[rr];iv=inv(A[rr][c]);A[rr]=[v*iv%P for v in A[rr]]
                for i in range(6):
                    if i!=rr:A[i]=[(v-A[i][c]*u)%P for v,u in zip(A[i],A[rr])]
                rr+=1
            assert A[5][5]%P==0
            C=[A[i][5] for i in range(5)]
            m=M4(K,[I])[0];n4=sum(x*y for x,y in zip(m,C))%P
            k=th(K);v=[k.s(*J) for J in cert.PLANAR];sd=cert.monos(v,o.K-2);sd+=[k.eps(*e)*x%P for e in cert.EPS5 for x in cert.monos(v,o.K-4)]
            It=tuple(tuple(i+1 for i in J) for J in I)
            # order_sign: their component = os * mine, times flavour relabelling handled by SU(3) singlet
            d=cert.dterm(k,Sm,[It[:3]])[0];os=order_sign(It);n=len(sd)
            loc=os*sum(c*d[i//n]%P*sd[i%n] for c,i in zip(o.w,o.sel))%P
            return n4,loc
        K=genkin();a1,l1=comp(K);a2,l2=comp(Kin(K.lt,K.la))
        # overall sign of Z1 coefficient convention
        osZ=order_sign(tuple(tuple(i+1 for i in J) for J in I0))
        vals.append(((a1-a2)%P,(l1-l2)%P,(osZ*(a1-a2)-0)%P))
    print('label',o.lab,'S',S,'component',pi,'is Z1 itself' if same else 'mirror image of Z1',
      '; 16-susy odd part zero:',all(v[0]==0 for v in vals),'; total odd part zero (either relative sign):',all((v[0]-2*v[1])%P==0 for v in vals) or all((v[0]+2*v[1])%P==0 for v in vals))
