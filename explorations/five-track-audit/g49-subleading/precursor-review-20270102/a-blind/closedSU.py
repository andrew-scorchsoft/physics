"""SU(N) via holes r=0..N; also C^{(r)} individually."""
from closed import *
def Jbars(P,Q,N,h,W,same):
    S=P+Q; n=int(W/h)+1; hh=arb(1)/round(1/h); out=[acb(0)]*(N+1)
    for j in range(-n,n+1):
        v=arb(j)*hh+I*S/2; e=v-I*S; m1=v-I*P; m2=v-I*Q
        _,ps=seqs(-e,N+1); psi=[-(a if i%2==0 else -a) for i,a in enumerate(ps)]  # psi_n(-z)=-(-1)^n psi_n(z)
        fv=herm(v,N+1);f1=herm(m1,N+1); g=(-(v*v)/2).exp()*hh/(2*arb.pi()).sqrt()
        if same:
            d1=[acb(0)]+[arb(i).sqrt()*f1[i-1] for i in range(1,N+1)]
            K=1/(e-m1);Kp=1/(e-m1)**2
            for M in range(N+1): K-=psi[M]*f1[M];Kp-=psi[M]*d1[M]
            # X=-iPQ/(P-Q); m1-m2=-i(P-Q); c(m1)f(m2)-c(m2)f(m1) -> -i(P-Q)(c'f-c f')
            for r in range(N+1): out[r]+=g*fv[r]*(-P*Q)*(Kp*f1[r]-K*d1[r])
        else:
            f2=herm(m2,N+1);K1=1/(e-m1);K2=1/(e-m2)
            for M in range(N+1): K1-=psi[M]*f1[M];K2-=psi[M]*f2[M]
            for r in range(N+1): out[r]+=g*fv[r]*(-I*P*Q/(P-Q))*(K1*f2[r]-K2*f1[r])
    return out
def Cr(k,N,y):
    y=arb(y);u=(4*arb.pi()*y).sqrt();uf=float(u.mid())
    h=1/max(4,math.ceil((2*(k+1)*uf+15+4*math.sqrt(N))/6)); W=2*math.sqrt(N)+12+(k+1)*uf
    eps=arb(2)**(-(ctx.prec//8)); tot=[acb(0)]*(N+1)
    for p in range(1,int(k**.5)+1):
        if k%p: continue
        q=k//p;P=u*p;Q=u*q
        al=-arb(2)*(p+q)/(p*q)/(2 if p==q else 1); be=-arb(2)*(p-q)/(p*q)
        def T(P,Q):
            x=hN(P,Q,N,h,W,p==q); J=Jbars(P,Q,N,h,W,p==q)
            return [x[1]-x[0]+1-2*a for a in J]
        r0=T(P,Q); tot=[a+al*b for a,b in zip(tot,r0)]
        if p!=q:
            r1=T(P*(1+eps),Q*(1-eps)); r2=T(P*(1-eps),Q*(1+eps))
            tot=[a+be*(b-c)/(2*eps) for a,b,c in zip(tot,r1,r2)]
    return tot
def CSU(k,N,y):
    c=Cr(k,N,y); w=[(arb(-1)/N)**r for r in range(N+1)]
    return sum((a*b for a,b in zip(c,w)),acb(0))/sum(w,arb(0))
if __name__=="__main__":
    import kernel
    ctx.prec=300
    for k,N,y in ((1,2,'0.3'),(1,4,'1'),(2,3,'0.3'),(3,5,'0.2'),(4,4,'0.3')):
        cr=Cr(k,N,y); print(k,N,y,'SU closed',CSU(k,N,y).str(18,radius=False),'kernel',kernel.C(k,N,arb(y),True).real.str(18,radius=False))
        print('   C^(r):',[a.str(10,radius=False) for a in cr],flush=True)
