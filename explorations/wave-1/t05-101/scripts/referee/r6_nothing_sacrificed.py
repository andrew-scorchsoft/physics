"""Explicit clock that meets the registry's own kill condition with NO transition destroyed.
Levels 0,0,1 (one frequency, w=1). One Hermitian jump L = k [[p,q,1],[q,r,0],[1,0,0]].
Both ticks slow by the same small fraction and both scramble below w sqrt(2e-e^2).
40-digit eigenvalues; residual bound; r is tuned by bisection between two rationals where the order of the
two slowdowns flips, so an exact tie lies between them (the two ticks have different rates, so labels are safe)."""
import mpmath as mp
mp.mp.dps=40
def M9(L):
    d=3;P=L*L;E=[0,0,1];M=mp.matrix(9)
    for i in range(3):
        for j in range(3):
            a=3*i+j;M[a,a]+=-1j*(E[i]-E[j])
            for k in range(3):
                M[a,3*k+j]-=P[i,k]/2;M[a,3*i+k]-=P[k,j]/2
                for l in range(3):M[a,3*k+l]+=L[i,k]*L[l,j]
    return M
def ticks(k2,p,q,r):
    L=mp.sqrt(k2)*mp.matrix([[p,q,1],[q,r,0],[1,0,0]]);M=M9(L)
    ev,V=mp.eig(M);res=max(mp.norm(M*V[:,i]-ev[i]*V[:,i])/mp.norm(V[:,i]) for i in range(9))
    t=sorted([z for z in ev if mp.im(z)>.5],key=lambda z:-mp.re(z))
    cond=mp.norm(V)*mp.norm(mp.inverse(V))
    return t,res*cond,ev
F=mp.mpf
if __name__=="__main__":
    for k2,p,q,lo,hi in [(F(7)/1000,F(8)/10,F(1)/4,F(-14)/10,F(-11)/10),(F(7)/10000,F(8)/10,F(1)/4,F(-14)/10,F(-11)/10)]:
        g=lambda r:(lambda t:mp.im(t[0])-mp.im(t[1]))(ticks(k2,p,q,r)[0])
        a,b=g(lo),g(hi);print(f"k^2={mp.nstr(k2,4)} p={mp.nstr(p,3)} q={mp.nstr(q,3)}: order of slowdowns at r={mp.nstr(lo,4)},{mp.nstr(hi,4)}: {mp.nstr(a,4)},{mp.nstr(b,4)}")
        if a*b>0: print("   no flip");continue
        x,y=lo,hi
        for _ in range(50):
            m=(x+y)/2
            if g(m)*a>0:x=m
            else:y=m
        t,err,ev=ticks(k2,p,q,x)
        print("   r =",mp.nstr(x,16)," eigenvalue error below",mp.nstr(err,2))
        for z in t:
            W,G=mp.im(z),-mp.re(z);print(f"   slowdown {mp.nstr(1-W,12)}  scrambles at {mp.nstr(G,8)}  limit {mp.nstr(mp.sqrt(1-W*W),8)}  ratio {mp.nstr(G/mp.sqrt(1-W*W),6)}")
        print("   all rates:",[mp.nstr(-mp.re(z),4) for z in ev])
