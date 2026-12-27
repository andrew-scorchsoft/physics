"""Checks on direct.cpp. usage: python3 test.py ./direct [bug]   (bug = 1 or 2 switches on a deliberate mistake, which must be caught)
1. Interval arithmetic: 4,000 random operations against exact fractions.
2. The formula H1 = R nu^2 phi/J against H1 = n^2 d_n t_L + n sin 2t_L, taken from neighbouring candidates by finite differences (mpmath, 30 digits).
   This uses only the structure equations (1) and the angle equation (9) of explorations/all-caps/PROOF.md, integrated in ln r.
3. The enclosures of nu, Y, X, R, D, E, F, rho against the same independent numerics."""
import sys,subprocess
from fractions import Fraction as Q
from mpmath import mp,mpf,sqrt,sin,cos,tan,pi,taylor
import mpmath as M
exe=sys.argv[1]; bad=0; n=0; f=float.fromhex
for l in subprocess.run([exe,'arith'],capture_output=True,text=True).stdout.split('\n')[:-1]:
    w=[f(x) for x in l.split()]; a,b,c,d=map(Q,w[:4]); n+=1
    P=[a*c,a*d,b*c,b*d]; ex=[(a+c,b+d),(a-d,b-c),(min(P),max(P))]
    for (lo,hi),i in zip(ex,(4,6,8)): bad+=not(Q(w[i])<=lo and hi<=Q(w[i+1])) or float(hi-lo)*(1+1e-12)+1e-15*(abs(float(hi))+abs(float(lo)))+1e-300<w[i+1]-w[i]-1e-15*max(map(abs,w[:4]))
    if c>0 or d<0: D=[a/c,a/d,b/c,b/d]; bad+=not(Q(w[10])<=min(D) and max(D)<=Q(w[11]))
    bad+=not(Q(w[14])**2<=Q(w[12]) and Q(w[13])<=Q(w[15])**2)
print('interval arithmetic: %d operand pairs, %d errors'%(n,bad))
mp.dps=30; k=mpf(3); K0=mpf(1)
def rhs(U,kk,e0):                       # U=v,y,t,lnr ; d/dx ; z=e0*rho+kk*y with rho=4 pi r^2 (eps_s=1)
    v,y,t,x=U; z=e0*M.exp(2*x)+kk*y; q=sqrt(1-2*v); nn=(v+y)/q; a=q+nn; P=2*y-nn**2; N=P+z-v
    r=(1+2*y)*sin(t)**2+(1-2*nn**2)*sin(t)*cos(t)+2*cos(t)**2; return [z-v,2*y-(y+z)*nn/q,(r/a-N/nn*sin(2*t))/q,mpf(1),1/q]
def rk(U,kk,e0,L,m,tau=False):          # 8th-order extrapolated midpoint is overkill: Richardson on RK4
    def go(m):
        u=list(U); h=L/m
        def g(u): d=rhs(u,kk,e0); s=1/d[4] if tau else 1; return [w*s for w in d[:4]]
        for _ in range(m):
            a=g(u); b=g([p+h/2*w for p,w in zip(u,a)]); c=g([p+h/2*w for p,w in zip(u,b)]); d=g([p+h*w for p,w in zip(u,c)]); u=[p+h/6*(w1+2*w2+2*w3+w4) for p,w1,w2,w3,w4 in zip(u,a,b,c,d)]
        return u
    A,B,C=go(m),go(2*m),go(4*m); B2=[(16*q-p)/15 for p,q in zip(A,B)]; C2=[(16*q-p)/15 for p,q in zip(B,C)]; return [(32*q-p)/31 for p,q in zip(B2,C2)]
def an(U): v,y=U[:2]; q=sqrt(1-2*v); return (1+y-v)/q,(v+y)/q,q
# core from a tiny radius; corner states as functions of the core coordinate, rescaled to eps_s=1: y=Yo*exp(2x)
def corner(U):
    v,y,t,x=U; return [v,y,t,M.log(2*y)/2]
txt=subprocess.run([exe,'test']+sys.argv[2:],capture_output=True,text=True).stdout.split('\n'); cells=[]
for l in txt:
    w=l.split()
    if not w: continue
    if w[0]=='cell': cells.append((mpf(w[1]),[]))
    cells[-1][1].append((0 if w[0]=='cell' else int(w[1]),[mpf(x) for x in w[2:]]))
# start the core so that its corner radius is exactly 2^-40 at curve time 0
R0=mpf(2)**-40; U=[2*R0/2*1,R0/2,pi/4,M.log(R0)/2]   # y=R/2, z=3y, v=z/3
U[0]=R0/2
tot=out=0; mism=wide=0; x0=mpf(0); eps=mpf(10)**-9
for x,rows in cells:
    U=rk(U,k,mpf(0),x-x0,max(8,int((x-x0)*40)),True); x0=x
    c0=rk(U,k,mpf(0),mpf(1)/1024,2,True); f0=rhs(c0,k,mpf(0)); cp=rk(c0,k,mpf(0),eps,1,True); cm=rk(c0,k,mpf(0),-eps,1,True)
    S=[corner(w) for w in (c0,cp,cm)]; last=0
    for j,(it,E) in enumerate(rows):
        if it: S=[rk(w,K0,mpf(1),mpf(it-last)/64,(it-last)*2,True) for w in S]; last=it
        (v,y,t,xx)=S[0]; R=M.exp(2*xx); a,nn,q=an(S[0]); d=[(p-w)/(2*eps) for p,w in zip(S[1],S[2])]; ap,np_,_=an(S[1]); am,nm,_=an(S[2]); da=(ap-am)/(2*eps); dn=(np_-nm)/(2*eps)
        F=[w/rhs(S[0],K0,mpf(1))[4] for w in rhs(S[0],K0,mpf(1))[:4]]; P=2*y-nn**2; N=P+R+y-v
        # remove the flow part so that the start is (0,0,0,-1); in tau the flow is an exact solution, so one constant does for the whole run
        if it==0: nc=nn; al=mpf(1); sc=(1+k)*nc
        da-=al*P; dn-=al*N; dt=d[2]-al*F[2]; dr=2*(d[3]-al*F[3]); da/=sc; dn/=sc; dt/=sc; dr/=sc
        s2=sin(2*t); vals=[nn/R,y/R,tan((t-3*pi/4)/2),R,da/R,dn/R,dt+s2*dn/nn,dr]
        for i,w in enumerate(vals): tot+=1; bad_=not(E[2*i]-mpf(10)**-9*(1+abs(w))<=w<=E[2*i+1]+mpf(10)**-9*(1+abs(w))); out+=bad_; wide=max(wide,E[2*i+1]-E[2*i])
        if it:
            H1=nn**2*(P*dt-F[2]*da)/(P*dn-N*da)*1+nn*s2        # d_n at fixed a: (a' dt-t' da)/(a' dn-n' da)
            r=(1+2*y)*sin(t)**2+(1-2*nn**2)*sin(t)*cos(t)+2*cos(t)**2; D,Ee,Ff=vals[4:7]; Ph=P/R; Nh=N/R; nu=nn/R
            mism=max(mism,abs(H1-R*nu**2*(D*r/a-Ph*Ff)/(Nh*D-Ph*Ee)*1)/abs(H1))
print('enclosures: %d comparisons, %d outside, widest enclosure %s'%(tot,out,M.nstr(wide,3))); print('H1 against R nu^2 phi/J, same finite differences in both: largest relative mismatch %s'%M.nstr(mism,3))
