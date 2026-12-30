"""Two centres, general asymptotics: does a regular solution with Mhat indefinite exist?  50-digit scan on (rho,z) grid incl. log-spaced approach to each centre."""
from mpmath import mp,mpf,sqrt,cos,sin,pi
mp.dps=50
q=[mpf(2),mpf(-3)]
h=[['-0.2957532','0.72316274'],['0.543692','0.28359574'],['0.68705067','-0.08441401'],['0.02785718','-0.65121637']]; h=[[mpf(a),mpf(b)] for a,b in h]
R=sqrt(sum((mpf(a)-mpf(b))**2 for a,b in zip(['0.01425201','-0.01546007','0.04877395'],['-0.06724095','-0.0288872','-0.01571893'])))
P0=[mpf('-0.5664921'),mpf('1.03830267')];P1=[mpf('-2.37686495'),mpf('0.82298886')]
H=lambda a,k:h[0][k]*P0[a]*P1[a]+h[1][k]*P0[a]+h[2][k]*P1[a]+h[3][k]
al=q[0]*q[1]/R*(P0[1]-P0[0])*(P1[1]-P1[0]); m=[[-al-q[0]*H(0,1),al],[al,-al-q[1]*H(1,1)]]
b=[q[0]*H(0,0),q[1]*H(1,0)]; D=m[0][0]*m[1][1]-m[0][1]**2
P2=[(b[0]*m[1][1]-b[1]*m[0][1])/D,(m[0][0]*b[1]-m[1][0]*b[0])/D]
print("det Mhat",mp.nstr(D,8),"P2",[mp.nstr(x,8) for x in P2])
def quad(r0,r1):
    ra=[r0,r1]
    def S(x):
        f=[q[a]*(x-P2[a])/ra[a] for a in (0,1)]; A,B,C,E=[c[0]+c[1]*x for c in h]
        A+=sum(f);B-=f[0]*P1[0]+f[1]*P1[1];C-=f[0]*P0[0]+f[1]*P0[1];E+=f[0]*P0[0]*P1[0]+f[1]*P0[1]*P1[1];return B*C-A*E
    c=S(mpf(0));p=S(mpf(1));n=S(mpf(-1));return (p+n)/2-c,(p-n)/4,c
inf=mpf(10)**40; a,bb,c=quad(inf,inf); I0=a*c-bb*bb; print("I4 infinity",mp.nstr(I0,6))
mn=None;mz=None
for cen in (0,1):
    for e in range(-60,61):
        s=R*mpf(10)**(mpf(e)/10)
        for t in range(0,25):
            th=pi*t/24; o=sqrt(R*R+s*s-2*R*s*cos(th)) 
            if o==0: continue
            r=(s,o) if cen==0 else (o,s); a,bb,c=quad(*r); v=(a*c-bb*bb)/I0
            if mn is None or v<mn: mn=v;mz=(cen,e/10,t)
            if a<=0: print("S0<=0 at",cen,e/10,t); raise SystemExit
print("min I4/I4inf",mp.nstr(mn,8),"at centre, log10(s/R), angle",mz)
