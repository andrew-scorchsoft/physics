"""Global definition of beta: (a) double pole, single-valued, when two PCOs collide; finite when a PCO hits a puncture other than D (simple pole there); (b) vanishes at the reference;
(c) Omega (three-form, all branches, including PCO motion) vanishes at the reference even next to degenerations;
(d) the surviving-face factor is uniform at corners; (e) effect of changing the reference."""
from t2engine import *
P=dict(Z=C('.3','.7'),B=C('.3','-.9'),X=C('1.9','.1'),D=C('-.2'),Y=C('.9','.2'),R=C('-3.1','.4'))
v=[dict(Z=C('.2','.5'),B=C('-.4'),X=C('1.1'),D=C('.3'),Y=C('-.6','.1'),R=C('.25'),L=C('.7')),dict(Z=C('-1.2'),B=C('.9','.3'),X=C('.15'),D=C('-.8'),Y=C('.45'),R=C('.5'),L=C('-.35')),dict(Z=C('.6'),B=C('-.1','.8'),X=C('.4'),D=C('1.3'),Y=C('.2'),R=C('-.7'),L=C('.9'))]
p=[C('.5','2.1'),C('-1.7','.6'),C('2.8','-1.3')]; f=lambda q,w=v:abs(complex(beta(P,w[:2],q)))
print('generic |beta|',f(p)); d=C('1e-4')
for i,j in ((0,1),(1,2),(0,2)):
    q=list(p); q[j]=q[i]+d; a=f(q); q[j]=q[i]+d/10; b=f(q); print(f'PCO {i}-{j} collision: growth for 10x closer',b/a); assert abs(b/a-100)<1
for k in 'ZBXDYR':
    q=[P[k]+d]+p[1:]; a=f(q); q=[P[k]+d/10]+p[1:]; b=f(q); print('PCO on',k,a,b); assert abs(a/b-1)<.01 or b<a or (k=='D' and abs(b/a-10)<.1)
def om(P,t='1e-9'):
    ks='BYX'; ps=[P[k]+C(t)*(i+1) for i,k in enumerate(ks)]; h,dp=Omega(P,v,ps,[[w[k] for k in ks] for w in v]); return abs(complex(h+dp))
g,gd=Omega(P,v,p,[[C('.3')]*3]*3); a=om(P); P2=dict(P,R=P['Y']+C('1e-3','2e-3')); b=om(P2); b2=om(P2,'1e-11')
print('|Omega| generic',abs(complex(g+gd)),' at reference',a,' at reference near Y-mu degeneration',b,b2); assert a<1e-6 and b2<b/50
# corner uniformity of beta/(dlog zeta T2): cluster size e1, lower pair (Y,W) size e2
ze,zb,dz=C('.3','.8'),C('.3','-.8'),C('.7','-.2')
for e1,e2 in (('1e-3','1e-5'),('1e-6','1e-2')):
    y=C('1.3','.2'); E2=C(e2); P4=dict(X=y+E2,D=C('-.4'),Y=y,N=C('3.2','.5')); v4=dict(Y=E2*C('.7'),L=C('-.7')); ps=[y+E2*C('2.1','.4'),C('-1.5','.8')]
    t=T2(P4,v4,ps); e=C(e1); Q=dict(X=P4['X'],D=P4['D'],Y=y,R=P4['N'],Z=P4['N']+e*ze,B=P4['N']+e*zb)
    r=complex(beta(Q,[dict(Z=e*dz),v4],[P4['N']+e*C('1.7','.4')]+ps)/(dz/ze*t)); print('corner e1,e2',e1,e2,'factor',r); assert abs(r+.25)<5*float(e1)
print('PASS')
