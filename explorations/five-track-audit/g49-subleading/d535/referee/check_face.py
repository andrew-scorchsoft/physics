"""Claim (2), surviving face {Lambda,mu|D,Y,W}: absolute factor from the referee's engine, compared with the
referee's own elementary disk <Lambda mu N*>.  Also: what happens with a different zero reference (X on mu)."""
from t2engine import *
P4=dict(X=C('1.3','.2'),D=C('-.4'),Y=C('.6','-.3'),N=C('3.2','.5')); v4=dict(X=C('.5'),D=C('-.2'),Y=C('.9','.1'),N=C('.3'),L=C('-.7'))
ps=[C('-1.5','.8'),C('2.1','1.4')]; ze,zb,dz,p1=C('.3','.8'),C('.3','-.8'),C('.7','-.2'),C('1.7','.4')
t=T2(P4,v4,ps); print('T2',t.str(10),' other PCO order',T2(P4,v4,ps[::-1]).str(10)); assert abs(complex(T2(P4,v4,ps[::-1])/t)-1)<1e-9
L3=leading(ze,zb,A(0),C('9e9'),dict(Z=dz),p1)*1; # N* weight -1+1=0: no conformal factor
print('elementary <Lambda mu N*> / dlog zeta =',(L3/(dz/ze)).str(10))
def face(eps,p1c,refs='BYX'):
    P=dict(X=P4['X'],D=P4['D'],Y=P4['Y'],R=P4['N'],Z=P4['N']+eps*ze,B=P4['N']+eps*zb)
    up=dict(Z=eps*dz,B=eps*C('.4','.1')); lo={**{k:v4[k] for k in 'XDYL'},'R':v4['N'],'Z':v4['N'],'B':v4['N']}
    return beta(P,[up,lo],[P4['N']+eps*p1c]+ps,refs)
for pc in (p1,C('-.9','2.2')):
    r=[(face(C(e),pc)/(dz/ze*t)).str(9) for e in ('1e-4','1e-7')]; print('beta/(dlog zeta T2)',r)
    f=complex(face(C('1e-7'),pc)/(dz/ze*t)); assert abs(abs(f)-.25)<1e-5
    assert abs(abs(f)-abs(complex(L3/(dz/ze))))<1e-5
# alternative zero reference: third PCO attached to mu instead of W
tN=T2(P4,v4,ps,'YN'); f=complex(face(C('1e-7'),p1,'BYR')/(dz/ze)); print('reference X->mu: face/(dlog zeta)=',f,' T2(refs Y,N)*(-+1/4)=',complex(tN)/4)
assert abs(abs(f)-abs(complex(tN))/4)<1e-5*abs(f); print('T2 changes with the reference:',complex(tN/t))
