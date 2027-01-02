"""Remaining massless faces of <Lambda;D,Y,W,mu>.  usage: check_other_faces.py NAME   (run names side by side)
vanishing faces: limit -> 0 on the face's own moduli;  paired faces: DY cancels between the words, XY against YR."""
import mpmath as m, sys
from beta import beta
m.mp.dps=110
import beta as BB; BB.OFF=m.mpf(10)**-18
c=m.mpc
base={'D':c('-.4'),'Y':c('.6','-.3'),'X':c('1.3','.2'),'R':c('3.2','.5'),'Z':c('.2','1.1'),'B':c('.2','-1.1')}
off=dict(Z=c('.4','.9'),B=c('.4','-.9'),X=c('-.8'),D=c('.1'),Y=c('1.0'),R=c('1.9'))
ve=dict(Z=c('.7','-.2'),B=c('.1','.6'),X=c('.3'),D=c('-.5'),Y=c('.8'),R=c('.2'))
f1,f2,g1=c('-1.4','.6'),c('2.4','1.5'),c('2.3','1.1')
def face(cl,eps,comp,pc,pf,R,node=c(0),off=off,n=6,base=base):
    fin=[k for k in 'ZBXDYR' if k not in cl]
    P={k:(node+eps*off[k] if k in cl else base[k]) for k in 'ZBXDYR'}
    nv=c('.45','.2')
    vc=[{**{k:eps*ve[k]*(1+i*w) for w,k in enumerate(cl)},**({'L':c('.37')+i*c('.5')} if 'D' in cl else {})} for i in (0,1)]
    vf=[{**{k:ve[k]*(1+i*'DZBXR'.index(k)) for k in fin if k!='Y'},**{k:ve['X' if node==base['X'] else 'R']*(1+i*(3 if node==base['X'] else 4)) for k in cl},**({'Y':ve['Y']} if 'Y' in fin else {}),
           **({'L':c('.37')+i*c('.5')} if 'D' in fin else {})} for i in (0,1)]
    v={'cf':[vc[0],vf[0]],'cc':vc,'ff':vf}[comp]; cs=[node+eps*t for t in pc]
    if not R: return beta(P,v,*(cs+pf))
    ps=[node+m.sqrt(eps)*m.expj(2*m.pi*(j+m.mpf('.3'))/n) for j in range(n)]
    return sum(beta(P,v,*(cs+pf+[q])) for q in ps)/n
van={'ZBX':('cf',[g1],[f1],1),'ZBD':('cf',[g1],[f1],1),'ZBY':('cf',[g1],[f1],1),
     'DR':('ff',[],[f1,f2],1),'DX':('ff',[g1],[f1,f2],0)}
def orbit(fn):  # cubic PCO average over the three cyclic points for punctures at 0 and 1 (node at infinity)
    return sum(fn(p) for p in (m.mpf(1)/2,m.mpf(2),m.mpf(-1)))/3
name=sys.argv[1]
if name in van:
    comp,pc,pf,R=van[name]; r=[]
    for k in (4,6,8): r.append(abs(face(name,m.mpf(10)**-k,comp,pc,pf,R)))
    print(name,'vanishing face:',['%.2e'%x for x in r]); assert r[2]<1e-5 and r[2]<r[0]/5
elif name=='ZB':
    # one orientation leaves the level-zero Ramond state; Lambda = V(z)Y(zbar) - mirror removes it
    r=[]
    for k in (4,6,8):
        h=[face('ZB',m.mpf(10)**-k,'ff',[],[f1,f2],1,off=dict(Z=s*1j,B=-s*1j)) for s in (1,-1)]
        r.append((abs(h[0]),abs(h[0]-h[1])))
    print('ZB one orientation',['%.3e'%x[0] for x in r],' minus mirror',['%.2e'%x[1] for x in r]); assert r[2][0]>.1 and r[2][1]<1e-5 and r[2][1]<r[0][1]/5
elif name=='DY':
    # node data: the pair shrinks to a D-type node. word1 D<Y, word2 Y<D. Same literal form => cancels in the oriented chain.
    o=lambda s:dict(D=c(0) if s>0 else c(1),Y=c(1) if s>0 else c(0))
    r=[[orbit(lambda p:face('DY',m.mpf(10)**-k,'ff',[p],[f1,f2],0,off=o(s))) for s in (1,-1)] for k in (5,7)]
    print('DY word1/word2 face values',[[m.nstr(x,12) for x in t] for t in r]); assert abs(r[1][0]/r[1][1]-1)<1e-5
elif name=='XYR':
    k=7;eps=m.mpf(10)**-k
    a=orbit(lambda p:face('XY',eps,'ff',[p],[f1,f2],0,node=base['X'],off=dict(Y=c(0),X=c(1))))
    b=face('YR',eps,'ff',[],[f1,f2],1,node=base['R'],off=dict(R=c(0),Y=c(1)))
    print('XY face (word1 end)',m.nstr(a,12),' YR face (word2 end)',m.nstr(b,12),' ratio',m.nstr(a/b,12)); assert abs(a/b-1)<1e-5
