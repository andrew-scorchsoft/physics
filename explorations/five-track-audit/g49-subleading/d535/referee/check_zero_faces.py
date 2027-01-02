"""Claim (2): faces said to vanish, recomputed with the referee's engine, and the {W,mu|Lambda,D,Y} face that the
row scripts never evaluate.  ZB, DY and XYR repeat the row checks but also let the node frame rescale along the face (the row script drops this).
usage: check_zero_faces.py ZBX|ZBY|DX|DR|ZBD|XR|ZB|DY|XYR"""
from engine import *
import sys
base={'D':C('-.4'),'Y':C('.6','-.3'),'X':C('1.3','.2'),'R':C('3.2','.5'),'Z':C('.2','1.1'),'B':C('.2','-1.1')}
off=dict(Z=C('.4','.9'),B=C('.4','-.9'),X=C('-.8'),D=C('.1'),Y=C('1.0'),R=C('1.9'))
f1,f2,g1=C('-1.4','.6'),C('2.4','1.5'),C('2.3','1.1')
ve=dict(Z=C('.7','-.2'),B=C('.1','.6'),X=C('.3'),D=C('-.5'),Y=C('.8'),R=C('.2')); vg=dict(Z=C('-.3','.4'),B=C('1.1'),X=C('.2','.3'),D=C('.9'),Y=C('.35'),R=C('-.6'))
def ring(eps,node,n=6): return [node+A(eps).sqrt()*(A(2)*A.pi()*A(0,1)*A(10*j+3)/A(10*n)).exp() for j in range(n)]
def run(cl,eps,dirs,pc,pf,R,swap=False,base=base,off=off,node=C('0')):
    e=A(eps); P={k:(node+e*off[k] if k in cl else base[k]) for k in 'ZBXDYR'}; V=[]
    for t in dirs:
        i_=int(t[1]); w=(ve,vg)[i_]; LN=(C('.8','.1'),C('-.5','.6'))[i_]
        if t[0]=='c': v={k:e*w[k] for k in cl}; 
        else: v={**{k:w[k] for k in 'ZBXDYR' if k not in cl},**{k:(w['R'] if 'R' in cl else w['X'])+LN*e*off[k] for k in cl}}
        # along the face the node frame may rescale (d log a_node=LN): then every cluster site and a_D scale together
        v['L']=(LN if t[0]=='f' else C('.37')) if 'D' in cl else (C('.37')+C('.5')*i_ if t[0]=='f' else A(0))
        V.append(v)
    cs=[node+e*x for x in pc]
    if not R: return beta(P,V,cs+pf)
    q=ring(eps,node); return sum((beta(P,V,cs+pf+[x]) for x in q),A(0))/len(q)
n=sys.argv[1]
if n=='ZB':
    r=[]
    for e in ('1e-4','1e-6'):
        h=[run('ZB',e,('f0','f1'),[],[f1,f2],1,off=dict(Z=t*C('0','1'),B=-t*C('0','1'))) for t in (1,-1)]; r.append((abs(complex(h[0])),abs(complex(h[0]-h[1]))))
    print('ZB (one image, image difference):',r); assert r[1][1]<1e-4*r[1][0] and r[1][1]<r[0][1]/5
elif n=='DY':
    o=lambda s:dict(D=C(0),Y=C(s))
    r=[sum((complex(run('DY','1e-6',('f0','f1'),[C(q)*s],[f1,f2],0,off=o(s))) for q in ('.5','2','-1')),0)/3 for s in (1,-1)]
    print('DY node D-type, Y right/left of D (reflected cubic), node frame rescaling included:',r,' ratio',r[0]/r[1]); assert abs(r[0]/r[1]-1)<1e-4
elif n=='XYR':
    f=lambda cl,nd,o,pc,R:run(cl,'1e-6',('f0','f1'),pc,[f1,f2],R,off=o,node=nd)
    a=sum((complex(f('XY',base['X'],dict(Y=C(0),X=C(1)),[C(q)],0)) for q in ('.5','2','-1')),0)/3
    b=complex(f('YR',base['R'],dict(R=C(0),Y=C(1)),[],1)); print('Y->W',a,' Y->mu',b,' ratio',a/b)
    assert abs(a/b-1)<1e-4
elif n!='XR':
    cl,dirs,pc,pf,R={'ZBX':('ZBX',('c0','f1'),[g1],[f1],1),'ZBD':('ZBD',('c0','f1'),[g1],[f1],1),'DX':('DX',('f0','f1'),[g1],[f1,f2],0),'DR':('DR',('f0','f1'),[],[f1,f2],1),'ZBY':('ZBY',('c0','f1'),[g1],[f1],1)}[n]
    r=[abs(complex(run(cl,e,dirs,pc,pf,R))) for e in ('1e-4','1e-6')]; print(n,'beta on face at eps=1e-4,1e-6:',r)
    gen=abs(complex(beta(base,[{**ve,'L':C('.3')},{**vg,'L':C('-.6')}],[g1,f1,f2]))); print('   generic interior size',gen); assert r[1]<r[0]/5 and r[1]<1e-3*gen
else:
    # cluster {W,mu} at the node; word1 has W before mu. Value, and sign under exchange of W and mu inside the cluster.
    o1=dict(X=C('-.5'),R=C('.5')); o2=dict(X=C('.5'),R=C('-.5')); b={**base}; nd=C('3.2','.5'); v=[]
    for o in (o1,o2): v.append([complex(run('XR',e,('f0','f1'),[],[f1,f2],1,base=b,off=o,node=nd)) for e in ('1e-5','1e-7')])
    print('XR face, order (W,mu):',v[0],' exchanged:',v[1]); s=v[1][1]/v[0][1]; print('exchange sign',s)
    assert abs(v[0][1])>1e-4 and abs(v[0][1]/v[0][0]-1)<1e-2 and abs(s-1)<1e-2
    print('-> the {W,mu|Lambda,D,Y} face is NOT zero pointwise; exchange-even. With a reflection-symmetric pure section word1-word2 cancels (see REPORT).')
