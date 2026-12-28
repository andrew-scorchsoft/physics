# Second method: a cold, non-extremal hole (horizon at finite coordinate), a prescribed, R_h and Q are outputs.
import hv
from hv import *
RL=[3.2]
class RefT(Ref):
    def __init__(o,kind,Y1,Y2,R,sh):
        super().__init__(kind,Y1,Y2,R); p=np.sqrt(1+6*R*R)
        if kind=='L': S=Jt([Y1,1+0*Y1,0*Y1,0*Y1,0*Y1,0*Y1])
        else:
            V=1+o.Z**2; S=reJ(np.log(V),2*o.Z/V,2/V-4*o.Z**2/V**2)
        ch=(S+(-sh)).scale(p); v=ch.a[0]; e1=np.exp(-v); e2=np.exp(-2*v)
        with np.errstate(all='ignore'):
            g=ch.f(np.log(1-e2),2*e2/(1-e2),-4*e2/(1-e2)**2); h=ch.f(np.log(1-e1),e1/(1-e1),-e1/(1-e1)**2)
        o.nb=o.nb+g; o.a0=o.a0+h.scale(2); o.al=o.al+h.scale(2); o.la=o.la+h.scale(2)+g.scale(-1); o.Zf=np.exp(o.la.a[0])
class GridT(Grid): pass
def buildT(R,sh,N,M,s2=-.7,s3=.7,s4=None,psm=np.pi/2):
    old=hv.Ref; 
    p=np.sqrt(1+6*R*R)
    hv.Ref=lambda k,a,b,r:RefT(k,a,b,r,sh)
    s0=Grid.setup; Grid.setup=lambda G:None
    G=build(R,N,M,s2=s2,s3=s3,len1=1.,psm=psm,s4=s4)
    hv.Ref=old; Grid.setup=s0
    els=G.els; gx,gy=cgl(N),cgl(M)
    hv.Ref=lambda k,a,b,r:RefT(k,a,b,r,sh)
    cuts=[sh]; L=s2-sh; k=max(1,int(np.ceil(L/RL[0]))); cuts=[sh+L*i/k for i in range(k+1)]
    new={}
    def rec(a,b,c,d):
        def f(X,Y): return a+(b-a)*(X+1)/2,c+(d-c)*(Y+1)/2,((b-a)/2,0,0,(d-c)/2)
        return f
    for i in range(k):
        for j,(c,d) in enumerate(((0,psm),(psm,np.pi))):
            nm=('N%d' if i==k-1 else 'M%d_'+str(i))%(j+1)
            new[nm]=Elem(nm,'L',gx,gy,rec(cuts[i],cuts[i+1],c,d),R)
    hv.Ref=old
    for nm in ('E1','E2','Qa','Qb','O1','O2','F1','F2'): new[nm]=els[nm]
    G.els=new; G.names=list(new); G.sh=sh; G.par=dict(R=R,sh=sh,N=N,M=M,s2=s2,s3=s3,psm=psm,s4=G.par['s4'])
    G.inter=[l for l in G.inter if 'T' not in l[0]]; G.axis=[l for l in G.axis if 'T' not in l[0]]
    ring=lambda i,j:('N%d'%j if i==k-1 else 'M%d_%d'%(j,i))
    for i in range(k-1):
        for j in (1,2): G.inter.append((ring(i,j),'E',ring(i+1,j),'W','s'))
        G.inter.append((ring(i,1),'N',ring(i,2),'S','p')); G.axis+=[(ring(i,1),'S'),(ring(i,2),'N')]
    G.hole=[(ring(0,1),'W'),(ring(0,2),'W')]; G.setup(); return G
# hole boundary rows are added through a hook in Grid.setup
def Reff(G,q):
    A=0
    for nm,k in G.hole:
        e=G.els[nm]; ed=e.edge(k); w=quadw(e.y)*(e.Y2.max()-e.Y2.min())/2; r=e.ref
        A+=np.dot(w,r.esb[ed]*np.exp(r.c.a[0][ed])*np.exp(q[nm][ed,1])*np.sqrt(q[nm][ed,4]))/2
    return np.sqrt(A)
