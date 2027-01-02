"""Engine sanity, no physics input: two-point norms, graded cyclicity, closedness of the total form, tie to beta.T2."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','row'))
from engine import *
from rowdefs import *
import beta as _b, check_faces as cf
m.mp.dps=60
# 1. dual pairs are unit normalised on both sides (MSV eq. for <phi_-|phi_+>=delta)
for A,B,M in ((lambda x:VY(x,[],'Y'),lambda x:D(x,[]),TRIV),(lambda x:VW(x,[],'a'),lambda x:Ws(x,[],'b'),two('a','b')),
              (lambda x:VMu(x,[],'a'),lambda x:VMus(x,[],'b'),two('a','b',1))):
    for x,y in ((.3,1.1),(2,-1)):
        for P in ([A(x),B(y)],[B(x),A(y)]):
            r=correlator(P,M); assert abs(r[()]-1)<1e-12,r
print('1. <phi_r|phi^r>=1 in both orders for (Y,D),(W,W*),(mu,mu*) PASS')
h=m.mpf(10)**-12
def d(q0,a,f):
    def at(s): q=list(q0); q[a]+=s*h; return f(q)
    return (8*(at(1)-at(-1))-(at(2)-at(-2)))/(12*h)
# 2a. one bulk, three boundary: Omega_1(Lambda,mu,Y,Wbar*) needs both PCOs in the e^{2phi} branch, so it is complete here.
#     coordinates x_J,x_Jbar,x_mu,x_Y,x_W*,log a_W*,p1,p2
q1=[m.mpc('.35','.8'),m.mpc('.35','-.8'),m.mpf('-.7'),m.mpf('.9'),m.mpf('2.3'),m.mpf(0),m.mpc('-.2','1.6'),m.mpc('1.5','-1.2')]
def om1(q,a):
    V=[[1 if k==a else 0] for k in range(8)]
    r=correlator([Lam(q[0],q[1],V[0],V[1]),VMu(q[2],V[2],'m'),VY(q[3],V[3],'Y'),Ws(q[4],V[4],'s',V[5]),PCO(q[6],V[6],1),PCO(q[7],V[7],2)],JMO('m','s'))
    return r.get(('dt0',),0)
worst=big=0
for a,b in itertools.combinations(range(8),2):
    t=[d(q1,a,lambda q:om1(q,b)),-d(q1,b,lambda q:om1(q,a))]; worst=max(worst,abs(sum(t))); big=max(big,abs(t[0]))
print('2a. d Omega_1(Lambda,mu,Y,Wbar*)=0 on all 28 coordinate planes, PCO directions included: max ratio',m.nstr(worst/big,3)); assert worst<1e-20*big
# 2b. four-open Omega_2: components with one vertical leg are complete (no e^phi G can appear); d over (any,p1,p2) vanishes
q0=[m.mpf(s) for s in('-.4','.6','1.3','3.2','0')]+[m.mpc('.3','1.7'),m.mpc('2.1','1.4')]
def om(q,a,b):
    V=[[1 if k==a else 0, 1 if k==b else 0] for k in range(7)]
    r=correlator([D(q[0],V[0],V[4]),VY(q[1],V[1],'Y'),VW(q[2],V[2],'W'),VW(q[3],V[3],'N'),PCO(q[5],V[5],1),PCO(q[6],V[6],2)],two('W','N'))
    return r.get(('dt0','dt1'),0)
worst=big=0
for a in range(5):
    t=[d(q0,a,lambda q:om(q,5,6)),-d(q0,5,lambda q:om(q,a,6)),d(q0,6,lambda q:om(q,a,5))]
    worst=max(worst,abs(sum(t))); big=max(big,max(map(abs,t)))
print('2b. d Omega_2(D,Y,W,Wbar) on the five planes (x,p1,p2): max ratio',m.nstr(worst/big,3)); assert worst<1e-20*big
# 3. the vertical integral of this Omega_2 is the T2 of check_faces.py times one constant
P4=dict(D=q0[0],Y=q0[1],X=q0[2],N=q0[3])
rat=[]
for v4,(p,e) in ((dict(X=.5,D=-.2,Y=.9,N=.3,L=-.7),((m.mpc(-1.5,.8),m.mpc(2.1,1.4)),(m.mpc(-.4,1.9),m.mpc(1.2,2.3)))),
                 (dict(X=-.3,D=.8,Y=.25,N=1.1,L=.4),((m.mpc(.2,1.8),m.mpc(1.1,1.9)),(m.mpc(1.7,1.2),m.mpc(-1,1.6))))):
    v4={k:m.mpf(x) for k,x in v4.items()}
    want=cf.T2(P4,v4,*p)-cf.T2(P4,v4,*e)          # transgression from e to p, reference cancels
    def leg(k):                                    # move PCO k from e to p (the other one at e if k=0, at p if k=1)
        def f(s):
            z=[e[0],p[1]] if k==0 else [e[0],e[1]]
            pp=[None,None]; pp[1]=e[1]+s*(p[1]-e[1]) if k==1 else p[1]; pp[0]=e[0]+s*(p[0]-e[0]) if k==0 else e[0]
            vp=[[0,0],[0,0]]; vp[k]=[p[k]-e[k],0]
            r=correlator([D(P4['D'],[0,v4['D']],[0,v4['L']]),VY(P4['Y'],[0,v4['Y']],'Y'),VW(P4['X'],[0,v4['X']],'W'),VW(P4['N'],[0,v4['N']],'N'),PCO(pp[0],vp[0],1),PCO(pp[1],vp[1],2)],two('W','N'))
            return r.get(('dt0','dt1'),0)
        return f
    m.mp.dps=20; got=m.quad(leg(1),[0,.5,1],maxdegree=5)+m.quad(leg(0),[0,.5,1],maxdegree=5); m.mp.dps=60
    rat.append(got/want)
print('3. int_t Omega_2(D,Y,W,Wbar) / T2 =',[m.nstr(r,12) for r in rat]); assert abs(rat[0]-rat[1])<1e-8*abs(rat[0])
