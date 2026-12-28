# throat radii of the round problem at the 2012 paper's particle (mL=10), whole window of charge
import sys;from full import *
De=1.5+102.25**.5
def gr(r,p,L,free): s=newgrid(De,r,a=.15*min(1,.6/p),L=L);s.free=free;return s
def edge(q):
    G=(20*q)**2;a=609-3*G;b=103-G;return ((-b+np.sqrt(b*b-a+0j))/(2*a))**.5
def out(tag,k):
    i=k.info();q=k.q/20;r=i['r'];print('%s q=%.7f r=%.5f edge=%.5f nu=%.4f M=%.4f N=%.4f sigma0=%.3f dE=%.0e con=%.0e'%(tag,q,r,edge(q).real,k.nu,10*(r+2*r**3),5*r*(1+3*r*r)**.5/q,2*i['phi0'],i['dE'],i['con']),flush=True)
S0=goto(start(8.),8.,De,1.1,L=1e14)
# up along the edge with a very long throat
S=S0
for q in (.675,.68,.69,.70,.705,.7071,.709,.71,.711,.7115,.712):
    r1=edge(q).real
    while S is not None and abs(np.log(r1/S.u[0][-1]))>1e-12:
        r=S.u[0][-1]*np.exp(np.clip(np.log(r1/S.u[0][-1]),-.03,.03));g=gr(r,S.u[3][0],1e40,True);S=g.solve(S.interp(g),S.q,0.,'r',r,maxit=25)
    if S is None: print('fail',q);break
    out('edge',S)
# find where the log piece vanishes, then go down in charge on the fast mode
S=S0
for r in np.linspace(1.1,1.0,60):
    g=gr(r,S.u[3][0],1e14,True);k=g.solve(S.interp(g),S.q,0.,'r',r,maxit=25)
    if k is None or sl(k)<0: break
    S=k
g=gr(S.u[0][-1],S.u[3][0],1e10,False);z=g.solve(S.interp(g),S.q,0.,'nu',0.,maxit=30);out('switch',z)
F=[];
k=march(z,De,-1,.03,140,'f',pmax=2.2)
ks=[p[1] for p in k if p[0]!='S'];i=min(range(len(ks)),key=lambda j:ks[j].q);print('lowest charge q=%.6f r=%.5f sigma0=%.3f of %d'%(ks[i].q/20,ks[i].u[0][-1],2*ks[i].u[3][0],len(ks)))
for q in (.67,.66,.65,.62,.60,.59,.584,.58,.57,.565,.56,.559,.558):
    for a,b in zip(ks[:-1],ks[1:]):
        if (a.q/20-q)*(b.q/20-q)<=0:
            y=solve_at(a if abs(a.q-20*q)<abs(b.q-20*q) else b,'f',De,'q',20*q)
            if y: out('fast',y)
