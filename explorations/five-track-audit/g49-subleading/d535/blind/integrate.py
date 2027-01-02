"""F_word = int dt dlambda ds < B_t D Y X_0 B_lam B_s [X_u V Y W] mu X_p > and N_ref.
Usage: integrate.py TAG Nt Nlam Ns Nq Nring Np [ring|centre]
"""
import numpy as np, sys, json, time
from multiprocessing import Pool
from engine import pt, corr
import chart as C
REFS=[('ref',.3j,.1)]          # label, z1, x1 of the reference state X_0 J(z1)O(x1)|0>
def gl(a,b,n):
    x,w=np.polynomial.legendre.leggauss(n); return a+(b-a)*(x+1)/2,(b-a)/2*w
def polesub(n,b):
    """nodes r_i, weights W_i: sum W_i g_i = int_0^b (g-g(0))/r dr;  c_i: g(0)=sum c_i g_i"""
    r,w=gl(0,b,n); c=np.array([np.prod([(0-r[j])/(r[i]-r[j]) for j in range(n) if j!=i]) for i in range(n)])
    return r, w/r - c*np.sum(w/r), c
def dual(f,t):
    v=f(t+1e-40j); return v.real, v.imag/1e-40
def pset(region,t,Np,M0=None):
    """p positions and velocities in the M0 frame, equal weights"""
    M0=C.frame(region,t) if M0 is None else M0
    if region=='compact':
        L=[lambda t:-1+0*t, lambda t:2-t, lambda t:2*t/(1+t), lambda t:t/2]
        P=[dual(f,t) for f in L]
        v=np.array([p[0] for p in P]); dv=np.array([p[1] for p in P])
        (A,B),(Cc,D)=M0; return (A*v+B)/(Cc*v+D), (A*D-B*Cc)/(Cc*v+D)**2*dv
    if region=='left':
        m=C.jet(lambda r:{'p':C.TG(r)},t,M0)['p']; p,v,_=C.ev(m,np.array([-1,.5,2.])); return p,v
    m=C.jet(lambda r:{'p':C.Mr(r)@C.T(r)@C.f2},t,M0)['p']
    w=np.sqrt(4*C.AL**2*t)*np.exp(2j*np.pi*(np.arange(Np)+.5)/Np)
    p,v,_=C.ev(m,w); return p,v
def chain(Ns,Nq,mirror):
    """list of (name, kind, weights, V, Y, W, u, dV, dY, dW)"""
    tA=C.tA; R=.4; out=[]; I=-1j if mirror else 1j
    def g(s,w): return s*tA+w/(9*(1-s*tA*w)), 1/(9*(1-s*tA*w)**2)
    q,wq=gl(0,1,Nq)
    for s,o in ((+1,+1),(-1,-1)):
        z,dz=g(s,I*q/6); y,dy=g(s,-I*q/6); one=np.ones_like(q)
        out.append(('col'+'-+'[s>0],'col',o*wq,z,y,-s*tA*one,s*tA*one,dz*I/6,-dy*I/6,0*one))
        z,_=g(s,np.array([I/6]));y,_=g(s,np.array([-I/6])); one=np.ones(1)
        out.append(('ver'+'-+'[s>0],'ver',o*one,z,y,-s*tA*one,s*tA*one,0*one,0*one,0*one))
    e1=g(1,I/6)[0]+tA; e2=g(-1,I/6)[0]-tA
    k,wk=gl(0,1,Ns); one=np.ones_like(k)
    for nm,za,zb,xa,xb in (('filA',e1,I*R,-tA,-tA),('filB',I*R,I*R,-tA,tA),('filC',I*R,e2,tA,tA)):
        x=xa+(xb-xa)*k; zeta=za+(zb-za)*k
        out.append((nm,'fil',wk,x+zeta,None,x,None,(xb-xa+zb-za)*one,None,(xb-xa)*one))
    return out
def value(word,region,t,cfg,mirror,join=None,ref=False):
    """integrand in t (or join term) for each chain part, integrated over lambda and s"""
    Nt,Nl,Ns,Nq,Na,Np,x0=cfg
    mm=C.jet(C.CH[region],t,C.frame(region,t))
    legD,legY=('z0','zt') if word==1 else ('zt','z0')
    ex=lambda a:np.asarray(a)[...,None,None,None]
    def leg(k,d=False):
        z,v,_=C.ev(mm[k],0.0); dv=[C.ld0(mm[k]),0.,0.] if d else ()
        return pt(z,[v,0.,0.],dv)
    D,Y,mu=leg(legD,True),leg(legY),leg('zi')
    if join is None:
        p,vp=pset(region,t,Np); Np_=len(p)
        pre=[('B',0)]; post=[('X',pt(ex(p),[ex(vp),0.,0.]))]
    else:
        pa,pb=join    # xi(pb avg)-xi(pa avg)
        pre=[('xi',[(1/len(pb),z) for z in pb]+[(-1/len(pa),z) for z in pa])]; post=[]
    av=lambda f: (np.broadcast_to(f,np.broadcast_shapes(np.shape(f),(1,1,1,1))).mean(axis=0) if join is None
                  else np.broadcast_to(f,np.broadcast_shapes(np.shape(f),(1,1,1,1)))[0])
    A=mm['z1']
    if ref:
        out={}
        for nm,zz,xx in REFS:
            f=[]
            for a in ([0.0] if x0=='centre' else .6*np.exp(2j*np.pi*(np.arange(40)+.5)/40)):
                def q(w): z,v,_=C.ev(A,w); return pt(z,[v,0,0])
                jac=C.ev(A,zz)[2]*C.ev(A,xx)[2]
                ops=pre+[('D',D),('Y',Y),('X',q(a)),('J',q(zz)),('O',q(xx)),('mu',mu)]+post
                f.append(jac*av(corr(ops,1)).sum())
            out[nm]=np.mean(f)
        return out
    lam,wl=gl(0,1,Nl); lam=lam[:,None,None]; wl=wl[:,None,None]
    out={}
    for (nm,kind,ws,zV,zY,zW,u,dV,dY,dW) in chain(Ns,Nq,mirror):
        col=lambda a:np.asarray(a,dtype=complex)[None,:,None]
        def q(w0,dw0):
            w=lam*col(w0); z,v,f=C.ev(A,w); return pt(z,[v,f*col(w0),f*lam*col(dw0)])
        if kind=='fil' or x0=='centre': ring=np.zeros((1,1,1))
        else: ring=(.42*np.exp(2j*np.pi*(np.arange(Na)+.5)/Na))[None,None,:]
        z,v,_=C.ev(A,ring); X0=('X',pt(z,[v,0.,0.]))
        V,W=('V',q(zV,dV)),('W',q(zW,dW))
        if kind=='fil': S=[('B',1),('B',2),V,W]; c=.25
        elif kind=='col': S=[('B',1),('B',2),('X',q(u,0*zV)),V,('Y',q(zY,dY)),W]; c=1.
        else: S=[('B',1),('xi',[(1.,q(zY,dY)['z']),(-1.,q(u,0*zV)['z'])]),V,('Y',q(zY,dY)),W]; c=1.
        f=av(corr(pre+[('D',D),('Y',Y),X0]+S+[('mu',mu)]+post,3))
        f=f.mean(axis=-1,keepdims=True)
        out[nm]=c*(f*wl*ws[None,:,None]).sum()*(-1 if mirror else 1)
    return out
def task(a):
    word,region,t,cfg,mirror,join,ref=a
    return value(word,region,t,cfg,mirror,join,ref)
def run(word,cfg,pool,mirror=False,ref=False):
    """dict region -> dict part -> value, plus pole coefficients"""
    Nt,Nl,Ns,Nq,Na,Np,x0=cfg
    nL=max(6,Nt//2); nR=nL
    rl,Wl,cl=polesub(nL,C.r0)
    tc,wc=gl(C.t0,1-C.t0,Nt)
    pL=pset('left',C.r0,Np,C.M0)[0];pC0=pset('compact',C.t0,Np)[0];pC1=pset('compact',1-C.t0,Np)[0];pR=pset('right',C.r0,Np,C.M0)[0]
    jobs=[(word,'left',r,cfg,mirror,None,ref) for r in rl]+[(word,'compact',t,cfg,mirror,None,ref) for t in tc]\
        +[(word,'right',r,cfg,mirror,None,ref) for r in rl]\
        +[(word,'compact',C.t0,cfg,mirror,(pL,pC0),ref),(word,'compact',1-C.t0,cfg,mirror,(pC1,pR),ref)]
    res=pool.map(task,jobs,chunksize=1); parts=list(res[0])
    G=lambda a,b,w:{k:complex(sum(w[i]*res[a+i][k] for i in range(b-a))) for k in parts}
    n1=nL;n2=n1+Nt;n3=n2+nR
    out={'left':G(0,n1,Wl*rl),'joinL':res[n3],'compact':G(n1,n2,wc),'joinR':res[n3+1],
         'right':{k:-v for k,v in G(n2,n3,Wl*rl).items()}}
    pole={'left':G(0,n1,cl*rl),'right':G(n2,n3,cl*rl)}
    return out,pole
def main():
    tag=sys.argv[1]; cfg=tuple(int(x) for x in sys.argv[2:8])+(sys.argv[8] if len(sys.argv)>8 else 'ring',)
    t=time.time(); S={}
    with Pool(4) as pool:
        for word in (1,2):
            for ref in (True,False):
                o,p=run(word,cfg,pool,ref=ref); S[word,ref]=(o,p)
                parts=list(o['left']); tot=sum(sum(v.values()) for v in o.values())
                print('\nword',word,'REF' if ref else 'F half-chain','total',tot,' pole L',sum(p['left'].values()),' R',sum(p['right'].values()))
                print('   regions',{k:np.round(complex(sum(v.values())),7) for k,v in o.items()})
                if not ref: print('   parts',{k:np.round(complex(sum(v[k] for v in o.values())),7) for k in parts},'\n   poleL parts',{k:np.round(complex(v),7) for k,v in p['left'].items()})
    print('time',time.time()-t)
    json.dump({str(k):[{a:{b:[complex(x).real,complex(x).imag] for b,x in d.items()} for a,d in q.items()} for q in v] for k,v in S.items()},open('out_%s.json'%tag,'w'))
if __name__=='__main__': main()
