"""Hostile check of RAISED-LEG.md: the 1/X term at the D(-1) edges, its cut, and what else it touches.  About a minute.
python3 check_review_raised_leg.py   Uses the matter correlators of check_raised_leg.py; the edge term, the cut shifts and the
wave quadrature are done again here.  Shifts are in units of the largest unmarked entry; columns [F on w+, F on w, sym, q.eps]."""
import os, sys, time
os.environ.setdefault('OMP_NUM_THREADS','1'); sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); T0=time.time()
import numpy as np
from scipy.special import roots_jacobi, ellipk, ellipe
import check_raised_leg as R
F4=R.F4; Geo=F4.Geo; S4=F4.S; gl=F4.gl; Gul,F0=F4.Gul,F4.F0; mx=lambda A:abs(A).max()
def say(*a): print(*a,' [%.0f s]'%(time.time()-T0),flush=True)
# ------------------------------------------------------------------ the 1/X coefficient, its x0-primitive and the segment's own
class Log:
    """wave density -> c/X at a D(-1) edge: c=+-4 <q.dX(Y) eps.dX(x0) tau tau> at k=0; prim: eps.dX(x0) replaced by eps.X(x0)"""
    def __init__(s,p,q,ep,pol=None): s.g=g=Geo(p); s.T=2*(R.W4.ellipe(g.m)/g.K-g.m1); s.q,s.ep,s.pol=q,ep,pol; s.J=4*np.einsum('abcd,mae,kcf->mkebfd',F0,Gul,Gul)
    def dd(s,a,b): return s.g.zP(a-b+0j)[1]+s.g.zP(a+b+0j)[1]
    def d0(s,a,b): return s.g.zP(a-b+0j)[0]-s.g.zP(a+b+0j)[0]
    def c(s,X0,Y,x0,prim=False):
        Y,x0=np.broadcast_arrays(np.asarray(Y,float),np.asarray(x0,float)); y=X0+1j*Y; q,e=s.q[:4],s.ep[:4]; f=s.d0 if prim else s.dd; o=np.zeros_like(y)
        M=(f(y,x0)*s.T*(q@e))[...,None,None]*np.eye(4)+(s.dd(y,o)*f(s.g.c3+o,x0))[...,None,None]*np.outer(q,e)+(f(o,x0)*s.dd(s.g.c3+o,y))[...,None,None]*np.outer(e,q)
        return (1 if X0==0 else -1)*np.einsum('...mk,mkebfd->...ebfd',M,s.J)
    def fit(s,dens,X0,Y,h,n=7):
        sx=1 if X0==0 else -1; Y=np.atleast_1d(Y); h=np.broadcast_to(h,Y.shape); t=np.arange(1,n+1.); V=np.linalg.inv(np.vander(t,n,increasing=True)/t[:,None]**2)[1]
        P=X0+sx*h[:,None]*t+1j*Y[:,None]; return np.einsum('j,ij...,i->i...',V,dens(P.ravel()).reshape(P.shape+(2,)*4),h)
    def cV(s,X0,Y,d):
        g=s.g; h=.01*np.minimum(np.minimum(Y,g.Kp-Y),g.K); h=np.minimum(h,.01*np.hypot(Y,d)) if X0==0 else h
        return s.fit(lambda u:R.Seg(g,'c',d,u,s.q,0*s.q,s.ep).val(s.pol),X0,Y,h)
def setup(p,ref,seed,la=.1): a=.1*la*la; q,l,pol,k,ep=F4.kin2(a,seed,beta=1.5*a,ref=ref); return Log(p,q,ep,pol),S4.sd(k,ep)
def unm(g,F,X,W): U=sum(w*(F4.Lmap(g,x)@F).reshape(2,2,2,2) for x,w in zip(X,W)); u=F4.proj(U); s=max(mx(u[1]),mx(u[2])); return lambda M:np.array([mx(F4.proj(M)[i])/s for i in (1,2,3,0)])
# ------------------------------------------------------------------ predicted effect of F4.nodes' mixed cut, from c alone
def mixed(L,x0,n=8):
    """(1/4pi) int c(r) log r dr over the corner tiles: value with cut X=delta r there, minus value with cut X=delta"""
    g=L.g; r=0
    for x1,x2,y1,y2,v,_ in F4.tiles(g.K,g.Kp,x0):
        if v is None or v==4: continue
        H=y2-y1; lo=.01*min(H,x0,g.K-x0); ed=[lo]
        while ed[-1]*3<H: ed.append(ed[-1]*3)
        if len(ed)>1 and H/ed[-1]<1.3: ed.pop()
        ed.append(H); X0=0 if v in (0,3) else g.K; Y=lambda y:y if v in (0,1) else g.Kp-y
        for a,b in zip(ed[:-1],ed[1:]): t,w=gl(n,np.log(a),np.log(b)); y=np.exp(t); r=r+np.einsum('i,i...->...',w*y*t,L.c(X0,Y(y),x0))
        r=r-L.c(X0,Y(lo),x0)*lo*(np.log(lo)+1)
    return r/(4*np.pi)
# ------------------------------------------------------------------ own quadrature, one cut X>delta (D3 edge and photon convergent)
def gj(n,b,hi): x,w=roots_jacobi(n,0,b); t=.5*(x+1); return hi*t,w/2**(b+1)*hi*t**(-b)
def own(g,dens,x0,a,gg,n):
    K,Kp=g.K,g.Kp; m=min(K,Kp); l=m/2; rho=.22*m; P=[];W=[]; b=2*a-2; s=.5*(1+np.cos((np.arange(n)+.5)*np.pi/n)); VI=np.linalg.inv(np.vander(s,n,increasing=True)); j=np.arange(2,n)
    add=lambda z,w:(P.append(np.ravel(z)),W.append(np.ravel(w))); fp=lambda d:np.r_[-1,np.log(d),1/(j-1.)]/d
    S=.5*s; w0=fp(.5)@VI*S**2; wl=2*VI[1]*S**2; s2,w2=gl(n,.5,1); S=np.r_[S,s2]; w0=np.r_[w0,w2]; wl=np.r_[wl,0*w2]; Yn=rho*s; lr=np.log(rho)
    u0=(np.r_[-1,np.log(rho/l),1/(j-1.)]/rho)@VI*Yn**2; ul=(np.r_[-lr-1,.5*lr*lr,lr/(j-1)-1/(j-1.)**2]/rho)@VI*Yn**2; e0=VI[1]/rho*Yn**2
    for vx,sx in ((0,1),(K,-1)):
        for vy,sy in ((0,1),(Kp,-1)):
            A,B=np.meshgrid(Yn,S,indexing='ij'); add(vx+sx*A*B+1j*(vy+sy*A),(np.outer(u0,w0)+np.outer(ul,wl)+np.outer(e0,w0*.5*np.log(1+S*S)))*A)   # cut s>delta/Y
            x,wx=gj(n,b,1); A,B=np.meshgrid(Yn,x,indexing='ij'); add(vx+sx*A+1j*(vy+sy*A*B),(np.outer(u0,wx)+np.outer(e0,wx*.5*np.log(1+x*x)))*A)
    ed=[rho]
    while ed[-1]*2<Kp/2: ed.append(2*ed[-1])
    for a1,b1 in zip(ed,ed[1:]+[Kp/2]):
        for y,wy in zip(*gl(n,a1,b1)):
            d=min(K/4,y); o=[(d*s,fp(d)@VI*(d*s)**2)]; lo=d
            while lo<K/2-1e-12: hi=2*lo if K/2-2*lo>.3*lo else K/2; o.append(gl(n,lo,hi)); lo=hi
            X=np.concatenate([v[0] for v in o]); w=np.concatenate([v[1] for v in o]); X=np.r_[X,K-X]; w=np.r_[w,w]*wy; add(X+1j*y,w); add(X+1j*(Kp-y),w)
    def box(x1,x2,base,sy):
        if x2-x1<1e-9: return
        e=np.linspace(x1,x2,max(1,int(np.ceil((x2-x1)/(1.2*rho))))+1); y,wy=gj(n,b,rho)
        for u,v in zip(e[:-1],e[1:]): x,wx=gl(n,u,v); A,B=np.meshgrid(x,y,indexing='ij'); add(A+1j*(base+sy*B),np.outer(wx,wy))
    h=min(rho,x0-rho,K-rho-x0); box(rho,K-rho,Kp,-1); box(rho,x0-h,0,1); box(x0+h,K-rho,0,1); r,wr=gj(n,2*gg-1,1)
    for sg in (1,-1):
        t,wt=gj(n,b,1); A,B=np.meshgrid(r,t,indexing='ij'); add(x0+sg*h*A+1j*h*A*B,np.outer(wr,wt)*h*h*A); t,wt=gl(n,0,1); A,B=np.meshgrid(r,t,indexing='ij'); add(x0+sg*h*A*B+1j*h*A,np.outer(wr,wt)*h*h*A)
        if rho>h+1e-9: x,wx=gl(n,0,h); y,wy=gl(n,h,rho); A,B=np.meshgrid(x,y,indexing='ij'); add(x0+sg*A+1j*B,np.outer(wx,wy))
    P=np.concatenate(P);W=np.concatenate(W); return -sum(np.tensordot(W[i:i+2000],dens(P[i:i+2000]),(0,0)) for i in range(0,len(P),2000))/(4*np.pi)
# ------------------------------------------------------------------ change of the answer when the cut is X>delta f(Y,x0)
def shapes(p,ref,seed,dm,shp,nx=8,n=10):
    """{name:(bulk, bulk+segment)}; shp: name->(f(y,x0,Y), power of Y at the corners)"""
    L,F=setup(p,ref,seed); g=L.g; d=dm*min(g.K,g.Kp); X,W=R.grid(g,d,nx); nrm=unm(g,F,X,W); ed=[.02*d]
    while ed[-1]*2.2<g.Kp/2: ed.append(ed[-1]*2.2)
    Y=[];w=[]
    for a,b in zip(ed,ed[1:]+[g.Kp/2]): t,v=gl(n,np.log(a),np.log(b)); Y.append(np.exp(t)); w.append(v*np.exp(t))
    Y=np.concatenate(Y); w=np.concatenate(w); N=len(Y); Y=np.r_[Y,g.Kp-Y]; w=np.r_[w,w]; y0=ed[0]; o={k:[0,0] for k in shp}
    for X0 in (0,g.K):
        y=X0+1j*Y; cs=[(v,x,L.c(X0,Y,x),1) for x,v in zip(X,W)]+[(1,d,L.cV(X0,Y,d),0)]
        for k,(f,pw) in shp.items():
            for v,x,D,bulk in cs:
                lf=np.log(f(y,x,Y)*np.ones(2*N)); r=np.einsum('i,i...->...',w*lf,D)
                for i,z in ((0,Y[0]),(N,g.Kp-Y[N])): r=r+D[i]*z*z*(-(lf[i]+pw*np.log(y0/z))-pw)/y0
                o[k][1]=o[k][1]+v*r/(4*np.pi); o[k][0]=o[k][0]+bulk*v*r/(4*np.pi)
    return {k:[nrm(M) for M in v] for k,v in o.items()}
# ------------------------------------------------------------------ W4 engine with its two index slips repaired
def w4(fix=True):
    s=open(os.path.join(HERE,'check_w4_wave.py')).read().split('# ---- 1. integrand')[0]
    for a,b in (("X=ei.T@X@di; Y=ei.T@Y@di","X=X@di; Y=Y@di"),("X=ei.T@slash(p)[:2,2:]@di","X=slash(p)[:2,2:]@di"),("X=np.einsum(si,Ti@Vj,F0)","X=np.einsum(si,Vj@Ti,F0)")):
        if fix and a in s: s=s.replace(a,b)
        if not fix and a not in s: assert s.count(b)==1; s=s.replace(b,a)   # check_w4_wave.py was repaired on 1 Jan 2027: put the published slip back
    d={'__name__':'w4'}; exec(compile(s,'w4','exec'),d); return d
if __name__=='__main__':
    # 1. index slip: as z'->z the antisymmetric part of <p.psi(z) p'.psi(z')> must be the current (p.psi)(p'.psi), known from its Ward identity
    rng=np.random.default_rng(0); p_=rng.normal(size=4); w=rng.normal(size=4); pp=w-p_*(w@p_)/(p_@p_); x=Geo(.45).m; z=.3+.4j; e=1e-5; t=lambda z:(z,z-x,z-1); er=[]
    TT=F4.tgen(np.r_[p_,np.zeros(6)],np.r_[pp,np.zeros(6)]); rhs=sum(F4.act(TT,i,F0[None])[0]/v for i,v in enumerate(t(z)))
    for tw in (R.OLD[0],R.two_ok):
        f=lambda P,Q,a,b:tw(P,Q,[np.array([v]) for v in t(a)],[np.array([v]) for v in t(b)])[0]/np.sqrt(a*(a-x)*(a-1))/np.sqrt(b*(b-x)*(b-1)); N=f(p_,p_,z,z); i=np.argmax(abs(F0)); n=N.ravel()[i]/F0.ravel()[i]/(p_@p_)
        er.append(mx((f(p_,pp,z+e,z-e)-f(p_,pp,z,z))/(2*e*n)-rhs)/mx(rhs))
    assert er[0]>.5 and er[1]<1e-3; say('1 mixed contraction against the current Ward identity: as published off by %.1f, repaired %.0e'%tuple(er)); R.engine(1)
    # 2. the 1/X term
    L,F=setup(.45,'tangent',3,1e-2); g=L.g; er=[]
    for X0 in (0,g.K):
        for Y in np.array([.15,.45,.8])*g.Kp:
            x0=.3*g.K; c=L.c(X0,Y,x0); h=1e-4; er.append([mx(L.fit(lambda u:F4.density(g,u,L.q,L.pol,x0,0*L.q,L.ep),X0,Y,.003*min(g.K,g.Kp))[0]-c)/mx(c),mx((L.c(X0,Y,x0+h,True)-L.c(X0,Y,x0-h,True))/(2*h)-c)/mx(c),mx(L.c(X0,Y,g.K,True))/mx(c)])
    er=np.max(er,0); assert er[0]<1e-3 and er[1]<1e-6 and er[2]<1e-12; say('2 1/X coefficient = 4 q.dX eps.dX(x0): error %.0e; it is an x0-derivative (%.0e) whose primitive vanishes at x0=K (%.0e)'%tuple(er))
    # 3. published misfits from that term alone
    for p,gr,pub in ((.45,'F4 6',19.55),(.1,'F4 6',4.84),(.45,'cut .1',1.81),(.45,'cut .05',2.69),(.1,'cut .1',1.86),(.45,'F4 12',None)):
        L,F=setup(p,'tangent',3); g=L.g; X,W=F4.x0nodes(g.K,g.Kp,int(gr[3:])) if gr[0]=='F' else R.grid(g,float(gr[3:])*min(g.K,g.Kp),8); s=unm(g,F,X,W)(sum(w*mixed(L,x) for x,w in zip(X,W)))[0]
        assert pub is None and s>50 or pub and abs(s/pub-1)<.03; print('   p=%.2f, x0 grid %-7s predicted %.2f, published %s'%(p,gr,s,pub))
    say('3 the mixed cut alone gives the published misfits; on a finer x0 grid (F4 12) it does not converge')
    # 4. own quadrature against F4.nodes, old cut and one cut
    g=Geo(.45); a=.8; q,l,pol,k,ep=F4.kin2(a,3,beta=.5); gg=a+2*(k[:4]@q[:4]).real; x0=.45*g.K; D=lambda u:F4.density(g,u,q,pol,x0,k,ep); A=own(g,D,x0,a,gg,11); B=R.quad(g,x0,D,gg,a,8); C=B+R.recut(g,x0,D)
    assert mx(B-A)>.3*mx(A) and mx(C-A)<5e-3*mx(A); say('4 full wave integral, separate one-cut quadrature: F4.nodes off by %.2f, with recut by %.4f'%(mx(B-A)/mx(A),mx(C-A)/mx(A)))
    L,F=setup(.9,'tangent',3,.05); d=.05*L.g.K; D=lambda u:R.Seg(L.g,'c',d,u,L.q,0*L.q,L.ep).val(L.pol); X,W=R.grid(L.g,d,5); nr=unm(L.g,F,X,W); A=[R.recut(L.g,d,D,n) for n in (9,12,15)]; z=[nr(A[i]-A[2])[0] for i in (0,1)]; assert z[0]>.02 and z[1]<.002
    say('4b recut default n=9 on tall tiles (p=.9, true x=%.2f) is off by %.3f of the unmarked disc; n=12 by %.4f'%(L.g.m,*z))
    # 5. does the cut shape matter?
    for p,ref,seed in ((.45,'tangent',3),(.45,'normal',7)):
        g=Geo(p); l=min(g.K,g.Kp)/2; sh={'angular near each w':(lambda y,x,Y:np.minimum(np.minimum(Y,g.Kp-Y)/l,1),1),'exp(Y)':(lambda y,x,Y:np.exp(Y/g.Kp),0),'depends on x0':(lambda y,x,Y:1+.5*np.cos(np.pi*Y/g.Kp)*np.cos(np.pi*x/g.K),0)}; o=[shapes(p,ref,seed,d,sh) for d in (.1,.05,.025)]
        for n_ in sh: print('   p=%.2f %-7s f=%-20s bulk alone, largest entry'%(p,ref,n_),np.round([v[n_][0].max() for v in o],2),' with segment',np.round([v[n_][1].max() for v in o],3))
        for n_ in list(sh)[:2]: assert o[2][n_][0].max()>5 and o[2][n_][1].max()<.02 and o[2][n_][1].max()<.35*o[0][n_][1].max()
        assert o[2]['depends on x0'][1].max()>.3
    say('5 cuts f(Y): shift goes to 0 with delta (columns .1,.05,.025) once the segment is added. Cuts that depend on x0 do shift the disc')
    # 6. W4
    A,B=w4(0),w4(1); g=A['Geo'](.3); tt=np.arange(1,9.); V=np.linalg.inv(np.vander(tt,8,increasing=True)/tt[:,None]**2); q,l,pol=A['kin'](.1,3,'tangent'); h=.006*g.Kp
    c=max(mx(V[1]@A['project'](*A['density'](g,h*tt+1j*Y*g.Kp,q,pol))[0])*h for Y in (.3,.45,.7)); assert c<1e-4; r={}
    for ref,seed in (('tangent',3),('normal',7)):
        for a in (.1,.0125): q,l,pol=A['kin'](a,seed,ref); r[ref,a]=[D['contact'](.3,q,pol,a,n=8,nr=8) for D in (A,B)]
    T=lambda k,i:mx(r[k][i][1]); assert all(abs(v[0][0]-v[1][0])<1e-7 for v in r.values()) and abs(T(('tangent',.1),1)-T(('normal',.1),1))<1e-4<abs(T(('tangent',.1),0)-T(('normal',.1),0)) and T(('tangent',.0125),1)<.4*T(('tangent',.1),1)
    say('6 W4: 1/X coefficient %.0e, so no cut problem. Repair leaves the singlet alone; triplet at p=.3, a=.1,.0125: %.4f, %.4f -> %.4f, %.4f, now the same for both rays'%(c,T(('tangent',.1),0),T(('tangent',.0125),0),T(('tangent',.1),1),T(('tangent',.0125),1)))
    # 7. picture independence on the unmarked disc
    k,ep=F4.photon(5); k=k*1e-3; q0=0*k; Tg=F4.tgen(2*k[:4],ep[:4]); act4=lambda i,M:np.moveaxis(np.tensordot(M,Tg[2:,2:],axes=([i],[0])),-1,i); sw=lambda M:np.transpose(M,(1,0,3,2)); co=lambda M,i:F4.proj(M)[i][0]; ref=co(act4(0,np.einsum('ac,bd->abcd',F4.Dd,F4.Dd)),1); rr=lambda M,i:(co(M,i)/ref).real; er=[]
    for x in (.1,.3,.49):
        K,E,m1=ellipk(x),ellipe(x),1-x; g=Geo((np.pi/2/K)**2); pre=1/(8*x*m1*K*K); X,W=F4.x0nodes(g.K,g.Kp,12); D=lambda t:F4.density(g,None,q0,None,np.array([t+0j]),k,ep,wave=False)[0]; I=sum(w*D(t) for t,w in zip(X,W))*pre
        t=min(g.K,g.Kp)*.03*np.arange(1,8); V=np.linalg.inv(np.vander(t,7,increasing=True)/t[:,None]); v=np.einsum('j,j...->...',V[1],np.array([R.Seg(g,'c',y,None,None,k,ep).val(None)[0] for y in t]))*pre
        V2=np.linalg.inv(np.vander(t,7,increasing=True)/t[:,None]**2); r0,rK=[np.einsum('j,j...->...',V2[1],np.array([D(y) for y in s])) for s in (t,g.K-t)]
        o=np.ones(1); B=R.num([[0,-x*o,-o,-o],[0,0,(x-1)*o,-o],[0,0,0,-o],[0]*4],4,1)[0]/(m1*K*K); Z=I+v; lam=(E-m1*K)/(x*m1*K); al=(2*np.log(K/2)+np.log(m1))/K**2
        er.append([mx(r0+sw(rK))/mx(r0),mx(Z+sw(Z)-(act4(0,B)+act4(1,B))/x)/mx(Z),abs(rr(I,2)+lam*al),abs(rr(I,1)+rr(I,2)-(1/m1-lam)/K**2),abs(rr(v,1)-lam/K**2)]); his=rr(v,1)-rr(I,1)-rr(I,2); assert abs(his-(2*lam-1/m1)/K**2)<2e-5; print('   x=%.2f reported remainder %.5f = (2 lam-1/(1-x))/K^2, over x/(1-x) %.4f (-1/(2 pi^2)=%.4f)'%(x,his,his*m1/x,-1/(2*np.pi**2)))
    er=np.max(er,0); assert er[0]<1e-3 and er[1]<1e-4 and er[2:].max()<2e-5
    say('7 mirror chart has the opposite sign for F (log terms match to %.0e); then raised-w+ minus raised-w chart = (T1+T2)B/(x(1-x)K^2), error %.0e'%(er[0],er[1]))
    say('all assertions passed')
