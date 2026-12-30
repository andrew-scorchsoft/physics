import sys,time; from coords11d import *
f=struct(su3()); sp=Space(f,list(range(6)),[6,7]); md=modes(sp); print({k:len(v) for k,v in md.items()})
js=sp.inv(4,False,False)
def solve(s1,s2=None,**kw):
    def un(p):
        a=[1/s1,1/p[4],1.]; met=np.diag(np.repeat(a,2)); return met,p[3],sum(c*j for c,j in zip(p[:3],js))
    fix=(lambda p: np.append(p,s2)) if s2 else (lambda p:p)
    def fun(q): p=fix(q); met,L,G=un(p); r=residual(*background(sp,met,L,G),**kw); return np.concatenate([r.real,r.imag])
    best=None; rng=np.random.default_rng(1)
    for _ in range(12):
        q=np.concatenate([rng.normal(size=3)*2,[1.5]]+([[GUESS]] if not s2 else [])); q=least_squares(fun,q,xtol=1e-15,ftol=1e-15,gtol=1e-15,bounds=([-np.inf]*3+[.3]+([] if s2 else [GUESS-.05]),[np.inf]*3+[5]+([] if s2 else [GUESS+.05])))
        if best is None or q.cost<best.cost: best=q
        if best.cost<1e-20: break
    p=fix(best.x); return p,best.cost,un(p)
if __name__=='__main__':
    PTS=[('p1',2.8773649848,6.6533141223,-5.955153608),('worst',3.2017,1.3986,-4.45275812),('KE',2.,2.,30-6*33**.5)]
    for name,s1,GUESS,x in [q for q in PTS if q[0] in sys.argv[1:]]:
        t=time.time(); p,cost,(met,L,G)=solve(s1); bg=background(sp,met,L,G)
        print(f'\n{name}: s=({s1},{p[4]:.10f}) L={L:.8f} background residual^2={cost:.1e}')
        D=2+(4+x+0j)**.5
        M=matrix(sp,bg,md,L,D); print(M.shape,'gauge-fixed lowest sv at predicted x',svd(M,compute_uv=0)[-3:],time.time()-t,flush=True)
        M=matrix(sp,bg,md,L,2+(4+x+.01+0j)**.5); print('   same at x+0.01',svd(M,compute_uv=0)[-3:],flush=True)
