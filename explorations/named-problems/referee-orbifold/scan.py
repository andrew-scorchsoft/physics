from modular import *
H=F(1,2)
def A(n,w,*r): return np.array([F(n),F(w),0,0,0,0]+[F(t) for t in r],dtype=object)
X={'i':A(H,-H,H,H,0,0),'j':A(-H,H,H,H,0,0),'k':A(H,H,H,-H,1,0)}
def act(M,p): return Bf.dot(M.dot(vF(np.array(B.inv().tolist(),dtype=object)).dot(p)))
sols=pickle.load(open('ref_lifts.pkl','rb'))
et=vF(np.array(eta.tolist(),dtype=object))
def nrm(p): return p.dot(et).dot(p)
oc=osc_const(); OC=oc[0]*oc[1]; FERM=cmath.exp(1j*pi/4)
def analyse(ai,aj,full=False):
    g={'i':Lift(Mi,ai),'j':Lift(Mj,aj)}; g['k']=g['i']*g['j']; m=g['i']*g['i']; assert (g['k']*g['k']).same(m)
    out={}
    # level matching: p^2/2 in Z/2 on K_-1*+v ; Z/4 on K_i*+v_i
    def lm(h,n):
        V,Gk,Gi,v=sector(h); r=len(v); ok=True
        for a in itertools.product(range(2),repeat=r):
            c=v+Gi.dot(np.array(a,dtype=object)); ok&=((c.dot(Gk).dot(c)*n/2).denominator==1)
        # also bilinear part
        for a in range(r):
            for b in range(r):
                ok&=((Gi[a,b]*n).denominator==1)
        return ok
    out['LM']={'m':lm(m,2),**{h:lm(g[h],4) for h in 'ijk'}}
    out['vec']={h:incoset(g[h],0*X['i']) for h in 'ijk'}; out['m0']=incoset(m,0*X['i'])
    out['deg']={h:math.sqrt(4/float(det(kdata(g[h])[1]))) for h in 'ijk'}  # filled below for i: det(1-M) on N_g
    out['axis']={h:incoset(m,X[h]) for h in 'ijk'}
    out['tr']={h:complex(gauss(g[h],[X[h]])[0]*OC*FERM) for h in 'ijk'}
    out['trm']={h:complex(gauss(g[h],[-X[h]])[0]*OC*FERM) for h in 'ijk'}
    return out
if __name__=='__main__':
    for h,M in (('i',Mi),('j',Mj),('k',Mi*Mj)):
        Mn=np.array(M.tolist(),dtype=object); print(h,'axis fixed',(act(Mn,X[h])==X[h]).all(),'others flipped',[(act(Mn,X[o])==-X[o]).all() for o in 'ijk' if o!=h],'x in K*',None)
        V,Gk,Gi=kdata(Lift(M,[0]*10)); print('  K_g det',det(Gk),'Gram',Gk.astype(int).tolist())
    V,Gk,Gi=kdata(Lift(Mi*Mi,[0]*10)); print('K_-1 det',det(Gk),'rank',V.shape[1])
    f=lambda z:'%+.3f%+.3fi'%(z.real,z.imag)
    names=[(str(n),x[:10],x[10:]) for n,x in enumerate(sols)]+[('file%d'%n,*q) for n,q in enumerate(ph_files())]
    for n,ai,aj in names:
        o=analyse(ai,aj)
        print(n,'LM',''.join('01'[o['LM'][h]] for h in 'mijk'),'0 in m',o['m0'],'vec ijk',[int(o['vec'][h]) for h in 'ijk'],'axes',[int(o['axis'][h]) for h in 'ijk'],'tr',[f(o['tr'][h]) for h in 'ijk'],[f(o['trm'][h]) for h in 'ijk'])
