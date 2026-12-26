# class A: p0 = Q8-fixed momentum of norm -1 in the -1 sector; is x-p0 in K, and what is s_i on it?
from scan import *
from inv import fixed_all
V0=fixed_all([Mi,Mj]); inK=lambda k:all(F(t).denominator==1 for t in vF(np.array(B.inv().tolist(),dtype=object)).dot(k))
for tag,(ai,aj) in (('mine0',(sols[0][:10],sols[0][10:])),('file0',ph_files()[0])):
    gi=Lift(Mi,ai); gj=Lift(Mj,aj); m=gi*gi; G4={'i':gi,'j':gj,'k':gi*gj}; Bi=vF(np.array(B.inv().tolist(),dtype=object))
    out=[]
    for c in itertools.product([F(a,4) for a in range(-8,9)],repeat=3):
        p=Bf.dot(V0.dot(np.array(c,dtype=object)))
        if nrm(p)==-1 and incoset(m,p) and all(inK(X[h]-p) for h in 'ijk'): out.append(p)
        if len(out)>=2: break
    for p in out:
        print(tag,'p0=',[str(t) for t in p],{h:'s=%s'%g.s(np.array([int(t) for t in Bi.dot(X[h]-p)],dtype=object)) for h,g in G4.items()},'modular trace at p0',{h:np.round(gauss(g,[p])[0]*OC*FERM,4) for h,g in G4.items()})
