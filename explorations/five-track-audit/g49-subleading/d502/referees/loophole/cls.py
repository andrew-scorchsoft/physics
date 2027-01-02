"""Explicit class representatives: gamma^0, source-free part."""
from eng import *
import pickle,time
out,ev,od=pickle.load(open('A.pkl','rb')); B,D=out[12]; GR=basis.GR
t=time.time()
idx=[i for i in range(len(B[0]))]
K=kernel_full(compress([D[0][i] for i in idx])); print('kernel',len(K),time.time()-t,flush=True)
Kp=[comb(v,[B[0][i][1] for i in idx]) for v in K]
for p in Kp: assert d(p)=={}
pickle.dump(Kp,open('ker.pkl','wb'))
res=lambda p:{m:c for m,c in p.items() if not any(n[0] in 'ypqC' for n in nm(m))}
kr=rk([res(p) for p in Kp]); ir=rk([res(p) for p in D[-1]]); print('restricted to gamma=phi=psi=c3=0: kernel',kr,'image',ir,'classes visible',kr-ir)
# same without c3
