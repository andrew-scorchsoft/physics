# track solution near the fold at q_W -> walk the fold up in a -> fine map of the top on two grids
from fc import *
import subprocess
f,tag,h=sys.argv[1],sys.argv[2],float(sys.argv[3])
P,u,a,q2=start(f); z=np.load(f); P.ref=np.ascontiguousarray(z['ref']); F=[fold_on(P,u,a,q2,(z['T0'],0.),1.,tag)]; x=np.round((np.floor(a/h+1e-6)+1)*h,6)
while len(F)<12:
    g=None
    for m in (.0051,.0026): 
        g=stepa(F[-1],x,tag,1.,sub=max(1,int(np.ceil(abs(x-F[-1][2])/m))))
        if g: break
    if not g: print('stopped'); break
    F.append(g); x=np.round(x+h,6)
    if g[5]<F[-2][5]: break
o=np.array([(c[2],c[5]) for c in F]); k=min(o[:,1].argmax(),len(o)-2); c=np.polyfit(o[k-1:k+2,0]-o[k,0],o[k-1:k+2,1],2); t=o[k,0]-c[1]/2/c[0]; d=.0025*np.sqrt(2.7/abs(c[0])); d=np.round(min(d,.005),4); print('walk top a=%.5f q=%.7f d=%g'%(t,np.polyval(c,t-o[k,0]),d),flush=True)
t=np.round(t,3); s=min(F,key=lambda c:abs(c[2]-t)); A=[float(np.round(t+i*d,6)) for i in (0,1,2,-1,-2)]; fn='fold_%s_%.4f_r1.npz'%(tag,s[2]); del F,g,s
for r in ('1.','.8','1.2'): subprocess.run([sys.executable,'pkf2.py',fn,tag+'t'+r,r,repr(A)],stdout=open('%st%s.log'%(tag,r),'w'),stderr=subprocess.STDOUT)
