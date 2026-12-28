# heavy limit: continuation in 1/Delta using scaled unknowns (Phi0*sqrt(D), (a-1)*D^.. ,(x-1)*D)
from stard import *
def go(d,R,Ds,seeds):
    pts=list(seeds)
    for D in Ds:
        (D1,v1),(D2,v2)=pts[-2:]
        S=lambda D,v: np.array([v[0]*np.sqrt(D),(v[1]-1)*D,(v[2]-1)*D]); s1,s2=S(D1,v1),S(D2,v2)
        s=s2+(1/D-1/D2)/(1/D2-1/D1)*(s2-s1); g=np.array([s[0]/np.sqrt(D),1+s[1]/D,1+s[2]/D])
        try: v,res=newton(g,D,d,R)
        except Exception as e: print(d,D,'fail',e,flush=True); return
        pts.append((D,v)); s=S(D,v)
        print('d%d D %.3f R%g ratio %.6f | Phi0*sqrtD %.4f (a-1)D %.4f (x-1)D %.4f res %.0e'%(d,D,R,v[2],*s,res),flush=True)
if sys.argv[1]=='3': go(3,float(sys.argv[2]),[11,12,13,14,15,16,17,18,20,22,24],[(9.,np.array([.52783,1.29838,1.009099])),(10.,np.array([.50244,1.26644,1.007823]))])
else: go(4,float(sys.argv[2]),[11,12,13,14,15,16,17,18,20,22,24],[(9.,np.array([.59441,1.33932,.991601])),(10.,np.array([.5655,1.30316,.992083]))])
