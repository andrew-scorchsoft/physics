# scalar threshold on a finer grid from an interpolated background; and symmetrised (variational) energy check
from sc import *; exec(open('fine.py').read().split("Nx,Nt=int")[0].split("import *",1)[1]); 
src=open('fine.py').read(); exec(src[src.index("def up("):src.index("H=Grid")])
import re
Nx,Nt,Lam=48,20,1.6; G=Grid(Nx,Nt,Lam); u=np.load(f'f{Nx}_{Nt}_{Lam}.npy')
for (a,b) in [(48,20),(48,12),(36,20),(64,24)]:
    H=Grid(a,b,Lam); v=up(G,H,u); print(a,b,[round(thr(H,v,D)[0].real/D,6) for D in (2,4,6)],flush=True)
