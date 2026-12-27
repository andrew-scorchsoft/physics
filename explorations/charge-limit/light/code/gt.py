from light import *; from res import err
np.set_printoptions(precision=1,linewidth=160)
f=sys.argv[1]
for ny,nt,al,wf,A in eval(sys.argv[2]):
    b=Br.load(f,'x','q'); y0,w,A0=kpar(b); t=time.time(); ok=b.regrid(ny,nt,al,(y0,w*wf,A or A0))
    if not ok: print(ny,nt,al,'fail',flush=True); continue
    d=b.g.diag(b.U,b.a); t2,e,p=err(b); print(ny,nt,al,wf,A,'xi2 %.1e K %.6g Phi %.6f'%(d['xi2'],d['Kmax'],d['Phimax']),'ang',t2,'rad',e,'t %.0f'%(time.time()-t),flush=True)
