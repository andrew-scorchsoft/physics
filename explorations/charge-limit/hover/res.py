from track import *; from thermo import pr_hole
f=sys.argv[1]; g,U=load(f); d=g.info(U); print('orig',g.nt,g.ny,g.ep,fmt(d),'prho %.6f'%pr_hole(g,U),flush=True)
for s in sys.argv[2:]:
    nt,ny,dl,ep,sg=eval(s); t=Track(g,U,'a','junk'); ok=t.rechart(nt=nt,ny=ny,dl=dl,ep=ep,sg=sg); 
    if ok: print(s,fmt(t.g.info(t.U)),'prho %.6f'%pr_hole(t.g,t.U),flush=True)
    else: print(s,'fail')
