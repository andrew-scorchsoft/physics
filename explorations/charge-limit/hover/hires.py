from track import *; from thermo import pr_hole
for f in sys.argv[2:]:
    nt,ny,dl,ep,sg=eval(sys.argv[1]); g,U=load(f); t=Track(g,U,'a','junk'); ok=t.rechart(nt=nt,ny=ny,dl=dl,ep=ep,sg=sg)
    print(f,ok,fmt(t.g.info(t.U)) if ok else '','prho %.6f'%pr_hole(t.g,t.U),flush=True)
    if ok: t.g.save(t.U,f.replace('.pkl','_hi.pkl'))
