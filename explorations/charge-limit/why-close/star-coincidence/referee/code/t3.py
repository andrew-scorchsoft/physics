from heavy import *
for d,cs,sets in ((4,-.09,((90,20.,2.),(120,20.,2.),(110,26.,3.))),(3,.08,((100,50.,2.),(130,70.,2.),(140,100.,3.)))):
  for N,L,A in sets:
    try:
      s,u,X,det=findc(d,N,L,A,cs);print("AdS",d+1,"c= %.9f"%u[-1],N,L,A,X,"%.4g"%det,s.obs(u),"s(end-ish)",u[int(s.n*.8)],flush=True)
    except Exception as ex:print(d,N,L,repr(ex),flush=True)
