from light import *
b=Br.load('sol/q_a12_k001.pkl','x'); g=b.g
t=time.process_time(); R,d,c=g.F(b.U,b.a,True); t1=time.process_time(); g.F(b.U,b.a); t2=time.process_time(); B=[g.rowblocks(c,i) for i in range(1,g.ny-1)]; t3=time.process_time(); X=g.btsolve(c,np.stack([R.ravel()]*2,1)); t4=time.process_time()
print(b.g.ny,b.g.nt,'jac',t1-t,'F',t2-t1,'blocks',t3-t2,'solve incl blocks',t4-t3)
