from light import *
for f in ['sol/R90c_k001.pkl','sol/q_a20_k006.pkl']:
  for ny,nt,al in [(96,42,5.4),(106,46,5.7),(120,50,5.9)]:
    b=Br.load(f,'x','q'); y0,w,A=kpar(b); ok=b.regrid(ny,nt,al,(y0,w,A)); d=b.g.diag(b.U,b.a); j=b.g.ax(b.U)[:,6]; _,dd=b.g.F(b.U,b.a); x=np.abs(dd['xi2']).reshape(ny-2,nt-1)[:,b.g.th[1:]>.012].max(); y=b.g.y; k=j.argmax(); p=np.polyfit(y[k-2:k+3]-y[k],j[k-2:k+3],4); P=np.polyval(p,np.linspace(y[k-2]-y[k],y[k+2]-y[k],401)).max()
    print(f,'a %.4f rq %.5f'%(b.a,b.g.q/2),ny,nt,al,ok,'Phi %.6f K %.6g xi2 %.1e/%.1e'%(P,d['Kmax'],d['xi2'],x),flush=True)
import contextlib,io
for rq in (1.,.99,.98,.97,.95,.9): print('onset',rq,onset(2.,2*rq,8.,'A')[0],flush=True)
