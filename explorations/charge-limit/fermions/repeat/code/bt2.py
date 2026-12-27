from bvp import *
for x,b in [(1.40,30),(1.43,30),(1.5,30),(1.5,10),(1.5,1),(3,.1)]:
    tr=trace(x,b,amax=3);i=np.where(tr[:,3]>1e-5)[0][-1]
    s,Y,p=start(tr[i,0],tr[i,1]/x,x,b);L0=p[2];L=L0;dL=0.;step=1.;n=0;out=[]
    t0=time.time()
    while time.time()-t0<40 and L<L0+80:
        r=solve(x,b,lambda a,p:p[2]-L,s,Y,p,1e-4,30000)
        if not r.success:
            step*=.5;L=p[2]+step
            if step<.05:break
            continue
        s,Y,p=r.x,r.y,r.p;out.append((round(p[2],2),round(float(r.a),4)))
        # insert length: stretch throat by adding at minimum |d state| handled by collocation remesh
        # stretch: find flattest place and insert dL there
        y=Y0+s*(p[2]-Y0);k=np.argmin(np.abs(Y[5])+np.abs(Y[4])) if x<1.4143 else np.argmin(np.abs(np.gradient(Y[3],y))+np.abs(np.gradient(Y[4],y))+100*(y<1)+100*(y>p[2]-4))
        step=min(step*1.5,4.);L=p[2]+step
        ynew=np.concatenate([y[:k+1],y[k]+np.linspace(0,step,30)[1:],y[k+1:]+step])
        Yn=np.column_stack([Y[:,:k+1],Y[:,[k]]+np.array([Y[3,k],Y[4,k],Y[5,k],0,0,0,0,0])[:,None]*np.linspace(0,step,30)[1:],Y[:,k+1:]+(np.array([Y[3,k],Y[4,k],Y[5,k],0,0,0,0,0])*step)[:,None]])
        # keep sigma(end)=S by trimming
        s=(ynew-Y0)/(ynew[-1]-Y0);Y=Yn;p=np.array([p[0],p[1],ynew[-1]])
        if r.a>30:break
    print(x,b,'max shooting',tr[:,2].max(),'L,a:',[(float(q[0]),q[1]) for q in out],flush=True)
