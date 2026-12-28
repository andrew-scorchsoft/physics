from ends3 import *
import ends3, subprocess, inspect
a=load('../out/main_0.60.txt')[-1]; rs=rM(a[2]); r1=rs*(1-np.exp(-8.))
src=inspect.getsource(ends3.shoot)
for r0 in ('2e-3','1e-3','5e-4'):
    ns=dict(np=np,solve_ivp=solve_ivp,m2=100.); exec(src.replace('2e-3',r0),ns)
    for rt in (1e-11,3e-14):
        z=ns['shoot'](a[0],a[1],6.,r1,rt=rt); print(r0,rt,z.y[:,-1],z.t[-1]-r1)
for t in ('1e-10','1e-12','1e-14'):
    out=subprocess.run(['./prof','0.6',repr(float(a[0])),repr(float(a[1])),t],capture_output=True,text=True).stdout
    z=np.array([[float(k) for k in l.split()] for l in out.split('\n') if l]);r=z[:,0];h=z[:,3]*np.exp(-z[:,6]);print(t,[float(np.interp(r1,r,k)) for k in (z[:,1],z[:,2],h,z[:,4],z[:,7])])
print(repr(float(a[0])))
