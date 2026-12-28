"""Run web.c many times. usage: drive.py exe out.npz model T|z rho N0 S2factor nrep seed0 nproc ; model flat or lcdm"""
import sys,subprocess,math,numpy as np
from concurrent.futures import ThreadPoolExecutor
import profile as P
def go(exe,model,x,rho,N0,sf,nrep,seed0,nproc,nb=8):
    N=8*N0
    if model=='flat': T=x; a=lambda t:1+0*np.asarray(t); tab='-1\n'
    else:
        f,D=P.lcdm(x); T=D; a=lambda t:f(1-np.asarray(t)/T); tab='\n'.join('%.15g'%k for k in a(np.linspace(0,T,4001)))+'\n'
    gx,gw=np.polynomial.legendre.leggauss(200); gx=(gx+1)/2; gw=gw/2
    Am=min(6*np.sum(gw*gx*(1-gx)*a(gx*t)**4) for t in np.linspace(T/30,T,30))
    S2=sf*math.sqrt(24*(N+6*math.sqrt(N))/(math.pi*rho*Am))
    def one(s): 
        r=subprocess.run([exe,str(s),repr(float(rho)),repr(S2),repr(float(T)),str(nb),str(N0)],input=tab,capture_output=True,text=True)
        return np.array([[float(k) for k in l.split()] for l in r.stdout.strip().split('\n')]),r.stderr.strip()
    with ThreadPoolExecutor(nproc) as ex: o=list(ex.map(one,range(seed0,seed0+nrep)))
    return dict(H=np.array([k[0] for k in o]),T=T,a=a(np.linspace(0,T,4001)),rho=rho,N0=N0,S2=S2,model=model,x=x,info=o[0][1])
if __name__=="__main__":
    v=sys.argv; r=go(v[1],v[3],float(v[4]),float(v[5]),int(v[6]),float(v[7]),int(v[8]),int(v[9]),int(v[10])); np.savez_compressed(v[2],**r); print(v[2],r['info'],'S2/T^2 %.4f'%(r['S2']/r['T']**2),flush=True)
