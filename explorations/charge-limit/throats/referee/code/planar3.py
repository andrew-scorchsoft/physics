# bisect every c|+ boundary, look for hidden '-' window (nodeless condensate reaching AdS4)
from planar import *
D=float(sys.argv[1]); m2=D*(D-3)
def cls(s): return '-' if len(s.t_events[0]) else ('+' if len(s.t_events[1]) else ('c' if len(s.t_events[3]) else '0'))
for r in map(float,sys.argv[2:]):
    q=r*D; y0,w,V,G=modes(m2,q); I=[i for i in range(7) if w[i].real>1e-6]
    if abs(w[I[0]].imag)>1e-9: v=V[:,I[0]]; g=lambda t:(1e-5*np.exp(1j*t)*v).real
    else:
        a,b=V[:,I[0]].real,V[:,I[1]].real; a=a/np.linalg.norm(a);b=b/np.linalg.norm(b)
        g=lambda t:1e-5*(np.cos(t)*a+np.sin(t)*b)
    T=np.linspace(0,2*np.pi,121); c=[cls(shoot(m2,q,y0,g(t),400)) for t in T]
    print(r,''.join(c))
    for i in range(120):
        if c[i]!=c[i+1]:
            lo,hi=T[i],T[i+1]; seen=[]
            for _ in range(52):
                m=.5*(lo+hi); s=shoot(m2,q,y0,g(m),400); k=cls(s); seen.append(k)
                if k==c[i]: lo=m
                else: hi=m
            j=np.argmin(np.abs(s.y[4]-1)+(s.t<5)*9); 
            y=s.y; kk=np.argmin(np.abs(y[4])+np.abs(y[5])+(s.t<5)*9)
            print('  %s|%s at %.6f seen %s'%(c[i],c[i+1],lo,''.join(sorted(set(seen)))),'closest to AdS4: 1-b=%.1e phi=%.1e; closest to AdS2xR2: b=%.1e phi=%.1e'%(1-y[4][j],y[5][j],y[4][kk],y[5][kk]),flush=True)
