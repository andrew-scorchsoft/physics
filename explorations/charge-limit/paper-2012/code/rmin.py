from nh import sols
import numpy as np
def gam0(q): # AdS2 effective mass^2 =0 : m2(1+6x)=4g2(1+3x)
    G=400*q*q; x=(G-100)/(600-3*G); return np.sqrt(x) if x>0 else float('nan')
def bf(q):
    G=400*q*q; c=np.array([100*6+9-3*G,100+3-G,.25]); r=np.roots(c); return [round(float(np.sqrt(z.real)),4) if abs(z.imag)<1e-12 and z.real>0 else None for z in r]
for q in (.55,.558,.56,.57,.58,.584,.59,.6,.62,.65,.68,.69,.7,.703,.705,.707,.708,.709,.71,.712):
    rs=np.exp(np.linspace(np.log(.15),np.log(60),240)); ok=[r for r in rs if sols(q,r)]
    if ok:
        lo=max([r for r in rs if r<ok[0]] or [0]);hi=ok[0]
        for _ in range(12):
            m=(lo+hi)/2
            if sols(q,m):hi=m
            else:lo=m
        cont=len(ok)==sum(1 for r in rs if r>=ok[0]); e=[tuple(round(float(v),3) for v in s) for s in sols(q,hi)]
    print(q,'gam0 r=%.4f'%gam0(q),'BF window',bf(q),'scaling exists r>=%.4f'%hi if ok else 'none <60','contiguous',cont if ok else '',e if ok else '',flush=True)
