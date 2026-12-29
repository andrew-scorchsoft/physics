# track solution near the fold -> fold at that amplitude -> walk the fold through a list of amplitudes; print a table at the end
from fc import *
import re
def main(f,tag,res,AS,dmax=.004,nk={}):
    P,u,a,q2=start(f); z=np.load(f); P.ref=np.ascontiguousarray(z['ref']); T=(z['T0'],float(z['T1']) if 'fold_' in f else 0.); out=[]
    cur=fold_on(P,u,a,q2,T,res,tag,**nk)
    for x in AS:
        if cur is None: break
        P,u,a,q2,T,q=cur; out.append((a,q)); n=max(1,int(np.ceil(abs(x-a)/dmax-1e-9)))
        cur=stepa(cur,x,tag,res,sub=n)
    if cur is not None: out.append((cur[2],cur[5]))
    print('TABLE',tag,res,' '.join('%.6f:%.8f'%o for o in out)); return out
if __name__=='__main__':
    main(sys.argv[1],sys.argv[2],float(sys.argv[3]),eval(sys.argv[4]),**(opts(sys.argv[5]) if len(sys.argv)>5 else {}))
