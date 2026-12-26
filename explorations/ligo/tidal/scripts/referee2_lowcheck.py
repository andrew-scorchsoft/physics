"""Referee 2: confirm the low-density jump with finite differences of M (N=250) and with the project's own second solver (independent.star2).
Then the limiting cap with the jump at nt and exactly at Seidov's size (the gap closes to a point), and true twins at the claimed caps."""
from referee2_lowcap import *
def tab(model,nt,s,x):
    E=EOS(model,nt); de=x*E.e; T=tail(E,s,de); b=E.star(E.h,1,250); r=[T.star(E.h+d,1,250) for d in np.geomspace(2e-4,.7,60)]; M=np.array([q['M'] for q in r]); i=M[:20].argmin(); j=M.argmax()
    k=next(k for k in range(i,60) if M[k]>=1.4); w=(1.4-M[k-1])/(M[k]-M[k-1]); f=brentq(lambda h:T.star(h,1,250)['M']-1.4,E.h+1e-3,E.h+np.geomspace(2e-4,.7,60)[j]); q=T.star(f,1,250)
    print(model,nt,'s %.4f'%s,'de/e %.3f (Seidov %.3f)'%(x,.5+1.5*E.p/E.e),'jump star %.5f, falls to %.5f (R %.2f), rises to %.4f; 1.4 star: R %.2f Lam %.1f stable %s'%(b['M'],M[i],r[i]['R'],M[j],q['R'],q['Lam'],q['ok']),flush=True); return E,de,q
if __name__=='__main__':
    tab('SLy',1.,.34,.55); E,de,q=tab('SLy',1.,.36,.56); tab('MS1',1.,1/3,.565)
    from caps import nuclear,RHOS; from independent import star2
    p,e=nuclear('SLy',RHOS,300); P=np.append(p[:-1],p[-1]); X=np.append(e[:-1],e[-1]+de); K=np.append(np.diff(e)/np.diff(p),1/.36)
    v=[star2(P,X,K,p[-1]*x,1e-10) for x in (1.0005,1.002,1.01,1.05,1.2,q['p']/p[-1])]; b=star2(p[:-1],e[:-1],np.diff(e)/np.diff(p),p[-1],1e-10); print('independent.py: jump star',b['M']*MU,'then',[(round(float(t['M']*MU),5),round(float(t['L']),1)) for t in v])
    for nt in (.75,.85,1,1.25,1.5,2):
        out=[]
        for m in READ:
            def M2(s):
                E=EOS(m,nt); T=tail(E,s,(.5+1.5*E.p/E.e)*E.e); return max(T.star(E.h+d,1,60)['M'] for d in np.geomspace(.1,1.2,40))
            out.append((m,round(brentq(lambda s:M2(s)-2,.15,1,xtol=1e-4),3) if M2(1.)>2 else None, round(EOS(m,nt).star(EOS(m,nt).h)['M'],3)))
        print('jump at nt, Seidov size, 2 suns on far side: nt',nt,out,flush=True)
