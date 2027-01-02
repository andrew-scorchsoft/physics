"""Massless faces of the complete disk <Lambda;D,Y,W,mu>: limits of the transgression two-form beta.
A cluster of size eps sits at the node; the other punctures stay finite. PCOs sit where the sewn
daughters put them; a Ramond neck carries the X0 contour average. Numerical, high precision."""
import mpmath as m
from beta import beta, det, OFF
c=m.mpc
def T2(P,vel,p2,p3,order=(0,1),refs='YX'):
    """transgression one-form of the four-open disk D,Y,W=X,Wbar=N, literal order; PCOs -> Y,W."""
    cols=[('X',0),('D',0),('D',1),('Y',0),('N',0)]
    def ker(to,fr,a):
        def val(a,A):
            rows=[[vel.get('L',0) if d else vel.get(k,0) for k,d in cols]]
            rows+=[[1/(a-P[k])**2 if d else 1/(a-P[k]) for k,d in cols]]
            for n in range(3): rows.append([(n*P[k]**(n-1) if n else 0) if d else P[k]**n for k,d in cols])
            E=det([[1/(h-P['Y'])**2,1/(h-to)-1/(h-fr)] for h in (P['D'],A)])
            return det(rows)*E*(a-P['X'])**2*(a-P['Y'])**4*(a-P['N'])**2
        h=m.mpf(10)**-26; f=lambda t:val(a+t,a+2*t)
        d=-(8*(f(h)-f(-h))-(f(2*h)-f(-2*h)))/(12*h)/4
        x,y,n=P['X'],P['Y'],P['N']
        return d/((x-y)**2*(x-n)**2*(y-n)**2)
    pos=[p2,p3];ref=[P[k]+OFF*(1+i) for i,k in enumerate(refs)];t=0
    for i in order: t+=ker(pos[i],ref[i],pos[1-i]);pos[i]=ref[i]
    return t
if __name__=='__main__':
    P4=dict(X=c('1.3','.2'),D=c('-.4'),Y=c('.6','-.3'),N=c('3.2','.5'))
    v4=dict(X=c('.5'),D=c('-.2'),Y=c('.9','.1'),N=c('.3'),L=c('-.7'))
    p2,p3=c('-1.5','.8'),c('2.1','1.4')
    a,b=T2(P4,v4,p2,p3),T2(P4,v4,p2,p3,order=(1,0)); print('T2 order independence',m.nstr(a,15),m.nstr(b,15)); assert abs(a-b)<1e-14*abs(a)
    M=[c('1.3','.2'),c('.4'),c('-.3','.1'),c('1.1')]; f=lambda z:(M[0]*z+M[1])/(M[2]*z+M[3]); df=lambda z:(M[0]*M[3]-M[1]*M[2])/(M[2]*z+M[3])**2
    Pm={k:f(t) for k,t in P4.items()}; vm={**{k:v4[k]*df(P4[k]) for k in P4},'L':v4['L']-2*M[2]*v4['D']/(M[2]*P4['D']+M[3])}
    assert abs(T2(Pm,vm,f(p2),f(p3))/a-1)<1e-13; print('T2 SL2 PASS')
    # ---- surviving face {Lambda,mu | D,Y,W}: node N, cluster R=N, Z=N+eps*zeta, B=N+eps*zb
    def face3(eps,ze,zb,dz,p1c,which):
        P=dict(X=P4['X'],D=P4['D'],Y=P4['Y'],R=P4['N'],Z=P4['N']+eps*ze,B=P4['N']+eps*zb)
        upper=dict(Z=eps*dz,B=eps*c('.4','.1')); base={**{k:v4[k] for k in 'XDYL'},'R':v4['N'],'Z':v4['N'],'B':v4['N']}
        return beta(P,[upper,base],P4['N']+eps*p1c,p2,p3)
    ze,zb,dz=c('.3','.8'),c('.3','-.8'),c('.7','-.2')
    for p1c in (c('1.7','.4'),c('-.9','2.2')):
        r=[face3(m.mpf(10)**-k,ze,zb,dz,p1c,0)/(dz/ze*a) for k in (4,6,8)]
        print('face {L,mu|D,Y,W}: beta/(dlog zeta * T2) =',[m.nstr(t,10) for t in r]); assert abs(abs(r[-1])-m.mpf(1)/4)<1e-6
