import json,pickle,numpy as np
from scipy.interpolate import CubicSpline as CS
f=json.load(open('../out/fig.json'))
Xq=lambda x:0.6+(x-41.853)/(236.492-41.853)*1.4; Yq=lambda y:(y-96.52)/(248.983-96.52)*16
Xp=lambda x:0.6+(x-35.25)/(236.492-35.25)*1.4; Yp=lambda y:(y-96.52)/(248.983-96.52)*5
for e,qi,pi,fn in((.25,(2,3),(2,3),'g0.25_1500'),(.4,(4,),(4,),'g0.4_1500'),(.45,(5,),(5,),'e045'),(.5,(6,),(6,),'e05'),(1.,(7,),(7,),'f1.0')):
    r=pickle.load(open(f'../out/{fn}.pkl','rb'))['rows'][:-1]
    a=np.array([[z[k] for k in('psi0','Om','QN','b0')] for z in r]);t=np.r_[0,np.cumsum(np.hypot(np.diff(a[:,0]),np.diff(a[:,1])))]
    if e<.42: K=a[:,0]<4.3;a=a[K];t=t[K]
    tt=np.linspace(0,t[-1],200000);P,O,Q,_=CS(t,a)(tt).T
    A=np.vstack([f['QN'][i][1] for i in qi]);B=np.vstack([f['psi0'][i][1] for i in pi])
    # psi0 curve: distance in (Om,psi0)
    bO,bP=Xp(B[:,0]),Yp(B[:,1]);rat=[];dd=[]
    # match each (Om,Q) figure pt with psi0 figure pt by common Omega sequence -> use mine curve param by (Om,psi0) nearest
    s=[]
    for x,y in zip(bO,bP):
        i=np.argmin((O-x)**2+(P-y)**2);s.append(i);dd.append(np.hypot(O[i]-x,P[i]-y))
    s=np.array(s);dd=np.array(dd)
    print('e',e,'max distance of fig psi0 curve from mine %.4f at Om %.4f psi0 %.4f'%(dd.max(),bO[dd.argmax()],bP[dd.argmax()]))
    qO,qQ=Xq(A[:,0]),Yq(A[:,1]);best=[]
    for m in range(len(A)):
        fr=m/len(A)*len(B);w=np.abs(bO-qO[m])*50+np.abs(np.arange(len(B))-fr)*.02;k=np.argmin(w)
        if abs(bO[k]-qO[m])<2e-3 and Q[s[k]]>.3: best.append((qQ[m]/Q[s[k]],bP[k],qO[m],qQ[m],Q[s[k]]))
    best=np.array(best);
    for g in(best[best[:,0].argmax()],best[best[:,0].argmin()]): print('   ratio %.4f at psi0 %.4f Om %.4f Qfig %.4f mine %.4f'%tuple(g))
    if e>.42:
        for x,y in list(zip(bO,bP))[::max(1,len(bO)//10)]: i=np.argmin(np.abs(O[tt<1e9]-x)+0*(P-y));print('     Om %.4f psifig %.4f mine %.4f'%(x,y,P[np.argmin(abs(O-x)+.3*abs(P-y))]))
