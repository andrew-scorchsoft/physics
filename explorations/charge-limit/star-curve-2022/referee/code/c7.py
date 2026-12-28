import json,pickle,numpy as np
from scipy.interpolate import interp1d
f=json.load(open('../out/fig.json'))
q=[c for c in f['QN'] if len(c[1])!=2 and c[1]];p=[c for c in f['psi0']]
# axes
Xq=lambda x:0.6+(x-41.853)/(236.492-41.853)*1.4; Yq=lambda y:(y-96.52)/(248.983-96.52)*16
Xp=lambda x:0.6+(x-35.25)/(236.492-35.25)*1.4; Yp=lambda y:(y-96.52)/(248.983-96.52)*5
ix={'0.25':[1,2,3],'0.4':[4]}
for name,c in (('QN',f['QN']),('psi0',f['psi0'])):
    X,Y=(Xq,Yq) if name=='QN' else (Xp,Yp)
    for k,(col,pts) in enumerate(c): a=np.array(pts);print(name,k,col,len(pts),'start',X(a[0,0]),Y(a[0,1]),'end',X(a[-1,0]),Y(a[-1,1]),'max',Y(a[:,1].max()))
print('=== compare')
ALL={}
for e,qi,pi,fn in((.25,(2,3),(2,3),'g0.25_1500'),(.4,(4,),(4,),'g0.4_1500'),(.45,(5,),(5,),'e045'),(.5,(6,),(6,),'f.5'),(1.,(7,),(7,),'f1.0')):
    r=pickle.load(open(f'../out/{fn}.pkl','rb'))['rows']
    ps=np.array([z['psi0'] for z in r]);Om=np.array([z['Om'] for z in r]);Q=np.array([z['QN'] for z in r]);b=np.array([z['b0'] for z in r]);M=np.array([z['M'] for z in r])
    # my param t along curve
    A=np.vstack([f['QN'][i][1] for i in qi]);B=np.vstack([f['psi0'][i][1] for i in pi])
    qO,qQ=Xq(A[:,0]),Yq(A[:,1]);pO,pP=Xp(B[:,0]),Yp(B[:,1])
    j=np.argmax(ps) if e>.42 else len(ps)-1
    t=np.r_[0,np.cumsum(np.hypot(np.diff(ps),np.diff(np.log(b))))]
    tt=np.linspace(0,t[-1],40000);from scipy.interpolate import CubicSpline as CS
    P,O,q,MM=[CS(t,v)(tt) for v in(ps,Om,Q,M)]
    print('e',e,'n',len(A),len(B),'fig Qmax %.4f @%.4f mine %.4f @%.4f'%(qQ.max(),qO[qQ.argmax()],q[tt<t[-1]][:].max(),O[q.argmax()]))
    # for each psi0-figure point: find mine Omega at same psi0 (first passage), and fig Q at same Omega on same portion
    for k in np.linspace(len(B)*.25,len(B)-1,14).astype(int):
        i=np.argmin(np.abs(P-pP[k])+ (0 if e<.42 else 3*np.abs(O-pO[k])))
        # match figure Q point: same arc portion: nearest Omega among Q pts with index fraction near
        fr=k/len(B)*len(A);w=np.abs(qO-pO[k])*50+np.abs(np.arange(len(A))-fr)*.02;m=np.argmin(w)
        print('  psi0 %.4f Om_fig %.4f(Q-fig %.4f) mine %.4f | Q_fig %.4f mine %.4f ratio %.4f'%(pP[k],pO[k],qO[m],O[i],qQ[m],q[i],qQ[m]/q[i]))
