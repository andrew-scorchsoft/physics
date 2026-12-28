import json,pickle,numpy as np
from scipy.interpolate import CubicSpline as CS
f=json.load(open('../out/fig.json'))
Xq=lambda x:0.6+(x-41.853)/(236.492-41.853)*1.4; Yq=lambda y:(y-96.52)/(248.983-96.52)*16
for e,qi,fn in((.25,(2,3),'g0.25_1500'),(.4,(4,),'g0.4_1500')):
    r=pickle.load(open(f'../out/{fn}.pkl','rb'))['rows'][:-1];a=np.array([[z[k] for k in('psi0','Om','QN')] for z in r]);a=a[a[:,0]<4.3]
    t=np.r_[0,np.cumsum(np.hypot(np.diff(a[:,0]),np.diff(a[:,1])))];P,O,Q=CS(t,a)(np.linspace(0,t[-1],100000)).T
    A=np.vstack([f['QN'][i][1] for i in qi]);qO,qQ=Xq(A[:,0]),Yq(A[:,1])
    im,ifg=np.argmin(O[P<2.9]),np.argmin(qO);print('e',e,'Om_min mine %.5f (psi0 %.3f Q %.4f) fig %.5f (Q %.4f)'%(O[im],P[im],Q[im],qO[ifg],qQ[ifg]))
    # second turning: local max after min
    jm=im+np.argmax(O[im:]);jf=ifg+np.argmax(qO[ifg:]);print('  Om 2nd turn mine %.5f Q %.4f fig %.5f Q %.4f'%(O[jm],Q[jm],qO[jf],qQ[jf]))
    for nm,(m0,m1),(f0,f1) in(('branch1',(0,im),(0,ifg)),('branch2',(im,jm),(ifg,jf))):
        lo,hi=O[m0:m1].min(),O[m0:m1].max();xs=np.linspace(lo+.002,hi-.002,400);s=1 if nm=='branch2' else -1
        mo,mq=O[m0:m1][::s],Q[m0:m1][::s];fo,fq=qO[f0:f1+1][::s],qQ[f0:f1+1][::s];xs=xs[(xs<fo.max()-.001)&(xs>fo.min()+.001)]
        rr=np.interp(xs,fo,fq)/np.interp(xs,mo,mq);K=np.interp(xs,mo,mq)>.5
        print('  ',nm,'ratio max %.4f at Om %.4f; min %.4f at Om %.4f'%(rr[K].max(),xs[K][rr[K].argmax()],rr[K].min(),xs[K][rr[K].argmin()]))
