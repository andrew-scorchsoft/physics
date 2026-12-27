from trace import *
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
def comps(x,b,lr=(-5,10),wm=None,nR=150,nA=150,ax=None):
    wm=wm or max(1.6*x,1.6)
    # nonuniform w grid dense around 1
    d=min(1,3*b**-.4)
    w=np.concatenate([np.linspace(.02,1,nA//3,endpoint=False),1+d*np.linspace(0,1,nA//3)**1.5]+([np.linspace(1+d,wm,nA//3+1)[1:]] if 1+d<wm else []))
    l=np.linspace(*lr,nR);RR,WW=np.meshgrid(np.exp(l),w)
    o=grid(RR,WW/x,x,b,1e-8,9.);G=np.where(o[:,2]==1,o[:,0],np.nan).reshape(RR.shape);a=o[:,1].reshape(RR.shape)
    f=plt.figure();cs=f.gca().contour(l,np.arange(len(w)),G,[0]);segs=[s for s in cs.allsegs[0] if len(s)>1];plt.close(f)
    out=[]
    for s in segs:
        W=np.interp(s[:,1],np.arange(len(w)),w)
        aa=np.array([shoot(np.exp(q),ww/x,x,b,1e-9,9.) for q,ww in zip(s[:,0],W)]);aa=aa[aa[:,2]==1,1]
        if len(aa):out.append((len(s),'lnR0 %.2f..%.2f w %.3f..%.3f a %.3f..%.3f max %.4f'%(s[0,0],s[-1,0],W[0],W[-1],aa[0],aa[-1],aa.max())))
    return out
if __name__=='__main__':
    for x in [float(v) for v in sys.argv[1].split(',')]:
        for b in [float(v) for v in sys.argv[2].split(',')]:
            print(x,b,*comps(x,b),sep='\n   ',flush=True)
