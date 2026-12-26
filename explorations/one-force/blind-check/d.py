import sys; sys.path.insert(0,'/tmp/claude-0/s/069628448717/scratchpad/blind')
from common import *
def go(tag,s,free=True):
    a=fit(s,'g',0.);r=fit(s,'g',np.pi/4); R=fit(s,'g',np.pi/2); f=fit(s,'g',None,np.r_[a[0],0.])
    print(tag,len(s),'rho-acc',round(r[1]-a[1],1),'radius-acc',round(R[1]-a[1],1),'beta',np.tan(f[0][7]).round(3),'gain over acc',round(a[1]-f[1],1),flush=True)
def sub(gs,k):
    o=[]
    for g in gs:
        m=k(g)
        if m.sum()<3: continue
        h=dict(g)
        for q in('R','V','eV','B','g2','d2','b2','S'): h[q]=g[q][m]
        o.append(h)
    return prep(o)
for y in((.3,.4),(.7,.9)): go('Upsilon %s'%(y,),prep(load(*y)))
b=load()
go('accurate distances (<=10%)',prep([g for g in b if g['eD']/g['D']<=.1]))
go('gas>half of gbar points',sub(b,lambda g:g['g2']>.5*g['B']))
go('beyond 2 kpc',sub(b,lambda g:g['R']>2))
go('no nuisance on M/L scatter .2 dex',prep(b,.2))
s=sub(b,lambda g:g['S']>0); a=fit(s,'g',0.);S=fit(s,'S',0.); d=nll(S[0],s,'S',0.,True)-nll(a[0],s,'g',0.,True)
print('SB - acc',round(S[1]-a[1],1),'+-',round(d.std()*len(d)**.5,1),'scatter dex',np.exp(a[0][4])/LN10,np.exp(S[0][4])/LN10)
