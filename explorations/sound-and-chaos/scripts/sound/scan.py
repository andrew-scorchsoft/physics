from models import *;from ident import cs_ident
import sys,warnings;warnings.filterwarnings('ignore')
print('model | rows stable | max|FD-ident| | min vB2-U, min ratio (row: ph Q H cs2 vB2 U NEW)| a<0 rows | unstable rows, of which violate U')
tot=0;dev=[];nzz=[]
for D,Qs in ((MOD,[0.]),(CH,[.5,1.,2.,3.,3.4,4.5])):
  for nm,M in D.items():
    R=[];bad=0;badv=0;neg=0;dm=0
    for Q in Qs:
      if Q*Q/2*M['K'][0](0.)>=-M['U'][0](0.)*1.6: continue
      for ph in (np.linspace(.2,8,40) if len(Qs)==1 else np.linspace(.3,6,14)):
        o=row(M,ph,Q)
        if o is None or not np.isfinite(o['cs2']):continue
        if not o['stable']:bad+=1;badv+=o['vB2']<o['U'];continue
        i=int(round(ph*1000))
        if 1:
            c=cs_ident(M,ph,Q);dd=abs(c['cs2']-o['cs2']);
            if o['nze']==0:dm=max(dm,dd);dev.append((dd,nm,ph,Q))
            else:nzz.append((nm,round(float(ph),2),Q,round(o['H'],3),round(o['cs2'],4),round(float(c['cs2']),4),round(o['vB2'],4),round(o['U'],4)))
            if (c['neg']>0):print('  FE-neg but no Jacobi zero',nm,ph,Q,c['neg'],o['nze'])
        neg+=o['S']*M['n']<M['n']-1-1e-6
        R.append((o['ratio'],o['vB2']-o['U'],ph,Q,o['H'],o['cs2'],o['vB2'],o['U'],o['NEW'],o['nze']))
    if not R:print(nm,'no rows',bad);continue
    r=min(R);r2=min((x for x in R if x[7]<.95*(M['n']+1)/(2*M['n'])),default=r);tot+=len(R)
    mc=min(R,key=lambda x:x[5])
    print('%-18s s=%.3f| %3d | %.1e | min diff %.5f min ratio %.5f; away from conformal (U<.95max): ratio %.4f at ph%.1f Q%.1f H%.3f cs2 %.4f vB2 %.4f U %.4f NEW %.4f | min cs2 %.4f vB2 %.4f U %.4f| %d | %d,%d'%(nm,M['s'],len(R),dm,min(x[1] for x in R),r[0],r2[0],*r2[2:9],mc[5],mc[6],mc[7],neg,bad,badv),flush=True)
print('total stable',tot,'worst identity dev',sorted(dev)[-4:])
print('stable rows with a zero of phi_b (ident is only an upper bound):',len(nzz));print(*nzz[::max(1,len(nzz)//12)],sep='\n')
