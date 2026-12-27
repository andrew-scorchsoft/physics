from cont import *
from arc import trace
for h,B in ((.65,1000.),(.69,1000.),(.72,1000.),(.8,1000.),(.85,1000.),(.95,1000.),(1.,1000.)):
    r=[r for r in trace(h,B,verb=False,amax=.66,tmax=15) if r][-1]
    print('## h',h,'B',B,'start a',r['a'],flush=True); o=follow(B,h,r,12,tmax=32,verb=0)
    if o:
        for j in o[0][-3:]: print('   a %.5f b0 %.5f y0 %.5f K0 %.5g Kmax %.5g xedge %.2f xfar %.2f'%(j['a'],j['b0'],j['y0'],j['K0'],j['Kmax'],j['xedge'],j.get('xth',0)),flush=True)
