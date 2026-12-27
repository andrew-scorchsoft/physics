from arc import *
import json
h=float(sys.argv[1])
for B in map(float,sys.argv[2].split(',')):
    o=trace(h,B,verb=False,tmax=float(sys.argv[3]),amax=20,n=3000); ok=o[-1] is not None; o=[r for r in o if r]
    json.dump(o,open('tr_h%g_B%g.json'%(h,B),'w'))
    a=np.array([r['a'] for r in o]); k=[i for i in range(1,len(a)-1) if (a[i]-a[i-1])*(a[i+1]-a[i])<0]
    print('## h %g B %g n %d ok %s'%(h,B,len(o),ok))
    for i in k[:14]+[len(o)-1]: r=o[i]; print('   %s a %.5f b0 %.5f y0 %.5f K0 %.4g Kmax %.4g xedge %.2f'%('turn' if i in k else 'last',r['a'],r['b0'],r['y0'],r['K0'],r['Kmax'],r['xedge']),flush=True)
