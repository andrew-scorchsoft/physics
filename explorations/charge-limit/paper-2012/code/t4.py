from ends3 import *
q=float(sys.argv[1]);f=sys.argv[2];row=int(sys.argv[3]);T=float(sys.argv[4]); fac=[float(x) for x in sys.argv[5:]]
a=load(f)[row];print('walk',a[:7],rM(a[2]),guess_min(q)/1.002)
for c in fac:
    v=[np.log(a[0]),np.log(a[1]),guess_min(q)/1.002*c]
    f0=res(v,q,T,1);r=newton(q,v,T,40); print(c,f0); 
    if r: report(q,r[0],T,r[1])
