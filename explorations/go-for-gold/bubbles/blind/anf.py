import pickle,glob,numpy as np,collections
o=sum([pickle.load(open(f,'rb')) for f in glob.glob("out*.pkl")],[]); o=[z for z in o if z[8]<1e-8]
c=collections.Counter()
for z in o:
    k=('D6' if set(z[0])=={'D'} else 'BH' if set(z[0])=={'B'} else 'mix',len(z[0]),z[1]); c[k,z[5]>0,z[6]>0]+=1
for k in sorted(set(k[0] for k in c)): print(k,'M+reg',c[k,True,True],'M-irreg',c[k,False,False],'M+irreg',c[k,True,False],'M-reg',c[k,False,True])
print(len(o),'mismatch',sum((z[5]>0)!=(z[6]>0) for z in o), 'M+',sum(z[5]>0 for z in o))
p=[z for z in o if z[5]>0];m=[z for z in o if z[5]<=0]
print('M>0: smallest lam',['%.2e'%v for v in sorted(z[5] for z in p)[:5]],'min mu',sorted(float(z[6]) for z in p)[:4])
print('M<0: lam closest to 0',['%.2e'%v for v in sorted((z[5] for z in m))[-5:]],'max mu',['%.2e'%v for v in sorted(z[6] for z in m)[-8:]])
print('bubble resid',max(z[8] for z in o))
for z in o:
    if (z[5]>0)!=(z[6]>0): print(z)
