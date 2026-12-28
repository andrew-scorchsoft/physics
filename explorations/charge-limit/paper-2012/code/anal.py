import re,sys,numpy as np,glob,os
def load(f):
    R=[]
    for l in open(f):
        if l[0] in '#s': continue
        R.append([float(x) for x in re.findall(r'(?<![A-Za-z])[-+]?\d+\.?\d*(?:e[-+]?\d+)?',l)][:14])
    return np.array(R)
# cols s0 w M N om Nmin at red lnS rm sm ds
if __name__=='__main__':
  for f in sorted(sys.argv[1:] or glob.glob('../out/[mgrd]*.txt')):
    a=load(f)
    if len(a)<3: print(f,'short');continue
    s0,w,M,N,om,Nm,rN,red=a.T[:8]
    dM=np.diff(M);tp=[(round(float(s0[i]),4),round(float(M[i]),4),round(float(N[i]),4)) for i in range(1,len(M)-1) if dM[i]*dM[i-1]<0 and abs(M[i]-M[i-1])>1e-7]
    print(os.path.basename(f),len(a),'start s0 %.3f M %.4f'%(s0[0],M[0]),'| end s0 %.5f w %.5f M %.5f N %.5f om %.4f Nmin %.2e at %.5f red %.2e'%tuple(a[-1][:8]),'| turns',tp[:7])
