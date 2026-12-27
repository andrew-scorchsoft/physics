from thr import *
def pr(f,n=20):
    P,u,a,q2,z=load(f); g=rings(P,u,q2); d=P.diag(u,q2); N,_=lapse2(P,u,q2); W=(P.X+1j*P.Y).reshape(P.nR,P.nc)[:-1]; zt=(P.z0*(1+W)/(1-W)).real; p2=q2*d['A'][:-1]**2/(-d['gtt'][:-1]); wt=P.wt/2; al=np.sqrt(40/q2) if P.Dl==8 else 0
    L=np.log(g['lap']); s=np.gradient(np.log(g['rA']),L); print(f,'a %.4f'%a)
    for i in range(0,len(L),max(1,len(L)//n)): print('  R %.4f lapse %.3e r %.4f dlnr/dlnlapse %.3f (1/that %.1f) pol %.4f eq %.4f phi avg %.5f min %.5f max %.5f E2 %.4f q2A2/h %.3f K %.2f'%(P.R[i],g['lap'][i],g['rA'][i],s[i],1/s[i],g['pol'][i]/g['rA'][i],g['eq'][i]/g['rA'][i],np.abs(d['phi'][i])@wt,np.abs(d['phi'][i]).min(),np.abs(d['phi'][i]).max(),g['F'][i]/2,p2[i]@wt,g['K'][i]))
if __name__=='__main__':
    for f in sys.argv[1:]: pr(f)
