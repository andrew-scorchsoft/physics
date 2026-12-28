import sys; sys.path.insert(0,'../x')
from ad import *
# small steps round the fold: ref.py SRC index res newtag dsmax nmax
src,i,res,tag,dsm,nm=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),sys.argv[4],float(sys.argv[5]),int(sys.argv[6]); f='sol_%s_%03d.npz'%(src,i); P,u,a,q2=start(f); z=np.load(f); P2.cut=.45; P2.knot=2.5
track(P,(float(z['a0']),z['u0']),(q2,u),q2,dsm,tag,which='q2',qlim={'a':a},res=res,dlim=.6,nmax=nm,dsmax=dsm,K_max=1.5e5)
