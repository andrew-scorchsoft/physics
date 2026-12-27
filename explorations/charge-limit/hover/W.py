import sys,pickle,glob
from bare import *
from scipy.interpolate import CubicSpline
from scipy.signal import argrelextrema
H='../cl-heavy/'
def axis(f):
    d=pickle.load(open(f,'rb')); g=G2(d['nt'],d['y'],d.get('De',8.),d.get('q',8.),d.get('al',1.5)); A=g.ax(d['U'])
    R=g.R[1:-1]; N=np.sqrt(A[1:-1,0])/R; At=A[1:-1,5]/R; return d,g,A,R,N,At
if __name__=='__main__':
  for f in sys.argv[1:]:
    d,g,A,R,N,At=axis(f); x=np.log(R); ph=At/N; W=N*(1-ph**2); V=N-At
    xx=np.linspace(np.log(.05),np.log(20),20000); W1=CubicSpline(x[::-1] if x[0]>x[-1] else x,(W[::-1] if x[0]>x[-1] else W))(xx)
    V1=CubicSpline(x,V)(xx);ph1=CubicSpline(x,ph)(xx); N1=CubicSpline(x,N)(xx); Q1=CubicSpline(x,A[1:-1,1])(xx);Q2=CubicSpline(x,A[1:-1,2])(xx); P1=CubicSpline(x,A[1:-1,6])(xx)
    mi=argrelextrema(W1,np.less)[0]; ma=argrelextrema(W1,np.greater)[0]
    print('%s a=%.4f'%(f.split('/')[-1],d['a']),'min W:',[('%.3f'%np.exp(xx[i]),'%.4f'%W1[i],'ph %.4f N %.4f Q1 %.3f Q2 %.3f Phi %.3f'%(ph1[i],N1[i],Q1[i],Q2[i],P1[i])) for i in mi],'max W',[('%.3f'%np.exp(xx[i]),'%.4f'%W1[i],'ph %.3f'%ph1[i]) for i in ma],'Vmin %.4f'%V1.min(),flush=True)
