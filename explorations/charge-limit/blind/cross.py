from lin import M0; import numpy as np; from scipy.optimize import brentq
Ls=(np.sqrt(33)-3)/2; a=np.sqrt((Ls-1)*(Ls+3))/Ls**2
print('a_max',a)
f=lambda D:np.sqrt(M0(Ls,D)[0])/a/D-1; g=lambda D:np.sqrt(M0(Ls,D)[0]+.25)/a/D-1
print('static threshold at a_max = q_W at Delta',brentq(f,3.2,8),' BF threshold = q_W at Delta',brentq(g,3.2,8),' planar 3+sqrt6',3+6**.5, 'large Delta', 1/(a*Ls))
for D in (2,4,5,5.449,6,8,12,20): print(D, round(f(D)+1,4),round(g(D)+1,4),'planar', round(np.sqrt(max(0,2*D*(D-3)+3))/D,4))
