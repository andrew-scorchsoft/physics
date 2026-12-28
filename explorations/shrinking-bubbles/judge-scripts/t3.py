from search import *
best=[[0.0, 0.533, 1.41, 3.233], [1.249, 0.124, 0.731, 1.114], [-0.15, 8.343, -0.267, 0.075]]
best[2][-1]=(1-(best[2][0]*best[1][0]*I/2+sum(a*w*I for a,w in zip(best[2][1:-1],best[1][1:-1]))))/(best[1][-1]*I)
for N in(700,1500,3000): print(N,init(best),ev(best,N=N,tm=2.))
