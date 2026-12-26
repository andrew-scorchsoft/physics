# polytrope n=1/2: GM/(R <c_T^2>) with <c_T^2>=int P dV/M ; adiabatic response 5/3 is radially stable
import numpy as np
from scipy.integrate import solve_ivp
n=.5
F=lambda x,y:[y[1],-max(y[0],0)**n-2*y[1]/x,max(y[0],0)**(n+1)*x*x]
ev=lambda x,y:y[0]-1e-9;ev.terminal=True
s=solve_ivp(F,[1e-6,10],[1,-1e-6/3,0],events=ev,rtol=1e-10,atol=1e-13)
x=s.t[-1];t,dt,J=s.y[:,-1]
# P=K rho_c^(1+1/n) t^(n+1); 4piG a^2=(n+1)K rho_c^(1/n-1)
print('GM/(R<cT2>)=',(n+1)*(-x*dt)/(J/(-x*x*dt)),' gamma*v*=',5/3*2.434503)
