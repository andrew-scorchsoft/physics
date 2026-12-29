"""4D: strength of the averaged link term on the light cone, divided by the true strength.
Between comoving positions a conformal distance L apart, thin interval: V=(pi/24)s^2<a^4>, weight 6x(1-x).
Rule: delta(s)/(2 pi sqrt<a^4>). True (sharp part of the wave): delta(s)/(2 pi a_0 a_L)."""
import numpy as np
from scipy.integrate import quad
for name,p in(('de Sitter',-1),('radiation a~eta',1),('matter a~eta^2',2)):
    print(name,[(z,round(float((1+z)/np.sqrt(quad(lambda x:6*x*(1-x)*(1+((1+z)**(1/p)-1)*x)**(4*p),0,1)[0])),4)) for z in(.1,1,3,1000)],'(expansion factor minus 1, ratio)')
