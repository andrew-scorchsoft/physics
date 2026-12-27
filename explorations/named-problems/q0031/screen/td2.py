import sys
from td_core import *
a5,b5=solve_b(5,{4:mpf(102),5:mpf(-35)})
for TM in (16,32,64): print(TM,run(a5,b5,.7,h=.05,Tmax=TM),flush=True)
