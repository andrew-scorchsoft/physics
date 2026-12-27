from g import *
import sys
for nm,ns in [("SYMG2",[2]),("SYMB",[2,5]),("Laufer",[2,3]),("SpAF",[2,3,5]),("SUSA",[4,5,6]),("SOSp",[2,3])]:
  for n in ns:
    th=theory(nm,n)
    for eps in (.4,.9):
      for eta in (-1,1):
        ev=Ev(th,eps*np.exp(.4j*pi),eta); u,res=ev.newton(ev.om*th.tst+0j)
        d=ev.direct(u); t=ev.terms(u); rem=red(d-ev.P()-np.log(th.Gz))
        print(nm,n,eps,eta,"BAE %.0e"%res,"direct-(3): %.1e"%abs(red(rem-sum(t[:4]))),"rem %.4e"%abs(rem),"dmax %.1e"%t[4],flush=True)
