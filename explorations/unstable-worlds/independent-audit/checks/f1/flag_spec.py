import sys,flag; from flag import *
P={'p1':(2.8773649848,6.6533141223),'worst':(3.2017,1.3986),'KE':(2.,2.),'44':(4.,4.),'p2':(3.5509110536,6.3456795780)}
tag=sys.argv[1]; k=float(sys.argv[2]) if len(sys.argv)>2 else 1.; b=eval(sys.argv[3]) if len(sys.argv)>3 else 1/144
flag.GUESS=P[tag][1]; p,cost,(met,L,G)=solve(P[tag][0],k=k,b=b); bg=background(sp,met,L,G)
w,lin=spectrum(sp,bg,md,L,k=k,b=b)
print(tag,'CS coefficient',k,'b*144=',b*144,f's=({P[tag][0]},{p[4]:.10f}) flux x L^2..: bg resid^2 {cost:.0e}; linearity in m^2 {lin:.0e}; {len(w)} modes, max|Im| {abs(w.imag).max() if len(w) else 0:.0e}')
print(np.array2string(w.real,precision=8,suppress_small=True,max_line_width=140),flush=True)
