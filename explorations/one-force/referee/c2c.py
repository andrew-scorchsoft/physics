import re
s=open('c2b.py').read()
s=s.replace(".01*D",".001*D").replace("l=np.linspace(np.log(.3),np.log(rmax),nr+1)","""lo=np.log(.3);hi=np.log(rmax)
    c0,c1=np.log(.9*D),np.log(D*1.05+rs*1.1)
    l=np.r_[np.linspace(lo,c0,nr//4,endpoint=False),np.linspace(c0,c1,nr//2,endpoint=False),np.linspace(c1,hi,nr-nr//4-nr//2+1)]""")
s=s[:s.index("if __name__")]
exec(s)
bg=lambda r:np.where(r<100,1e-23*np.maximum(r,.2)**-1.3+1e-23/np.maximum(r,.2)**2+1e-25,6e-25)
for f in fits:
  for D in (12,50,120,200,400,800):
    a=solve('ball',D,f,1,bg,nr=300,nt=140); b=solve('ball',D,f,1,bg,nr=440,nt=200)
    print(f,D,'l1 %.1e l2+ %.2e fine %.2e'%(a['l1'],a['l2p'],b['l2p']))
