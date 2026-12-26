# end-to-end: P printed by rigorous code vs -d.grad(Phi) by outward shooting (finite differences), all charts
import subprocess,re,numpy as np
from scipy.integrate import solve_ivp
from fdcheck import f
B={1:(1,1.,[0,1,2.25],[.35405,.3272,.3095],[.3095,-.0036,-.1053,.1749,-.1767,.0491]),3:(3,.6,[0,.5,1.6],[.27074,.2588,.2269],[.2269,-.0336,.0274,-.0342,-.0066])}
def c(J,K):
    k,J0,M,cc,p=B[K]; Jv=J0*M[2]/(1-M[2])
    if Jv<J<0: return sum(q*(J-Jv)**i for i,q in enumerate(p))
    m=J/(J+J0); i=0 if m<M[1] else 1
    return cc[i]+(cc[i+1]-cc[i])/(M[i+1]-M[i])*(m-M[i])
def term(U,k):
    ev=lambda x,u:u[1]; ev.terminal=True; ev.direction=-1
    s=solve_ivp(lambda x,u:f(u,k),(0,20),U,events=ev,rtol=1e-12,atol=1e-14,method='DOP853'); return s.y[:,-1]
B[6]=(1/0.6,0.76,[0,0.7,1.86],[0.320343,0.30078,0.27247],[0.27247, -0.0239, -0.0232, 0.0358, -0.0833, 0.0281])
q=[float(x) for x in open('par/s0.6.strip').read().split()]
for K,ch,x,y in [(6,'I',.02,.5),(6,'A',.05,.4),(6,'B0',.3,.45),(6,'B1',1.4,.4),(6,'N',.8,.3),(6,'S',.4,-.01)]:
    c0='.35405' if K==1 else '.27074'
    o=subprocess.run(['./sre6','par/g0.6.par',ch,'20','6','0.0625','0','1','/dev/null',c0,repr(x),repr(x),repr(y),repr(y),'1'],capture_output=True,text=True).stdout.split('\n')
    n=8 if ch!='S' else 2 # t=.246
    P=np.mean([float(z) for z in re.search(r'P>=\S+ \[([^]]+)\]',o[n]).group(1).split(',')]); t=float(o[n].split()[0]); u=[np.mean([float(z.strip('[]{} ')) for z in q.split(',')]) for q in o[n+1].strip().split('],')]
    k=B[K][0]
    if ch=='I': e=u[8]; X=u[3]
    else: e=u[8]*u[9]
    U=np.array([u[0],e*u[1],e*u[2],0]); E=1/(1-2*U[0]); g=(U[0]+U[1])*E
    U[3]=X if ch=='I' else g+u[8]*u[3]
    d=np.array([0,0,-(U[1]+U[2])*g,U[3]*(g-U[3])]); h=1e-5
    def Phi(U):
        T=term(U,k); gT=T[0]/(1-2*T[0])
        return T[3] if ch=='I' else T[0]-c(T[3]*T[2]/(gT-T[3]),K)
    print(K,ch,x,y,'t=%.4f'%t,'Phi(T)=%.1e'%Phi(U),'P rigorous=%.8f'%P,'FD=%.8f'%(-(Phi(U+h*d)-Phi(U-h*d))/(2*h)))
