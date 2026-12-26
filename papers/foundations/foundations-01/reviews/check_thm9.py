"""When do the bounds in Theorem 9, with the printed m, q, eta, first give positive evidence?"""
import math
ln2=math.log(2)
def tau(q):                    # weight of sgn above Hermite degree q
    s=0;c=1.
    for j in range(0,q):
        if 2*j+1>q: break
        s+=2/math.pi*c/(2*j+1); c*=(2*j+1)/(2*j+2)
    return 1-s
def go(D):
    q=math.ceil(D**.25);eta=D**-.25;lm=math.sqrt(D)*ln2;ld=D*ln2;l1=D**-.25*ld;l2=ld/2/eta;le=-lm/4
    rms=2*math.sqrt(eta)+math.sqrt(tau(q)); w=max(0,1-rms*rms) if rms<1 else 0
    ok=math.log(8*math.e*l2)+le<=0
    f=lambda l:l/2*(math.log(50*l)+le)
    terms=[-ld+l1*math.log(2*math.e*D**.25),max(f(l1),f(l2)),2*math.log(l2)-math.exp(min(700,lm/2))/2,-ld]
    M=max(terms);o=q*lm+M+math.log(sum(math.exp(max(-700,t-M)) for t in terms)); return ok,w,-o/ld,(w*(-o/ln2)-1)/D
for D in (3000,6000,10000,13000,14000,14500,15000,16000,20000,10**5,10**6,10**8): print(D,"lemma 10 usable %s, quantum win >= %.4f, exponent %.3f, evidence per unit %.4f"%go(D))
