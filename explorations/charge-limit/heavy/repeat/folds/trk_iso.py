from ad import *
# start from an iso-gauge solution; first step uses T from two nearby solves
f,tag=sys.argv[1:3]; opt=opts(sys.argv[3]); P,u,a,q2=start(f); da=opt.pop('da',.004); P2.iso=1.; P2.cut=opt.get('cut',.45); P2.knot=opt.get('knot',2.5); P.setref(u); L=LU(); L.its=(0,0); z=(np.zeros(u.size),1.)
r0=arck(P,u,a,q2,z,0.,'a',L); r1=arck(P,r0[0],a,q2,z,da,'a',L); assert r0[3] and r1[3]; opt['iso']=1.
track(P,(a,r0[0]),(r1[1],r1[0]),q2,None,tag,**opt)
