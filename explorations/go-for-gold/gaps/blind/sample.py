from leech import *; import pickle,sys,math
random.seed(int(sys.argv[1])); found={}
g=rnd(60)
for t in range(int(sys.argv[2])):
    g=g@random.choice(gensL)@random.choice(gensL)
    h=g
    c=cpoly(h)
    N=math.lcm(*[k for k,_ in c])
    if c not in found:
        # add powers
        p=np.eye(24,dtype=int)
        for k in range(1,N+1):
            p=p@h
            if N%k==0:
                cc=cpoly(p); found.setdefault(cc,p.copy())
                m=-p; found.setdefault(cpoly(m),m)
pickle.dump(found,open(f'found{sys.argv[1]}.pkl','wb')); print(len(found))
