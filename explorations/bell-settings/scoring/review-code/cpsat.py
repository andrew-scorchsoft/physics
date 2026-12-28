import pickle, itertools, sys
from ortools.sat.python import cp_model
L,sign,pairs=pickle.load(open("b2.pkl","rb")); NL=len(L)
k=int(sys.argv[1]); tl=float(sys.argv[2]); target=int(sys.argv[3]) if len(sys.argv)>3 else None
# parity per Lagrangian
par={}
for xi,sp in enumerate(L):
    Ps=sorted(sp-{0}); pats=set()
    for a in range(4): pats.add(tuple(sign[(xi,a,P)] for P in Ps))
    prods={p[0]*p[1]*p[2] for p in pats}; assert len(pats)==4 and len(prods)==1
    par[xi]=(Ps,prods.pop())
m=cp_model.CpModel()
Qs=list(itertools.product(range(NL),repeat=k))
def mk(tag):
    V={}
    for q in Qs:
        for i in range(k):
            Ps,pr=par[q[i]]
            vs=[m.NewBoolVar("") for _ in Ps]   # True means sign -1
            # parity: number of -1 even iff pr==1
            m.AddBoolXOr(vs+([m.NewConstant(1)] if pr==1 else []))  # xor of all = 1 ... adjust below
            for P,v in zip(Ps,vs): V[(q,i,P)]=v
    return V
# AddBoolXOr(lits) enforces odd number true. we want #(-1) even if pr==1 -> add constant True to make odd.
A=mk("A"); B=mk("B")
ws=[]
for pp in itertools.product(pairs,repeat=k):
    x=tuple(p[0] for p in pp); y=tuple(p[1] for p in pp)
    w=m.NewBoolVar("")
    for i,(xi,yi,P) in enumerate(pp):
        # w -> A==B
        m.Add(A[(x,i,P)]==B[(y,i,P)]).OnlyEnforceIf(w)
    ws.append(w)
# symmetry breaking: Alice's signs at first question fixed to all +1 (realizable? only if pr==1). Use shift-invariance: fix two independent signs per block
q0=Qs[0]
for i in range(k):
    Ps,pr=par[q0[i]]
    m.Add(A[(q0,i,Ps[0])]==0); m.Add(A[(q0,i,Ps[1])]==0)
if target: m.Add(sum(ws)>=target)
else: m.Maximize(sum(ws))
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=tl; s.parameters.num_workers=1
r=s.Solve(m)
print("k",k,"status",s.StatusName(r),"obj",s.ObjectiveValue() if not target else None,"bound",s.BestObjectiveBound() if not target else None,"of",len(ws))
