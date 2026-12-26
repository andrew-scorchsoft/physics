"""Decisive checks for T02-103. Exact arithmetic modulo 4194301. About two minutes.
verify.py --all also runs the other two inequivalent choices of supercharges (about ten minutes)."""
import subprocess, sys, os
env = dict(os.environ, OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1"); here = os.path.dirname(os.path.abspath(__file__)); ALL = []
def sh(*a, **e): return subprocess.run([sys.executable, *a], cwd=here, env=dict(env, **e), capture_output=True, text=True).stdout
def say(n, ok): print(("PASS  " if ok else "FAIL  ")+n, flush=True); ALL.append(ok)
def line(out, key): return next((l for l in out.splitlines() if key in l and "contact" in l), "")
PUB = ["(1) adj20 + (-2/5) adj00*", "(1) adj11 + (-1/10) adj00*", "(1) adj02 + (-2/5) adj00*"]

o = sh("n4.py", "3")
say("sixteen supercharges: published relations recovered; none when Levi-Civita terms are allowed",
    "(1) a20 + (-2/5) a00*a00" in o and "(1) a21 + (-1/10) a00*a00" in o and "k=2 Levi-Civita allowed=True" in o and "relations: none" in o.split("k=2 Levi-Civita allowed=True")[1].splitlines()[0])
say("independent operator count: 6 and 90 local six-point terms with twelve supercharges at K = 2, 3",
    sh("count.py", "2", "123").strip().endswith("(16, 6)") and sh("count.py", "3", "123").strip().endswith("(1599, 90)"))
def case(S, K=2):
    o = sh("decide.py", str(K), S); return line(o, "[levi]"), line(o, "[z1]"), line(o, "[all]")
l, z, a = case("123")
say("twelve supercharges, label 1 dropped, Levi-Civita allowed: 6 contact terms, no relation on four-gluon data", "contact 6 " in l and "on f: none" in l)
say("same system, no Levi-Civita term in Z1: a20 = 2/5 a00^2 and a21 = 1/10 a00^2", all(x in z for x in PUB))
o = sh("-c", "import decide as d; d.random.seed(3); D=d.Decide(2,(1,2,3)); k=[i for i in range(len(D.W)) if not D.D[i].any() and D.B.ks[i].s(1,2)*D.B.ks[i].s(2,3)*D.B.ks[i].s(1,3)*D.B.ks[i].s(4,5)*D.B.ks[i].s(4,6)*D.B.ks[i].s(5,6)%d.P];"
             "D.W=D.W[k]; D.D=D.D[k]; D.cb=D.cb[k]; D.B=d.Batch([D.B.ks[i] for i in k]); r,c=D.solve(d.CASES['z1']); print('PLANT', d.on_f(r,D.five)[0], c)")
o = next((x for x in o.splitlines() if x.startswith("PLANT")), "")
say("planted failure: leave out the collinear conditions and the relations disappear, so the test can fail", o != "" and "00*" not in o)
o = sh("higher3.py", "3", "1")+sh("higher3.py", "4", "1")
say("orders K = 3, 4 (six-scalar terms only): same free four-gluon numbers as with sixteen, namely 1 and 0", "free four-gluon numbers 1 of 2; relations: ['0 = (1) a30 + (-1/2) a31']" in o and "free four-gluon numbers 0 of 3" in o)
o = [sh("certificate.py", os.path.join("..", "data", f"solution-K6-label{l}.npz"), "10") for l in (1, 2, 4)]
say("order K = 6: saved solutions for labels 1, 2, 4 with f = (stu)^2 obey Ward identity, have no Levi-Civita term in Z1 and have correct poles", all("four-gluon numbers [0, 0, 2097152, 3]" in x and "poles: True True True" in x for x in o))
say("the same three solutions do NOT have reflection symmetry, so they only answer the question without it", all("sixteen-supercharge part: False" in x for x in o))
if "--all" in sys.argv:
    for S in ("146", "356"):
        l, z, a = case(S); say(f"M legs {S}: no relation with Levi-Civita allowed; published values with parity of Z1", "contact 6 " in l and "on f: none" in l and all(x in z for x in PUB))
print("ALL PASS" if all(ALL) else "SOMETHING FAILED"); raise SystemExit(0 if all(ALL) else 1)
