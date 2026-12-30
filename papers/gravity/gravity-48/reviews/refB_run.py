"""Referee B. Compiles and drives refB_cert.c. python3 refB_run.py quick   (about a minute: comparison, certificate to J=100, spot checks beyond)
python3 refB_run.py beyond   (only J larger than the certificate reaches, on a grid)
python3 refB_run.py full   (several minutes on 4 cores: certificate to J=300, 300, 200 and denser checks beyond)"""
import sys,os,subprocess,tempfile,json,time,numpy as np
here=os.path.dirname(os.path.abspath(__file__));d=tempfile.mkdtemp();exe=os.path.join(d,'c');t0=time.time()
subprocess.run(['gcc','-O3','-march=native','-fassociative-math','-fno-signed-zeros','-fno-trapping-math','-fopenmp','-o',exe,os.path.join(here,'refB_cert.c'),'-lm'],check=True)
FS=json.load(open(os.path.join(here,'..','functionals.json')))['functionals'];mode=(sys.argv[1:]+['quick'])[0];full=mode!='quick'
def go(f,J0,NQ,*a): return subprocess.run([exe,str(f['T']),str(f['s0']),str(J0),str(NQ),*map(str,a)],input=' '.join('%.17g'%v for r in f['coefficients'] for v in r),capture_output=True,text=True).stdout.rstrip()
def out(x): print(x,'[%.0fs]'%(time.time()-t0),flush=True)
sys.path.insert(0,os.path.join(here,'..'));import functional as P
for f,s in zip(FS,(17000.,5300.,900.)):
    y=np.array(f['coefficients']);X=np.array(go(f,60,200,'dump',s).split(),float).reshape(61,25,25);B=P.Block(s,f['T'],f['s0'],NQ=200,bmax=130*f['T']**.5/np.sqrt(s-4),Jall=True);Y=B.X(y)/B.sc[:,None,None];n=min(61,len(Y));out("own X against functional.py at s=%g: largest difference %.0e (largest entry %.2f)"%(s,abs(X[:n]-Y[:n]).max(),abs(Y).max()))
bad=dict(FS[1]);bad['coefficients']=[r if i!=5 else [.9*r[0]]+r[1:] for i,r in enumerate(bad['coefficients'])];os.environ['SHALLOW']='1';out('negative control, one coefficient of phi_22 cut by 10%: '+go(bad,40,100).splitlines()[-1]);del os.environ['SHALLOW']
for i,f in enumerate(FS):
    if mode!='beyond': out(go(f,((300,300,200) if full else (100,60,40))[i],((180,200,260) if full else (120,)*3)[i]))
    for J in((301,425,850,1700) if full else (301,850)): out('  '+go(f,J,180,'fixedJ',150,.1 if full else 1.5))
    for k in((1,1.02,1.1,1.5,3,10) if full else (1,1.5)): out('  '+go(f,int((1500 if full else 500)*np.sqrt(f['s0']*k-4)/2/f['T']**.5),900 if full else 400,'tail',k,120))
