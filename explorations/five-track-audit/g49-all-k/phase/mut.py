# Mutation control on the audit's wick.py: C6 -> -C6 (equally valid charge conjugation). Which assertions notice?
import sys
src=open(sys.argv[1]).read(); assert "C6=-1j*np.block" in src
src=src.replace("C6=-1j*np.block","C6=1j*np.block")
head,tail=src.split("# Bilinear chiral representation on upper theta / upper lambda.")
ns={}; exec(head,ns); print("all Clifford / C / Lorentzian Majorana / chirality / (3.11) assertions still pass with C10 -> -C10")
try: exec(tail,ns)
except AssertionError as e: 
    import traceback; tb=sys.exc_info()[2]; print("first failure is the hard-coded coefficient comparison, tail line",traceback.extract_tb(tb)[-1].lineno)
