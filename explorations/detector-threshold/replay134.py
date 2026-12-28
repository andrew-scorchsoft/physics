"""Compile the G21 stress test and independently replay sampled readings."""
import math
from pathlib import Path
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from paired_reading import readings

def run(pair):
    power, score, base, count=pair
    trace=folder/f"points-{base}-{power}-{score}"
    line=subprocess.check_output([exe,str(power),str(score),str(count),trace,str(base)],text=True)
    with trace.open() as f:
        for _ in range(4):
            answer,n=next(f).split()
            pts=[list(map(float,next(f).split())) for _ in range(int(n))]
            got,=readings(pts,1,1,thetas=(1,))
            assert math.isclose(got,float(answer),rel_tol=1e-10,abs_tol=1e-26)
    return line.strip()

if __name__=="__main__":
    with tempfile.TemporaryDirectory() as path:
        folder=Path(path)
        exe=folder/"test"
        subprocess.run(["g++","-O3","-std=c++17",Path(__file__).with_name("simulate134.cpp"),"-o",exe],check=True)
        with ThreadPoolExecutor(4) as pool:
            for result in pool.map(run,[(p,j,b,n) for b,n in [(1330000,262144),(1340000,1048576)] for p in (37,50) for j in (0,1)]):
                print(result)
