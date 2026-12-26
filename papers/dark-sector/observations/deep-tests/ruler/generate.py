"""Generate fixed-parameter weak/reference linear matter power pairs with the paper's CLASS."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile
import re

import numpy as np

HERE = Path(__file__).resolve().parent
Z = (0.295, 0.934, 2.33)


def main(binary, source_dir, output, density, tolerance, baryons=False):
    result = {}
    solver_workdir = binary.parent
    for tag in ("reference", "weak"):
        ini = source_dir / f"full_{tag}.ini"
        values = {}
        for line in ini.read_text().splitlines():
            if "=" in line:
                k, v = line.split("=", 1)
                values[k.strip()] = v.strip()
        # The same expansion, drag scale, physical densities and primordial spectrum are
        # used for each pair; only the perturbation implementation differs.
        for k in ("root", "lensing", "l_max_scalars", "l_linstep", "l_logstep"):
            values.pop(k, None)
        values.update({"output":("mPk,mTk" if baryons else "mPk"), "P_k_max_h/Mpc":"0.62", "z_pk":",".join(map(str, Z)),
                       "k_per_decade_for_pk":str(density), "k_per_decade_for_bao":str(density),
                       "thermodynamics_verbose":"1", "tol_perturbations_integration":str(tolerance)})
        result[f"{tag}_h"] = float(values["h"])
        for physics in ("reference", "weak"):
            with tempfile.TemporaryDirectory() as td:
                t = Path(td)
                values["root"] = str(t / "matter_")
                ini = t / "ruler.ini"
                ini.write_text("".join(f"{k} = {v}\n" for k,v in values.items()))
                env = dict(os.environ, WARD_MODEL=physics, WARD_X0="64", WARD_F0=".999", OMP_NUM_THREADS="1")
                env.pop("WARD_IC_ZMAX",None)
                run = subprocess.run([str(binary), str(ini)], cwd=solver_workdir, env=env,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                if run.returncode:
                    raise RuntimeError(run.stdout)
                files = sorted(t.glob("*pk.dat"))
                assert len(files) == len(Z), [p.name for p in t.iterdir()]
                for z, p in zip(Z, files):
                    head = p.read_text().splitlines()[0]
                    assert "z=" in head and np.isclose(float(head.split("z=")[1].split()[0]), z), head
                    data = np.loadtxt(p)
                    suffix = f"{tag}_{physics}_{z}"
                    result[suffix+"_k"] = data[:,0]
                    result[suffix+"_P"] = data[:,1]
                if baryons:
                    ts = sorted(t.glob("*tk.dat"))
                    assert len(ts) == len(Z)
                    for z,p in zip(Z,ts):
                        lines=p.read_text().splitlines()
                        header=next((l for l in lines if re.search(r"\d+:d_b\b", l)), None)
                        if header is None: raise ValueError("\n".join(lines[:20]))
                        index=int(re.search(r"(\d+):d_b\b",header)[1])-1
                        values_at_k=np.loadtxt(p)
                        k = values_at_k[:,0]
                        # Transferfunctions multiply dimensionless curvature.
                        # Common normalisation is irrelevant to template shape.
                        power=k**(float(values["n_s"])-4)*values_at_k[:,index]**2
                        suffix = f"{tag}_{physics}_{z}"
                        result[suffix+"_k"] = k
                        result[suffix+"_P"] = power
            print(tag, physics, len(result[suffix+"_k"]), flush=True)
    np.savez_compressed(output, **result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary",type=Path,required=True)
    p.add_argument("--parameters",type=Path,default=HERE)
    p.add_argument("--output",type=Path,default=HERE/"matter.npz")
    p.add_argument("--sampling",type=int,default=280)
    p.add_argument("--tolerance",type=float,default=2e-6)
    p.add_argument("--baryons",action="store_true",help="Save baryon-density power from the native transfer output.")
    args=p.parse_args()
    main(args.binary.resolve(),args.parameters,args.output,args.sampling,args.tolerance,args.baryons)
