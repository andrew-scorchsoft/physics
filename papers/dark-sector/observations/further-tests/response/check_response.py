"""Exact two-cavity prototype and a four-entry test of published tomography.

Run python check_response.py for the numerical controls (NumPy). Run with
--extract-xlsx source.xlsx to regenerate the tomography CSV from the publishers'
workbook (also requires openpyxl). Frequencies are angular frequencies in rad/us;
time-domain kernels are reported as hbar * chi(t) for dimensionless observables.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE_SHA = "94650c8debbed6e6522c0ffcb534b7462a42a2c28334ad23bc5f9d40381a0779"


def expectation(state, operator):
    return np.einsum("ij,ji->",state,operator)


def densities(d):
    ket = lambda a,b: np.eye(d*d)[:, d*a+b]
    aa,bb,zero,both = (ket(2,0),ket(0,2),ket(0,0),ket(2,2))
    pop = (np.outer(aa,aa) + np.outer(bb,bb))/2
    coh = np.outer(aa,bb)
    def state(v):
        return pop + (v*coh + v.conjugate()*coh.T)/2
    # Uniform phase average of (|0>+exp(i*phi)|2>)/sqrt(2) at both sites.
    sep = (np.outer(zero,zero) + np.outer(both,both)
           + 2*pop + coh+coh.T)/4
    return {"pure":state(1), "dephased":state(0), "half":state(0.5),
            "separable_correlated":sep, "imaginary_coherence":state(1j)}


def matrices(d, omega, kappa):
    lower = np.diag(np.sqrt(np.arange(1,d)),1)
    a,b = np.kron(lower,np.eye(d)),np.kron(np.eye(d),lower)
    ia,ib = np.indices((d,d))
    energies = (omega*(ia+ib) + kappa*ia*ib).ravel()
    linear = []
    for op in (a,b):
        linear.extend(((op+op.T)/np.sqrt(2), -1j*(op-op.T)/np.sqrt(2)))
    pair_a = a@a + a.T@a.T
    pair_b = b@b + b.T@b.T
    return energies, linear, pair_a, pair_b


def evolution(operator, energies, t):
    return operator * np.exp(1j*(energies[:,None]-energies[None,:])*t)


def negativity(rho, d):
    partial = rho.reshape(d,d,d,d).transpose(0,3,2,1).reshape(d*d,d*d)
    return -np.minimum(np.linalg.eigvalsh(partial),0).sum()


def prototype(d=6):
    # Published time traces use d=6; no process from the occupied states
    # exceeds n=4 at either site for the tested two insertions.
    omega, kappa = 2*np.pi, 0.1*np.pi
    states = densities(d)
    energies, linear, pair_a, pair_b = matrices(d,omega,kappa)
    diff = states["pure"]-states["dephased"]
    marginal = lambda rho: np.trace(rho.reshape(d,d,d,d),axis1=1,axis2=3)
    for rho in states.values():
        assert np.linalg.norm(marginal(rho)-marginal(states["pure"]))<1e-12
        assert np.max(np.abs((energies[:,None]-energies)*rho))<1e-12
    max_linear = max_pair = max_mimic = 0.
    time_rows = []
    for t in np.linspace(0.,5.,101):
        # Stationarity reduces arbitrary t,t' to a difference. All four
        # elementary quadratures at both insertions include cross noise.
        for u in linear:
            ut = evolution(u,energies,t)
            for v in linear:
                max_linear=max(max_linear,abs(expectation(diff,ut@v)))
        at=evolution(pair_a,energies,t)
        commutator=1j*(at@pair_b-pair_b@at)
        vals={key:float(expectation(rho,commutator).real) for key,rho in states.items()}
        sin_diff=np.sin((2*omega+4*kappa)*t)-np.sin(2*omega*t)
        cos_diff=np.cos(2*omega*t)-np.cos((2*omega+4*kappa)*t)
        for key,v in (("pure",1),("dephased",0),("half",.5),
                      ("separable_correlated",.5),("imaginary_coherence",1j)):
            analytic=2*(v.real*sin_diff+v.imag*cos_diff)
            max_pair=max(max_pair,abs(vals[key]-analytic))
        max_mimic=max(max_mimic,abs(vals["half"]-vals["separable_correlated"]))
        time_rows.append({"t_us": t,**vals})
    assert max(max_linear,max_pair,max_mimic)<1e-11
    for key,rho in states.items():
        n=negativity(rho,d)
        print(key, "negativity =",f"{n:.6g}")
    print("max ordered linear two-point gap",max_linear,
          "; max pair formula error",max_pair,"; mimic gap",max_mimic)
    print("t=1.25 us",time_rows[25])
    return time_rows


def source_rows(xlsx):
    from openpyxl import load_workbook
    if hashlib.sha256(xlsx.read_bytes()).hexdigest()!=SOURCE_SHA:
        raise ValueError("Workbook differs from the published source data.")
    workbook=load_workbook(xlsx,read_only=True,data_only=True)
    for n,sheet in ((1,"Fig.3e"),(2,"Fig.4e")):
        rows=list(workbook[sheet].values)
        values={row[0]:dict(zip(rows[0][1:],row[1:])) for row in rows[1:]}
        yield {"sheet":sheet,"N":n,"P00":values["00"]["00"],
               "PNN":values[f"{n}{n}"][f"{n}{n}"],
               "abs_c":values[f"{n}0"][f"0{n}"],
               "PN0":values[f"{n}0"][f"{n}0"],"P0N":values[f"0{n}"][f"0{n}"]}


def write_csv(path,rows):
    rows=list(rows)
    with path.open("w",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def test_matrix(row):
    p,q,c = (float(row[k]) for k in ("P00","PNN","abs_c"))
    minor=p*q-c*c
    lower=max(0,(np.hypot(p-q,2*c)-p-q)/2)
    fidelity_bound=(float(row["PN0"])+float(row["P0N"]))/2+c
    print(row["sheet"], "minor",minor,"negativity >=",lower,
          "separable |c| bound",np.sqrt(p*q),"phase-optimised fidelity",fidelity_bound)
    if minor<0:
        print("uniform absolute perturbation sufficient to preserve sign <", -minor/(2*c+p+q))
    return minor,lower


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract-xlsx",type=Path)
    parser.add_argument("--trace-csv",type=Path,help="save the simulated response functions")
    args=parser.parse_args()
    csv_path=ROOT/"chou_matrix_entries.csv"
    if args.extract_xlsx:
        write_csv(csv_path,source_rows(args.extract_xlsx))
    time_rows=prototype()
    if args.trace_csv:
        write_csv(args.trace_csv,time_rows)
    with csv_path.open(newline="") as infile:
        for row in csv.DictReader(infile):
            test_matrix(row)
