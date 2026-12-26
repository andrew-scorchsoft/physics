"""Check a finite set of free-particle response lines bounding off-shell occupation."""
import csv
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np


SHELL = {(1,0,0),(-1,0,0),(0,1,0),(0,-1,0)}
DIAGONALS = ((1,1,0),(1,-1,0))
AXIS = (0,0,1)


def response(occupations,q):
    """Signed reciprocal commutator, integrated weights without 2 pi."""
    momenta=set(occupations)
    momenta.update(tuple(pj-qj for pj,qj in zip(p,q)) for p in occupations)
    lines=defaultdict(float)
    for p in momenta:
        final=tuple(pj+qj for pj,qj in zip(p,q))
        gap=sum(j*j for j in final)-sum(j*j for j in p)
        lines[gap]+=occupations.get(p,0.)-occupations.get(final,0.)
    return lines


def line_pair(occupations,direction,gap):
    reverse=tuple(-v for v in direction)
    return response(occupations,direction)[gap]+response(occupations,reverse)[gap]


def result(name,occupations):
    n=sum(occupations.values())
    r_plus,r_minus=(line_pair(occupations,d,4) for d in DIAGONALS)
    z_line=.5*line_pair(occupations,AXIS,1)
    upper=3*n-r_plus-r_minus-z_line
    true=sum(v for p,v in occupations.items() if p not in SHELL)
    assert upper+3e-12*max(1.,n)>=true
    return dict(case=name,mean_N=n,diagonal1_weight=r_plus,diagonal2_weight=r_minus,
                axial_weight=z_line,true_mean_out=true,response_upper=upper)


def main():
    core={(1,0,0):.9,(-1,0,0):.05,(0,1,0):.15,(0,-1,0):.9}
    cases=[result("asymmetric shell",core)]
    for name,leak in (("same planar projection, axial excitation",(1,0,2)),
                      ("outside planar projection",(2,1,0)),("rest particle",(0,0,0))):
        mixture=core.copy()
        mixture[(1,0,0)]-=.01
        mixture[leak]=.01
        cases.append(result(name,mixture))
    rng=np.random.default_rng(18453)
    support=list(product(range(-3,4),repeat=3))
    margins=[]
    for _ in range(40):
        idx=rng.choice(len(support),size=12,replace=False)
        weights=rng.dirichlet(np.ones(12))*rng.uniform(.1,10.)
        row=result("random",dict(zip((support[i] for i in idx),weights)))
        margins.append(row["response_upper"]-row["true_mean_out"])
    assert abs(cases[0]["response_upper"])<1e-12
    assert abs(cases[1]["response_upper"]-.01)<1e-12
    target=Path(__file__).with_name("support.csv")
    with target.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(cases[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(cases)
    print("Checked 40 random nonnegative momentum distributions. Minimum slack:",min(margins))
    for row in cases:
        print(row)


if __name__=="__main__":
    main()
