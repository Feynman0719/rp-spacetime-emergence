"""Reconstruct integer trial vectors; the independent verifier uses only the integers."""
from pathlib import Path
import json,sys,csv
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'code'))
from moments import moments
import mpmath as m
dst=Path(sys.argv[1]);records=[]
for row in csv.DictReader((root/'results/check/precision.csv').open()):
    n=int(row['order'])
    X,_=moments(row['r'],'.075',n,154)
    M=m.matrix([[X[1+i+j] for i in range(n-1)] for j in range(n-1)])
    p=list(m.lu_solve(M,m.matrix([-X[n+j] for j in range(n-1)])))+[m.mpf(1)]
    a=[int(m.nint(v*10**82/m.norm(p))) for v in p]
    records.append(dict(r=row['r'],vector=a))
with dst.open('x') as f:json.dump(records,f,indent=2);f.write('\n')
