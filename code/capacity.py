#!/usr/bin/env python3
"""Certify both integer neighbours at a total budget of (8, 1e-6)."""
import csv,subprocess,tempfile
from pathlib import Path
from decimal import Decimal as D
from run import compile_cpp
from fixed import evaluate
from envelope import bounds
assert __debug__
delta=D('1e-6')
def verify(kind,n,lo,hi,last):
    assert lo<=hi
    if n==last: assert hi<delta
    else: assert n==last+1 and lo>delta
    print(kind,n,'PASS' if n==last else 'EXCEEDS',format(lo,'.14E'),format(hi,'.14E'))
with tempfile.TemporaryDirectory() as tmp:
    tmp=Path(tmp)
    exe=tmp/'adaptive'
    compile_cpp(exe)
    for n in [938,939]:
        subprocess.run([str(exe),str(n),'1','10','256',str(tmp/'cl')],check=True,stdout=subprocess.DEVNULL)
        with (tmp/f'cl{n}.csv').open() as f:
            row=next(r for r in csv.DictReader(f) if int(r['index'])==8*10*256)
            verify('adaptive',n,D(float(row['low'])),D(float(row['high'])),938)
for n in [939,940]:verify('predetermined',n,*evaluate(n,'0.1','8'),939)
for n in [706,707]:verify('envelope',n,*bounds(n,'8'),706)
