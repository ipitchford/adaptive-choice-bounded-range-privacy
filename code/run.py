#!/usr/bin/env python3
"""Compile, run checks and reproduce finite profile enclosures. No SciPy required."""
import argparse, csv, math, os, subprocess, tempfile
from pathlib import Path
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from fixed import evaluate
from invert import invert
ROOT=Path(__file__).resolve().parent
def compile_cpp(exe,exact=False):
    cmd=[os.environ.get("CXX","g++"),'-O3','-std=c++20','-ffp-contract=off','-fno-fast-math']
    if exact:cmd.append('-DEXACT')
    # CPPFLAGS/LDFLAGS let a non-default GMP location be used (e.g. Homebrew on macOS).
    cmd+=os.environ.get('CPPFLAGS','').split()
    subprocess.run(cmd+[str(ROOT/'adaptive.cpp')]+os.environ.get('LDFLAGS','').split()+['-lgmpxx','-lgmp','-o',str(exe)],check=True)

def brute(n,p,q,m):
    # Direct maximisation on the full two-sided grid at 65 decimal digits.
    # This independent diagnostic does not use the reflected half-grid or hull.
    with localcontext() as c:
        c.prec=65
        s=D(p)/(q*m)
        r=(s*m).exp()
        neg=[((s*i).exp()-1)/(r-1) for i in range(m+1)]
        a={i:max(D(0),1-(s*i).exp()) for i in range(-n*m,n*m+1)}
        # Shrinking light cone for grid points [0,nm] at the final step.
        for j in range(1,n+1):
            def read(k):
                return a[k] if k in a else max(D(0),1-(s*k).exp())
            a={i:max((1-t)*read(i-z)+t*read(i-z+m) for z,t in enumerate(neg))
               for i in range(-m*(n-j),m*n+1)}
        return a

def check(d,exe):
    exact=d/'adaptive-exact'
    compile_cpp(exact,True)
    for n,p,q,m in [(1,1,10,15),(3,1,10,8),(4,1,2,5),(5,1,1,6)]:
        for binary,prefix in ((exe,'fast'),(exact,'exact')):
            subprocess.run([str(binary),str(n),str(p),str(q),str(m),str(d/prefix),'brute'],
                           check=True,stdout=subprocess.DEVNULL)
        f=d/f'fast{n}.csv'
        assert f.read_bytes()==(d/f'exact{n}.csv').read_bytes()
        a=brute(n,p,q,m)
        refined=brute(n,p,q,m*4)
        with f.open() as data:
            rows=list(csv.DictReader(data))
            assert len(rows)==n*m+1
            for i,row in enumerate(rows):
                l,u=D(float(row['low'])),D(float(row['high']))
                assert l-D('1e-52')<=a[i]<=refined[4*i]+D('1e-52')<=u+D('2e-52')
                if n==1:
                    h=D(p)/q
                    exactval=(((h/2).exp()-(h*i/(2*m)).exp())**2)/(h.exp()-1)
                    assert l-D('1e-52')<=exactval<=u+D('1e-52')
        print('Checked fast / exact rational hull, exhaustive maximisers, direct / 4x refined grid',n,p,q,m,flush=True)
    for s in ('0','0.02','0.05','0.09'):
        l,u=evaluate(1,'0.1',s)
        with localcontext() as c:
            c.prec=75
            exactval=((D('.05').exp()-(D(s)/2).exp())**2)/(D('.1').exp()-1)
            assert l<=exactval<=u
    print('Checked one-step analytic solution, adaptive and fixed.',flush=True)
def dec(v,upper):
    with localcontext() as c:
        c.rounding=ROUND_CEILING if upper else ROUND_FLOOR
        return D(v).quantize(D("1e-14"))
def reproduce(d,exe,m):
    subprocess.run([str(exe),'1000','1','10',str(m),str(d/'profile')],check=True)
    rows=[['n','h','m','delta','A_eps_lo','A_eps_hi','B_eps_lo','B_eps_hi','gap_lo','gap_hi',
          'A0_lo','A0_hi','B0_lo','B0_hi']]
    for n,x1 in ((10,'0.62863683877'),(100,'2.24602621245'),(1000,'8.30064516027')):
        x=D(x1); z=x+D('1e-11'); target=D('1e-6')
        # The proposed fixed brackets become usable only after both tests pass.
        assert evaluate(n,'0.1',x)[0]>target
        assert evaluate(n,'0.1',z)[1]<target
        bl,bh=evaluate(n,'0.1',0)
        path=d/f'profile{n}.csv'
        with path.open() as f:
            first=next(csv.DictReader(f))
            al,ah=float(first['low']),float(first['high'])
        l,u=invert(path,1,10,m,delta='1e-6',digits=10)
        assert l>z
        row=[n,'0.1',m,'1e-6',l,u,x,z,l-z,u-x,dec(al,False),dec(ah,True),dec(bl,False),dec(bh,True)]
        rows.append(row)
        print(','.join(map(str,row)),flush=True)
    if m==8192 and (ROOT/'results.csv').is_file():
        with (ROOT/'results.csv').open() as f:
            old=list(csv.reader(f))
        assert [[str(v) for v in r] for r in rows]==old
        print('Reproduced results.csv.')
    else:
        with open(f'results-{m}.csv','w',newline='') as f: csv.writer(f).writerows(rows)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--checks-only',action='store_true')
    parser.add_argument('--m',type=int,default=8192)
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('Python assertions must be enabled')
    with tempfile.TemporaryDirectory() as temp:
        d=Path(temp); exe=d/'adaptive'
        compile_cpp(exe)
        check(d,exe)
        if not args.checks_only:reproduce(d,exe,args.m)
