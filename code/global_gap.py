"""Finite sup_x(A_n(x)-B_n(x)) certificates for the three benchmark horizons.
SciPy/NumPy suggest near-optimal events only. Decimal checks are decisive.
Use with the CSV prefix of the h=1/10, M=8192 run.
"""
from fixed import D, evaluate, localcontext, ROUND_CEILING, ROUND_FLOOR
from run import compile_cpp
from pathlib import Path
import subprocess,sys,tempfile,math,csv
from functools import lru_cache
from array import array
import numpy as np
from scipy.special import bdtr
if not __debug__:raise RuntimeError('Assertions required')
def check(prefix,n,i0,target):
    U=array('d')
    step=D(1)/81920
    with open(str(prefix)+str(n)+'.csv') as f:
        for r in csv.DictReader(f):
            if len(U)==i0: L=D(float(r['low']))
            assert int(r['index'])==len(U)
            U.append(float(r['high']))
    assert len(U)=={10:81921,100:419841,1000:1413121}[n]
    x0=step*i0
    with localcontext() as ctx:
        ctx.rounding=ROUND_FLOOR
        low=(L-evaluate(n,'0.1',x0)[1]).quantize(D('1e-11'))
    assert target>low>0 and D(U[-1])<=target
    comb=[D(math.comb(n,k)) for k in range(n+1)]
    denom=D('.1').exp()
    jlist=np.arange(n)
    @lru_cache(maxsize=None)
    def axis(i):
        return (i*step).exp().next_plus()
    def cdf(j,p,q):
        # monotone in each formal input separately
        s=D(0);ratio=p/q
        for k in range(j,-1,-1): s=s*ratio+comb[k]
        for k in range(n):s*=q
        return s
    def line(i):
        x=i*step
        t=np.minimum(.1,(float(x)+(.1*(jlist+1)))/(n+1))
        p=np.minimum(1,np.expm1(t)/np.expm1(.1))
        j=int(np.nanargmax(bdtr(jlist,n,p)-math.exp(float(x))*bdtr(jlist,n,np.minimum(1,p*np.exp(.1-t)))))
        z=x+D('.1')*(j+1)
        if z>=D('.1')*(n+1):return D(0),D(0)
        with localcontext() as c:
            c.rounding=ROUND_FLOOR
            a=z/(n+1)
            pl=(a.exp().next_minus()-1)/(denom.next_plus()-1)
            ql=pl*(D('.1')-a.next_plus()).exp().next_minus()
            c.rounding=ROUND_CEILING
            b=z/(n+1)
            pu=(b.exp().next_plus()-1)/(denom.next_minus()-1)
            qu=pu*(D('.1')-a).exp().next_plus()
            assert 0<pl<=pu<1 and 0<ql<=qu<1
            Q=cdf(j,qu,1-ql)
            c.rounding=ROUND_FLOOR
            P=cdf(j,pl,1-pu)
            return P,Q
    count=0
    with localcontext() as c:
        c.rounding=ROUND_CEILING
        stack=[(0,len(U)-1)]
        while stack:
            l,r=stack.pop()
            if D(U[l])<=target:continue
            m=(l+r)//2
            P,Q=line(m);count+=1
            def excess(i):return D(U[i])-P+axis(i)*Q
            if max(excess(l),excess(r))<=target:continue
            if r-l==1:
                P,Q=line(r); count+=1
                if max(excess(l),excess(r))<=target:continue
                raise ValueError((n,l,r,excess(l),excess(r)))
            stack.extend([(l,m),(m,r)])
    print(n, x0, low,target,count,flush=True)
def run(pref):
    print('n witness_x lower upper lines_tested')
    for n,i,t in [(10,0,'0.00070004'),(100,12321,'0.00039830'),(1000,98333,'0.00020425')]:
        check(pref,n,i,D(t))
if __name__=='__main__':
    if len(sys.argv)>1:run(sys.argv[1])
    else:
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp); exe=tmp/'adaptive';compile_cpp(exe)
            subprocess.run([str(exe),'1000','1','10','8192',str(tmp/'cl')],check=True,stdout=subprocess.DEVNULL)
            run(tmp/'cl')
