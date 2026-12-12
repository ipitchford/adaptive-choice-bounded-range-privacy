#!/usr/bin/env python3
"""Certified fixed-design hockey-stick profile. Finite decimals only.
Run: python fixed.py 1000 0.1 1e-6
The default solver uses a floating-point proposal then verifies both endpoints.
The optional --slow flag avoids numpy and scipy entirely.
"""
import argparse
import math
from decimal import Decimal as D, localcontext, getcontext, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
getcontext().prec=55
def evaluate(n,h,x):
    """Return lower and upper Decimal bounds on B_n(x), for modest n,h,x."""
    h,x=D(h),D(x)
    assert 1<=n<=10000 and 0<h<=100 and 0<=x<=1000000
    assert min(h.as_tuple().exponent, x.as_tuple().exponent)>=-32
    if x>=n*h:return D(0),D(0)
    # Decimal.exp is correctly rounded to nearest in the active precision.
    # h and x have <=32 fractional digits, so x+(j+1)*h is exact.
    with localcontext() as c:
        c.rounding=ROUND_HALF_EVEN
        r=h.exp()
        denom_l=r.next_minus()-1
        denom_u=r.next_plus()-1
        pow_neg=[None]+[(-i*h).exp() for i in range(1,n+1)]
        cnk=[D(math.comb(n,i)) for i in range(n)]
        lo=hi=D(0)
        for j in range(n):
            z=x+(j+1)*h
            if z>=(n+1)*h: break
            c.rounding=ROUND_FLOOR
            a=(z/(n+1)).exp().next_minus()
            pl=max(D(0),(a-1)/denom_u)
            w_lo=[None]+[a*pow_neg[i].next_minus() for i in range(1,j+2)]
            c.rounding=ROUND_CEILING
            b=(z/(n+1)).exp().next_plus()
            pu=min(D(1),(b-1)/denom_l)
            w_hi=[None]+[b*pow_neg[i].next_plus() for i in range(1,j+2)]
            def bound(p,q,w):
                if q==0:return D(0)
                ratio=p/q
                total=D(0)
                for k in range(j,-1,-1):
                    total=total*ratio+cnk[k]*max(0,1-w[j+1-k])
                # Decimal non-integral powers need not round exactly. Use
                # repeated multiplication for a transparent directed bound.
                for _ in range(n): total*=q
                return total
            hi=max(hi,bound(pu,1-pl,w_lo))
            c.rounding=ROUND_FLOOR
            lo=max(lo,bound(pl,1-pu,w_hi))
        return lo,hi

def inverse(n,h,delta,digits=8,slow=False):
    h,delta=D(h),D(delta)
    assert 1<=digits<=18 and 0<delta<1 and h.as_tuple().exponent>=-14
    unit=D(10)**-digits
    top=int((n*h/unit).to_integral_value(rounding=ROUND_CEILING))
    def compare(i):
        l,u=evaluate(n,h,unit*i)
        if l>delta:return 1
        if u<=delta:return -1
        raise ArithmeticError("Target unresolved at this precision.")
    if not slow:
        try:
            import numpy as np
            from scipy.special import bdtr
            from scipy.optimize import brentq
            hv=float(h); j=np.arange(n)
            def proposal(x):
                t=np.clip((x+(j+1)*hv)/(n+1),0,hv)
                p=np.clip(np.expm1(t)/np.expm1(hv),0,1)
                pp=np.clip(np.exp(hv-t)*p,0,1)
                return np.max(bdtr(j,n,p)-np.exp(x)*bdtr(j,n,pp))-float(delta)
            root=brentq(proposal,0,min(500,n*hv)) if proposal(0)>0 else 0
            i=max(0,min(top-1,int(root/float(unit))))
            if (i==0 or compare(i)>0) and compare(i+1)<0:
                return i*unit,(i+1)*unit
        except (ImportError, ValueError,OverflowError):
            pass
    low,high=0,top
    while high-low>1:
        i=(low+high)//2
        if compare(i)>0:low=i
        else:high=i
    return low*unit,high*unit

if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('n',type=int)
    args.add_argument('h')
    args.add_argument('delta')
    args.add_argument('--digits',type=int,default=8)
    args.add_argument('--slow',action='store_true')
    opts=args.parse_args()
    print('B(0)',*evaluate(opts.n,opts.h,0))
    print('epsilon',*inverse(opts.n,opts.h,opts.delta,opts.digits,opts.slow))
