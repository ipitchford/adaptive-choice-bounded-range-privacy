#!/usr/bin/env python3
"""Read adaptive.cpp result CSV, returning certified analytic inverse bounds."""
import csv
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
import argparse
def axis(i,step,upper):
    with localcontext() as c:
        c.prec=60
        c.rounding=ROUND_CEILING if upper else ROUND_FLOOR
        y=(D(step.numerator*i)/D(step.denominator)).exp()
        return F(y.next_plus() if upper else y.next_minus())
def logbound(y,upper,digits):
    with localcontext() as c:
        c.prec=60
        c.rounding=ROUND_CEILING if upper else ROUND_FLOOR
        v=(D(y.numerator)/D(y.denominator)).ln()
        v=v.next_plus() if upper else v.next_minus()
        return v.quantize(D(1).scaleb(-digits))
def invert(path,p,q,m,delta='1e-6',digits=8):
    step=F(p,q*m)
    D0=F(delta)
    assert 0<D0<1 and 1<=digits<=30
    low=-1;high=None;rows={}
    with open(path) as f:
        for i,row in enumerate(csv.DictReader(f)):
            assert i==int(row['index'])
            low_i,up_i=F(float(row['low'])),F(float(row['high']))
            assert low_i<=up_i
            rows[i]=(low_i,up_i)
            if low_i>D0:low=i
            if high is None and up_i<=D0:high=i
            if high is not None:break
            if i>256:rows.pop(i-257,None)
    if high is None:raise ValueError('Target below computed range.')
    if high==0:return D(0),D(0)
    i=high-1
    y0,y1=axis(i,step,True),axis(high,step,True)
    w=(rows[i][1]-D0)/(rows[i][1]-rows[high][1])
    U=logbound(y0+(y1-y0)*w,True,digits)
    if low<0:return D(0),U
    if low not in rows: return D(0),U
    y0=axis(low,step,False)
    best=y0
    for j in range(low-1,max(-1,low-256),-1):
        if j not in rows: break
        if rows[j][1]<=rows[low][0]:continue
        w=(rows[low][0]-D0)/(rows[j][1]-rows[low][0])
        best=max(best,y0+w*(y0-axis(j,step,True)))
    return max(D(0),logbound(best,False,digits)),U

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("csv")
    for s in ('p','q','m'):a.add_argument(s,type=int)
    a.add_argument('--delta',default='1e-6')
    a.add_argument('--digits',type=int,default=8)
    args=a.parse_args()
    print(*invert(args.csv,args.p,args.q,args.m,args.delta,args.digits))
