#!/usr/bin/env python3
"""Rigorous intervals for the convolution of the one-step BR envelope.
The calculation deliberately does not use the adaptive or fixed-design code.
Input thresholds are exact finite decimals. Demonstration grid h=1/10.
"""
from decimal import Decimal as D, localcontext, ROUND_CEILING, ROUND_FLOOR
from math import comb, factorial
import sys

def bounds(n,x,h='0.1',prec=240):
    x,h=D(x),D(h)
    assert 1<=n<=1000 and h==D('0.1') and 0<=x<=n*h and x.as_tuple().exponent>=-22
    if x==n*h:return D(0),D(0)
    with localcontext() as c:
        c.prec=prec
        assert prec>=160
        gap=n*h-x
        low,high=D(0),D(0)
        for j in range(n//2+1):
            y=gap-2*h*j
            if y<=0:break
            def series(up):
                c.rounding=ROUND_CEILING if up else ROUND_FLOOR
                # y**(n+1) formed from integers only
                sign,digits,ex=y.as_tuple()
                assert not sign
                yi=int(''.join(map(str,digits)))
                term=D(yi**(n+1)).scaleb(ex*(n+1))/D(factorial(n+1))
                tot=term
                k=n+1
                while True:
                    term=term*(y*y)/(4*(k+1)*(k+2))
                    k+=2
                    if term<tot*D(10)**(-prec+6):
                        # y <= n/10 so ratio < 0.0025
                        if up: tot+=2*term
                        return D(comb(n,j))*tot
                    tot+=term
            lo,hi=series(False),series(True)
            if j%2:lo,hi=hi.copy_negate(),lo.copy_negate()
            c.rounding=ROUND_FLOOR
            low+=lo
            c.rounding=ROUND_CEILING
            high+=hi
        if low<=0:raise ArithmeticError('increase precision')
        e=(-h).exp()
        w=(-gap/2).exp()
        c.rounding=ROUND_FLOOR
        denlo=2*(1-e.next_plus())
        c.rounding=ROUND_CEILING
        denhi=2*(1-e.next_minus())
        high*=w.next_plus()
        for i in range(n): high/=denlo
        c.rounding=ROUND_FLOOR
        low*=w.next_minus()
        for i in range(n): low/=denhi
        return low,high

def brackets(n,places=7):
    unit=D(10)**-places
    l,r=0,int(D('0.1')*n/unit)
    while r-l>1:
        m=(l+r)//2
        low,high=bounds(n,unit*m)
        if low>D('1e-6'):l=m
        elif high<D('1e-6'):r=m
        else: raise ArithmeticError('ambiguous')
    return unit*l,unit*r

def check(n,l,r):
    a,b=bounds(n,l),bounds(n,r)
    assert a[0]>D('1e-6')>b[1] and D(l)<D(r)
    print(n,l,r,'profile at left >=',format(a[0],'.16e'),'at right <=',format(b[1],'.16e'))
if __name__=='__main__':
    if '--search' in sys.argv:
        for n in [10,100,1000]:check(n,*brackets(n))
    else:
        for row in [(10,"0.6861286","0.6861287"),(100,"2.6117732","2.6117733"),(1000,"9.8379534","9.8379535")]:check(*row)
