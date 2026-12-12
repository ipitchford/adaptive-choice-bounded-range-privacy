"""Recompute the block experiment and enclose q_k with rational arithmetic."""
from pathlib import Path
from fractions import Fraction as F
from tempfile import TemporaryDirectory
import subprocess, os, csv
root=Path(__file__).resolve().parent
with TemporaryDirectory() as temp:
    binary=Path(temp)/'blocks'
    subprocess.run([os.getenv('CXX','g++'),'-O3','-std=c++20',str(root/'blocks.cpp'),'-o',str(binary)],check=True)
    out=subprocess.check_output([str(binary)])
    assert out==(root.parent/'data/blocks.csv').read_bytes()
D=2**40
def show(t,up):
    j=(t*10**9).__ceil__() if up else (t*10**9).__floor__()
    return f'{j//10**9}.{j%10**9:09d}'
print('k,q_lo,q_hi,k_excess_lo,k_excess_hi')
for row in csv.DictReader(out.decode().splitlines()):
    k,M,last,total,slack=map(int,row.values())
    # q = 16/k times integral over positive half-axis
    trap=F(total,2*M*D)
    trunc=F(k,D) # payoff beyond cut at most 1/D to end of support
    grid_error=F(k,4*M*M)+F(slack+k,D)
    lo=F(16,k)*(trap-F(1,8*M*M))
    hi=F(16,k)*(trap+F(last,M)*grid_error+trunc)
    if k in (1,2):assert lo<={1:F(4,3),2:F(29,24)}[k]<=hi
    print(k,show(lo,False),show(hi,True),show(k*(lo-1),False),show(k*(hi-1),True),sep=',')
