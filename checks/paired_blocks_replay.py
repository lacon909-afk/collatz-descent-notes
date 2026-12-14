"""Replay 5,168 actual local words and check two independent log series."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import runpy

if not __debug__:
    raise SystemExit("Assertions must be enabled")

m = runpy.run_path(str(Path(__file__).with_name("paired_blocks.py")))

def log(k):
    # Enclose 2 atanh(1/k) directly, without rescaling or rounding.
    lo=sum(F(2,i*k**i) for i in range(1,721,2))
    return lo,lo+F(2*k*k,721*(k*k-1)*k**721)


l2,h2=log(3)
l3,h3=log(2)
assert m['LO2']<l2*m['SCALE']<h2*m['SCALE']<m['HI2']
assert m['LO3']<l3*m['SCALE']<h3*m['SCALE']<m['HI3']


def v2(x):
    return (x&-x).bit_length()-1


def execute(start,word):
    y=start
    for b in word:
        assert y%2==int(b)
        y=(3*y+1)//2 if y%2 else y//2
    return y


H,J="110","1110"
checks=[0,0]
for prev,u,v,after in product(range(4),range(1,18),range(1,20),range(4)):
    word=J*prev+H*u+J*v+H*after
    P=len(word)
    offset=0
    for i,b in enumerate(word):
        if b=='1': offset=3*offset+2**i
    # Obtain the residue of the word and replay all four runs.
    n=(-offset*pow(3,-word.count("1"),1<<P))%(1<<P)
    x=execute(n,J*prev)
    z=execute(x,H*u)
    y=execute(z,J*v)
    execute(y,H*after)
    assert (x+5)%8**u==0
    b=(x+5)//8**u
    assert z+5==9**u*b
    assert 16**v*(11*y+19)==27**v*(11*9**u*b-36)
    h=int(prev>0)
    assert b%9**h==0
    t=b//9**h
    assert t<2**((x+5).bit_length()-3*h-3*u)
    if after:
        c=36//9**h
        coef=11*9**u
        assert v2(coef*t-c)==4*v+2
        B=(x+5).bit_length()-3*h-3*u
        rep=c*pow(coef,-1,2**B)%(2**B)
        assert 4*v+2<=v2(coef*rep-c)
    checks[int(bool(after))]+=1
print('Actual prefixes without and with following H:',checks)
print('Independent log series OK')
