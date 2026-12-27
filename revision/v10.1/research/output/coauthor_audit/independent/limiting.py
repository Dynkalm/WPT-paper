"""Exact signs and numerical limiting constants for the earlier restricted families.
Does not prove their continuation to finite positive drive. No external data needed.
"""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from math import gcd,log10
from collections import defaultdict
def H(y,c,m=1):
    return 1-c+(3-c)*y-3*m*c*y*y-(1+2*m+2*m*c)*y**3-m*y**4
c=Q(23,20)
# The second derivative of H is strictly negative on y>=0.
assert H(0,c)<0<H(Q(3,16),c) and H(Q(1,2),c)<0
# The quadratic upper bound for m>=2 has strictly negative maximum.
assert 1-c+(3-c)**2/(24*c)<0
print("One active triple has two positive roots, simultaneous triples have none in this reduction.")
for m in (1,2):
    S=(0,1,2,5,10)[:1+2*m]
    adds=defaultdict(list)
    for a,b in combinations_with_replacement(S,2):
        adds[a+b].append((a,b))
    assert {k for k in adds if len(adds[k])>1}==set(S[2::2])
    extra=[]
    for i,j in combinations(S[1:],2):
        if (i,j) in [(1,2),(5,10)]:continue
        d=gcd(1457+i,1457+j)
        if all((1457+k)%d for k in S if k not in (i,j)):
            extra.append((i,j,d))
    assert extra==([] if m==1 else [(1,5,2),(1,10,9)])
    print("Leading set",S,"allowed cross pairs",extra,"conditional count",16+2*m+len(extra))
# Solve the larger-root stationarity and zero score-difference conditions.
# Leading sphere ratios v proportional to (1,s,y), s^2=y^2(2+y)/(1+y).
def evaluate(c):
    l,r=3/16,.5
    assert H(l,c)>0>H(r,c)
    for _ in range(72):
        y=(l+r)/2
        if H(y,c)>0:l=y
        else:r=y
    z=y*y*(2+y)/(1+y)
    w=1+z+y*y
    off=(z+y*y)/w
    score=(z+y*y+z*y*y+2*z*y)/w**2-c*off
    return score,off
l,r=1.1,7/6
assert evaluate(l)[0]>0>evaluate(r)[0]
for _ in range(70):
    c=(l+r)/2
    if evaluate(c)[0]>0:l=c
    else:r=c
_,off=evaluate(c)
assert .86293 < 1/c < .86294 and .14596<off<.14598
print("Small-gap limit. P_switch",1/c,"fraction moved",off,"separation dB",10*log10(c))
print("The limit is a different channel family from the fixed finite-power Triplet.")
print("All consistency checks passed.")
