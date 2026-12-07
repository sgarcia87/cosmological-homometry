"""Finite check of the minimal three-mode occupation sector."""
from itertools import product
from math import gcd
from fractions import Fraction
def sector(N):
    return [(x,y,N-x-y) for x in range(N+1) for y in range(N-x+1)]
def collisions(N,u,v):
    counts={}
    for x,y,z in sector(N):
        f=u*y+(u+v)*z
        counts[f]=counts.get(f,0)+1
    return sum(k*(k-1)//2 for k in counts.values())
pairs=0;rows=0
for u,v in product(range(1,21),repeat=2):
    if gcd(u,v)!=1:continue
    for N in range(u+v+1):
        assert collisions(N,u,v)==int(N==u+v),(u,v,N)
        rows+=1
    pairs+=1
print(pairs,'razones coprimas;',rows,'sectores; primera colisión única en u+v')
for u,v in [(1,1),(1,2),(4,5)]:
    N=u+v;q=Fraction(1,10)
    print(u,v,'N=',N,'máximo aporte al sector en q=1/10:',float(2*(1-q)**3*q**N))
