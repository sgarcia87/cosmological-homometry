import numpy as np
from scipy.integrate import solve_ivp
from collections import Counter
from pathlib import Path
import json
D=Path(__file__).parent
S=[0,1,3,7,8,10,12,13,15]; T=[0,1,3,5,6,8,12,13,15]
w=.022

def solve(s,m,k,e):
 c=(np.array(s)+1)/17; o=np.hypot(m,k)
 def rhs(t,y):
  x=(t-c)/w; x=x[abs(x)<1]; f=np.exp(1-1/(1-x*x)).sum()
  return [y[1],-(o*o+m*m*e*f)*y[0]]
 q,p=solve_ivp(rhs,[0,1],[1+0j,-1j*o],rtol=2e-12,atol=2e-13,max_step=w/15,method='DOP853').y[:,-1]
 return (q+1j*p/o)*np.exp(1j*o)/2,(q-1j*p/o)*np.exp(-1j*o)/2
cases=[]
for m,k,e in [(0,5,1),(3,5,.1),(3,5,1),(6,3,1),(6,20,1),(1,1,.03)]:
 a,b=solve(S,m,k,e); c,d=solve(T,m,k,e)
 cases.append(dict(m=m,k=k,eps=e,delta_alpha=abs(a-c),delta_N=abs(abs(b)**2-abs(d)**2),N_A=abs(b)**2,N_B=abs(d)**2,delta_anomalous=abs(a*b.conjugate()-c*d.conjugate())))
# generic group test with arbitrary blocks and arbitrary gap lists
rng=np.random.default_rng(20261201); errs=[]
for j in range(1000):
 r=rng.uniform(0,1); phi,theta=rng.uniform(-np.pi,np.pi,2)
 a=np.cosh(r)*np.exp(1j*phi); b=np.sinh(r)*np.exp(1j*theta)
 M=np.array([[a,b.conjugate()],[b,a.conjugate()]])
 gaps=rng.uniform(-np.pi,np.pi,rng.integers(2,7))
 def product(gaps):
  P=M.copy()
  for g in gaps: P=M@np.diag([np.exp(-1j*g),np.exp(1j*g)])@P
  return P
 X,Y=product(gaps),product(gaps[::-1]); errs.append(abs(X[0,0]-Y[0,0])/max(1,abs(X[0,0])))
assert max(errs)<1e-12
# recursive family: independent reversal of radix-three digits of asymmetric 3-point sets.
# mixed-radix disjoint by powers of 5; digits {0,1,3} or {0,2,3}.
from itertools import product
families=[]
for r in range(1,5):
 seq=[]
 for b in product([0,1],repeat=r):
  seq.append(tuple(sorted(sum(x*5**i for i,x in enumerate(xs)) for xs in product(*[([0,1,3] if z==0 else [0,2,3]) for z in b]))))
 assert len(set(seq))==2**r
 assert all(Counter(x-y for x in s for y in s)==Counter(x-y for x in seq[0] for y in seq[0]) for s in seq)
 families.append(dict(levels=r,profiles=len(seq),mod_reflection=len(seq)//2,pulses=len(seq[0])))
(D/'independent.json').write_text(json.dumps(dict(direct_ode=cases,generic_group_tests=1000,max_relative_alpha_error=max(errs),recursive_family=families),indent=2)); print((D/'independent.json').read_text())
