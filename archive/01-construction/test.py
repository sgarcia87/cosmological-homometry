import numpy as np
from scipy.integrate import solve_ivp, quad
from collections import Counter
import json,csv
from pathlib import Path
D=Path(__file__).parent
A={0,1,3}; B={0,7,12}
S=sorted(a+b for a in A for b in B); T=sorted(a+12-b for a in A for b in B)
def diff(s): return Counter(x-y for x in s for y in s)
assert len(set(S))==len(set(T))==9 and diff(S)==diff(T)
assert S!=T and S!=sorted(15-x for x in T)
w=.022
centers=lambda s: (np.array(s)+1)/17

def bump(x):
    return np.exp(1-1/(1-x*x)) if abs(x)<1 else 0.
def f(t,s):return sum(bump((t-c)/w) for c in centers(s))
def free(t,o):
    c=np.cos(o*t); s=np.sin(o*t); return np.array([[c,s],[-s,c]])
def one(o,m,e,tol):
    def rhs(t,y):return (np.array([[0,o],[-o-m*m*e*bump(t/w)/o,0]])@y.reshape(2,2)).ravel()
    return solve_ivp(rhs,[-w,w],np.eye(2).ravel(),rtol=tol,atol=tol*.03,max_step=w/12,method='DOP853').y[:,-1].reshape(2,2)
def total(o,P,s):
    M=np.eye(2); prev=0
    for c in centers(s):
        M=P@free(c-w-prev,o)@M;prev=c+w
    return free(1-prev,o)@M
# initial normalized positive-frequency mode (1,-i); output coefficients with global e^-i omega eta convention
# (q+i p)/2 gives alpha e^-i omega, (q-i p)/2 gives beta e^+i omega

def bog(M,o):
    q,p=M@np.array([1,-1j]);return (q+1j*p)*np.exp(1j*o)/2,(q-1j*p)*np.exp(-1j*o)/2

def born(o,m,s):
    F=quad(lambda x:bump(x/w)*np.cos(2*o*x),-w,w,epsabs=1e-13)[0]
    return 1j*m*m/(2*o)*F*np.exp(-2j*o*centers(s)).sum()
rows=[]
for m in [0,1,3,6]:
 for k in [1,3,5,10,20]:
  o=np.hypot(m,k); bs,bt=born(o,m,S),born(o,m,T)
  assert abs(abs(bs)**2-abs(bt)**2)<1e-12
  for e in [.001,.003,.01,.03,.1,.3,1.]:
   vals=[]
   for tol in [1e-10,2e-13]:
    P=one(o,m,e,tol); Ms,Mt=total(o,P,S),total(o,P,T)
    a,b=bog(Ms,o); c,d=bog(Mt,o)
    assert max(abs(abs(a)**2-abs(b)**2-1),abs(abs(c)**2-abs(d)**2-1))<2e-9
    vals.append((a,b,c,d))
   a,b,c,d=vals[-1]; error=max(abs(x-y) for x,y in zip(*vals))
   rows.append(dict(m=m,k=k,eps=e,born_N=abs(bs)**2*e**2,N_A=abs(b)**2,N_B=abs(d)**2,delta_N=abs(abs(b)**2-abs(d)**2),delta_beta=abs(b-d),delta_anomalous=abs(a*b.conjugate()-c*d.conjugate()),delta_Born_beta=abs(bs-bt)*e,solver_error=error))
# positive integral in conformal time for geodesic momentum p: dx/deta=p/sqrt(a^2+p^2), dτ/deta=a^2/sqrt(a^2+p^2)
geo=[]
for e in [.1,1.]:
 for p in [0,.5,1,5,20]:
  def ints(s):
   cuts=[0]+[z for c in centers(s) for z in [c-w,c+w]]+[1]
   out=[]
   for typ in [0,1]:
    def integrand(t):
     aa=1+e*f(t,s);return (p if typ==0 else aa)/np.sqrt(aa+p*p)
    out.append(sum(quad(integrand,l,r,epsabs=1e-12)[0] for l,r in zip(cuts,cuts[1:])))
   return out
  x,y=ints(S),ints(T);geo.append(dict(eps=e,p=p,D_A=x[0],D_B=y[0],tau_A=x[1],tau_B=y[1]))
with open(D/'modes.csv','w') as f1:
 wr=csv.DictWriter(f1,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
with open(D/'geodesics.csv','w') as f1:
 wr=csv.DictWriter(f1,fieldnames=geo[0]);wr.writeheader();wr.writerows(geo)
summary=dict(S=S,T=T,number_modes=len(rows),max_solver_error=max(r['solver_error'] for r in rows),max_geodesic_difference=max(max(abs(r['D_A']-r['D_B']),abs(r['tau_A']-r['tau_B'])) for r in geo),example=[r for r in rows if r['m']==3 and r['k']==5],massless_max_N=max(max(r['N_A'],r['N_B']) for r in rows if r['m']==0))
(D/'results.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2))
