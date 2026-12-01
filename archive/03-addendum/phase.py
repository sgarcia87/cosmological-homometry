import numpy as np
from scipy.integrate import solve_ivp, quad
from pathlib import Path
import json,csv, math
P=Path(__file__).parent
m=3.; eps=1.; ks=np.linspace(.2,30,200)
I=quad(lambda x:np.exp(1-1/(1-x*x)),-1,1,epsabs=1e-13)[0]
def f(x): return np.exp(1-1/(1-x*x)) if abs(x)<1 else 0.
def free(t,o):
 c,s=np.cos(o*t),np.sin(o*t);return np.array([[c,s],[-s,c]])
def pulse(w,o,tol):
 def rhs(x,y):return (w*np.array([[0,o],[-o-m*m*eps*f(x)/o,0]])@y.reshape(2,2)).ravel()
 return solve_ivp(rhs,[-1,1],np.eye(2).ravel(),rtol=tol,atol=tol*.03,max_step=.1,method='DOP853').y[:,-1].reshape(2,2)
def family(r,k,tol=2e-12):
 o=np.hypot(m,k); step=1/(3*(5**r-1)/4+2); w=step/4
 B=pulse(w,o,tol)[None,:,:]; extent=2*w
 for j in range(r):
  d=step*5**j; F=free(d-extent,o); G=free(2*d-extent,o)
  B=np.concatenate([B@G@B@F@B,B@F@B@G@B]); extent+=3*d
 E=free(step-w,o); B=E@B@E
 q,p=(B@np.array([1,-1j])).T
 a=(q+1j*p)*np.exp(1j*o)/2;b=(q-1j*p)*np.exp(-1j*o)/2
 return a,b,step

def stats(r,k,tol=2e-12):
 a,b,step=family(r,k,tol);N=float(np.mean(abs(b)**2)); angle=np.sort(np.angle(b/a)); gap=float(np.min(np.diff(np.r_[angle,angle[0]+2*np.pi])))
 B=4*N*(N+1)*np.sin(gap/2)**2
 nmax=np.sinh(m*eps*3**r*step*I/8)**2
 bound=4*nmax*(nmax+1)*np.sin(np.pi/(2**r))**2
 C=math.log(1/.19)
 return dict(r=r,k=float(k),N=N,gap=gap,alpha_error=float(np.ptp(a.real)+np.ptp(a.imag)),N_error=float(np.ptp(abs(b)**2)),wronskian_error=float(np.max(abs(abs(a)**2-abs(b)**2-1))),log_fid_loss=float(np.log1p(B)),copies=math.ceil(C/np.log1p(B)) if B>0 else None,uniform_lower=math.ceil(C/np.log1p(bound)),N_upper=float(nmax))
if __name__=='__main__':
 rows=[]; summary=[]
 for r in range(1,9):
  rr=[stats(r,k) for k in ks];rows+=rr
  best=max(rr,key=lambda d:d['log_fid_loss']);check=stats(r,best['k'],2e-13)
  assert best['alpha_error']<1e-9 and best['wronskian_error']<1e-9 and best['N']<=best['N_upper']+1e-12
  summary.append(dict(best=best,repeat=check));print(r,best,flush=True)
 with (P/'scan.csv').open('w') as f1:
  wr=csv.DictWriter(f1,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
 (P/'results.json').write_text(json.dumps(dict(m=m,eps=eps,scan_points=len(ks),bump_integral=I,summary=summary,max_alpha_error=max(x['alpha_error'] for x in rows),max_N_error=max(x['N_error'] for x in rows),max_wronskian_error=max(x['wronskian_error'] for x in rows)),indent=2))
