import numpy as np, math,json
from pathlib import Path
from itertools import product
from scipy.integrate import solve_ivp
from phase import family,m,eps,I,ks
P=Path(__file__).parent
C=math.log(1/.19)
checks=[]; out=[]
for r in range(1,9):
 step=1/(3*(5**r-1)/4+2);w=step/4
 Q=m*eps*3**r*w*I/2
 D=3**(r-1)*m*m*eps*w*I*step*math.exp(Q)
 B=math.cosh(Q)**2*D*D
 worst=0.;worstB=0.
 for k in ks:
  a,b,_=family(r,k);delta=abs(b[::2]-b[1::2]); worst=max(worst,float(max(delta)))
  worstB=max(worstB,float(max((1+abs(b[::2])**2)*delta**2)))
 assert worst<=D+1e-12 and worstB<=B+1e-12
 out.append(dict(r=r,histories=2**r,pulses=3**r,delta_upper=D,max_delta=worst,B_upper=B,max_B=worstB,copies_lower=math.ceil(C/math.log1p(B))))
# independent direct integration, explicit word, not recursive transfer.
for r in range(1,5):
 for bits in ([0]*r,[1]+[0]*(r-1),[1]*r):
  s=np.array(sorted(sum(x*5**j for j,x in enumerate(xs)) for xs in product(*[([0,1,3] if z==0 else [0,2,3]) for z in bits])))
  step=1/(3*(5**r-1)/4+2); w=step/4; centers=(s+1)*step;k=2.745728643216081; o=np.hypot(m,k)
  def rhs(t,y):
   x=(t-centers)/w;x=x[np.abs(x)<1];f=np.exp(1-1/(1-x*x)).sum()
   return [y[1],-(o*o+m*m*eps*f)*y[0]]
  q,p=solve_ivp(rhs,[0,1],[1+0j,-1j*o],rtol=2e-12,atol=2e-13,max_step=w/8,method='DOP853').y[:,-1]
  alpha=(q+1j*p/o)*np.exp(1j*o)/2;beta=(q-1j*p/o)*np.exp(-1j*o)/2
  a,b,_=family(r,k);i=sum(z*2**j for j,z in enumerate(bits));err=max(abs(a[i]-alpha),abs(b[i]-beta));assert err<2e-9
  checks.append(dict(r=r,bits=bits,err=err))
(P/'bound_results.json').write_text(json.dumps(dict(bounds=out,independent=checks),indent=2));print(json.dumps(out,indent=2));print('max direct error',max(x['err'] for x in checks))
