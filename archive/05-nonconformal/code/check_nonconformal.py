"""Separate cosmology check prompted by Gemini's review. Prescribed FLRW only."""
from itertools import product
from pathlib import Path
import json, math
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1]

def centers(bits):
    return np.array(sorted(sum(5**j*x for j,x in enumerate(xs)) for xs in product(*[(0,1,3) if b==0 else (0,2,3) for b in bits])))

def direct(bits,xi,m,k,eps,asym,refine):
    r=len(bits); d=1/(3*(5**r-1)/4+2); w=d/4; c=(centers(bits)+1)*d; omega=math.hypot(m,k)
    def rhs(t,y):
        x=(t-c)/w; x=x[abs(x)<1]
        if len(x):
            v=1-x*x; h=np.exp(1-1/v); f1=-2*x/v**2; f2=-2/v**2-8*x*x/v**3
            B=1+eps*np.sum(h*(1+asym*x))
            B1=eps*np.sum(h*(f1*(1+asym*x)+asym))/w
            B2=eps*np.sum(h*((f1*f1+f2)*(1+asym*x)+2*asym*f1))/w**2
            curv=B2/(2*B)-B1*B1/(4*B*B)
        else:B=1;curv=0
        return [y[1],-(k*k+m*m*B+(6*xi-1)*curv)*y[0]]
    sol=solve_ivp(rhs,[0,1],[1+0j,-1j*omega],rtol=2e-11/refine,atol=2e-13/refine,max_step=w/(8*refine),method='DOP853')
    assert sol.success
    q,p=sol.y[:,-1];a=(q+1j*p/omega)*np.exp(1j*omega)/2;b=(q-1j*p/omega)*np.exp(-1j*omega)/2
    return a,b

def main():
    cases=[]
    for xi,m,k,eps,asym in [(0,0,1,.25,0),(0,0,8,.25,.6),(0,3,5,.25,.6),(1/6,3,5,.25,.6),(1/3,0,8,.25,0),(1/3,3,5,.25,.6)]:
        vals=[]
        for refine in (1,2):
            v=np.array([direct(b,xi,m,k,eps,asym,refine) for b in product((0,1),repeat=2)])
            A=v[:,0];B=v[:,1];N=abs(B)**2
            entry=dict(refine=refine,alpha_relative=float(max(abs(A-A[0]))/max(1,abs(A[0]))),N_relative=float(max(abs(N-N[0]))/max(1,N[0])),N=float(N[0]),beta_difference=float(max(abs(B-B[0]))),wronskian_relative=float(max(abs(abs(A)**2-N-1))/max(1,N[0])))
            assert entry['alpha_relative']<1e-7 and entry['N_relative']<1e-7 and entry['wronskian_relative']<1e-7,entry
            vals.append(entry)
        cases.append(dict(xi=xi,m=m,k=k,eps=eps,asym=asym,refinements=vals));print(cases[-1],flush=True)
    (ROOT/'results'/'nonconformal.json').write_text(json.dumps(dict(cases=cases,integrations=48),indent=2)+'\n')
if __name__=='__main__':main()
