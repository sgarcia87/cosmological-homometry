"""Lightweight integrity and mathematical checks; does not rewrite archive."""
from pathlib import Path
from hashlib import sha256
from itertools import product
from collections import Counter
import json, math, sys
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parent

def verify_manifest(path):
    n=0
    for line in path.read_text().splitlines():
        digest, name=line.split(maxsplit=1)
        f=path.parent/name.lstrip('*')
        assert sha256(f.read_bytes()).hexdigest()==digest, str(f)
        n+=1
    return n

def word(bits):
    return sorted(sum(5**j*x for j,x in enumerate(xs)) for xs in product(*[(0,1,3) if b==0 else (0,2,3) for b in bits]))

def corr(s): return Counter(a-b for a in s for b in s)

def direct(s,r,k,m,asym):
    d=1/(3*(5**r-1)/4+2); w=d/4; centers=(np.array(s)+1)*d; o=math.hypot(k,m)
    def rhs(t,y):
        x=(t-centers)/w; x=x[abs(x)<1]
        f=np.sum(np.exp(1-1/(1-x*x))*(1+asym*x))
        return [y[1],-(o*o+m*m*f)*y[0]]
    sol=solve_ivp(rhs,[0,1],[1+0j,-1j*o],rtol=2e-11,atol=2e-13,max_step=w/10,method='DOP853')
    assert sol.success
    q,p=sol.y[:,-1]; return (q+1j*p/o)*np.exp(1j*o)/2,(q-1j*p/o)*np.exp(-1j*o)/2

def main():
    manifests={p.parent.name:verify_manifest(p) for p in sorted((ROOT/'archive').glob('*/SHA256SUMS'))}
    sizes=[]
    for r in range(1,6):
        ws=[word(b) for b in product((0,1),repeat=r)]; c=corr(ws[0]); L=max(ws[0]);
        assert len(set(map(tuple,ws)))==2**r and all(len(set(s))==3**r and corr(s)==c for s in ws)
        assert len({min(tuple(s),tuple(sorted(L-x for x in s))) for s in ws})==2**(r-1)
        sizes.append(len(ws))
    results=[]
    for asym in (0.,.6):
        for k,m in ((1.2,2.),(7.,3.)):
            vals=[direct(word(b),2,k,m,asym) for b in product((0,1),repeat=2)]
            a=np.array([v[0] for v in vals]); n=np.array([abs(v[1])**2 for v in vals]);
            ea=float(max(abs(a-a[0]))); en=float(max(abs(n-n[0])));
            assert ea<1e-8 and en<1e-8
            results.append(dict(asym=asym,k=k,m=m,alpha_error=ea,occupation_error=en))
    out=dict(original_manifest_entries=manifests,exact_catalog_sizes=sizes,direct_ode_four_profile_tests=results,python=sys.version.split()[0],numpy=np.__version__,scope='quick check only; historical sweeps not rerun')
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
