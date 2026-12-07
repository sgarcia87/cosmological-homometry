"""Finite scan and independent full-ODE controls for prescribed FLRW catalogue."""
from fractions import Fraction
from itertools import product,combinations
from functools import lru_cache
import sys,json,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
m=3.;eps=1.
def F(t,o):
    c,s=np.cos(o*t),np.sin(o*t);return np.array([[c,s],[-s,c]])
@lru_cache(None)
def modes(r,omega,precision=0):
    o=float(omega);delta=1/(3*(5**r-1)/4+2);w=delta/4
    def rhs(x,y):
        h=np.exp(1-1/(1-x*x)) if abs(x)<1 else 0
        return (w*np.array([[0,o],[-o-m*m*eps*h/o,0]])@y.reshape(2,2)).ravel()
    tol=2e-12 if not precision else 2e-13
    P=solve_ivp(rhs,[-1,1],np.eye(2).ravel(),method='DOP853',rtol=tol,atol=.03*tol,max_step=.10/(1+precision))
    assert P.success
    B=P.y[:,-1].reshape(1,2,2);extent=2*w
    for j in range(r):
        d=delta*5**j;X,Y=F(d-extent,o),F(2*d-extent,o)
        B=np.concatenate((B@Y@B@X@B,B@X@B@Y@B));extent+=3*d
    M=F(delta-w,o)@B@F(delta-w,o)
    a,b=(M@np.array([1,-1j])).T
    alpha=(a+1j*b)*np.exp(1j*o)/2;beta=(a-1j*b)*np.exp(-1j*o)/2
    z=beta/alpha
    assert np.ptp(abs(z)**2)<1e-11
    return z, float(np.ptp(abs(z)**2))
def bits(i,r):return tuple((i>>j)&1 for j in range(r))
def stats(r,lo,hi,u,v,precision=0):
    mid=lo+(hi-lo)*Fraction(u,u+v)
    Z=np.array([modes(r,w,precision)[0] for w in (lo,mid,hi)])
    diag=np.prod(1-abs(Z)**2,axis=0)
    # Unique off-diagonal entry in the first surviving total-pair sector.
    x=diag*Z[0]**v*Z[2]**u*np.conj(Z[1])**(u+v)
    ij=list(combinations(range(2**r),2));diff=np.array([abs(x[i]-x[j]) for i,j in ij]); k=int(np.argmin(diff))
    return dict(r=r,ratio=[u,v],omega=list(map(str,(lo,mid,hi))),lower=float(diff[k]),median=float(np.median(diff)),
                max=float(max(diff)),pair=[bits(j,r) for j in ij[k]],pair_i=list(ij[k]),
                occupation_spread=max(modes(r,w,precision)[1] for w in (lo,mid,hi)))
def main(path):
    sys.path.insert(0,str(Path(path).resolve()/'archive/05-nonconformal/code'))
    from check_nonconformal import direct
    ranges=[(Fraction(l,4),Fraction(l+s,4)) for l in range(13,97) for s in range(2,33,2) if l+s<=120]
    ratios=[(1,1),(1,2),(2,1)]
    raw=[];summary=[]
    for r in (2,3,4,5):
        for u,v in ratios:
            cases=[stats(r,lo,hi,u,v) for lo,hi in ranges]
            raw+=cases
            best=max(cases,key=lambda z:z['lower'])
            lo,mid,hi=map(Fraction,best['omega'])
            rr=stats(r,lo,hi,u,v,precision=1)
            assert abs(rr['lower']-best['lower'])<=1e-13+2e-5*best['lower']
            best['repeat_lower']=rr['lower']
            # Extra check against an integrator of the whole original ODE, no pulse recursion.
            # Only r<=4 for wall-time, and only the worst pair of the equispaced winner.
            if u==v==1 and r<=4:
                Z=[]
                for w in (lo,mid,hi):
                    z=[]
                    for j in best['pair_i']:
                        a,b=direct(bits(j,r),1/6,m,float(np.sqrt(float(w)**2-m*m)),eps,0,1)
                        z.append(b/a)
                    Z.append(z)
                Z=np.asarray(Z);orig=np.array([[modes(r,w,1)[0][j] for j in best['pair_i']] for w in (lo,mid,hi)])
                err=float(max(abs((orig-Z).ravel())))
                assert err<1e-8,(r,err,orig,Z)
                y=np.prod(1-abs(Z)**2,axis=0)*Z[0]*Z[2]*np.conj(Z[1])**2
                best['independent_lower']=float(abs(y[0]-y[1]));best['independent_z_error']=err
            summary.append(best);print(best,flush=True)
    lo,_,hi=map(Fraction,next(x['omega'] for x in summary if x['r']==4 and x['ratio']==[1,1]))
    held=stats(5,lo,hi,1,1,1)
    print('r4 to r5 transfer:',held,flush=True)
    with open('resultados.json','w') as f:json.dump(dict(range_count=len(ranges),winners=summary,holdout=held,raw=raw),f,separators=(',',':'))
if __name__=='__main__':main(sys.argv[1])
