"""Cross-check first-sector contrast against the whole averaged state up to N=8."""
import json,itertools,sys
from fractions import Fraction
import numpy as np
from test import modes
def analyze(r,ww,u,v,Nmax):
    Z=np.array([modes(r,w,1)[0] for w in ww]).T
    # Theory gives exactly equal magnitudes; enforce their numerical equality
    # so floating noise on the diagonal cannot be counted as a true signal.
    q=np.mean(abs(Z)**2,axis=0); Z=np.sqrt(q)*np.exp(1j*np.angle(Z))
    D=np.prod(np.sqrt(1-q))
    ii,jj=np.array(list(itertools.combinations(range(len(Z)),2))).T
    dist=np.zeros(len(ii));base=None
    for N in range(Nmax+1):
        ind=np.array([(a,b,N-a-b) for a in range(N+1) for b in range(N+1-a)])
        fs=ind[:,1]*u+ind[:,2]*(u+v)
        A=D*np.prod(Z[:,None,:]**ind[None,:,:],axis=-1)
        for f in set(fs):
            vA=A[:,fs==f];k=vA.shape[1]
            if k<2:continue
            a,b=np.array(list(itertools.combinations(range(k),2))).T
            wedge=vA[ii[:,None],a]*vA[jj[:,None],b]-vA[ii[:,None],b]*vA[jj[:,None],a]
            dist+=np.sqrt(np.sum(abs(wedge)**2,axis=1))
        if N==u+v:base=dist.copy()
    # Coefficient bound: each triple of occupancies at N has probability <= max(q)^N.
    qm=float(max(q)); k=Nmax+1; tail=((k+1)*(k+2)/2*qm**k)/(1-qm*(k+3)/(k+1))
    return {'min_first':float(min(base)),'min_truncated':float(min(dist)),'max_gain':float(max(dist/base)),
            'q_max_numerical':qm,'tail_bound_at_numerical_q':float(tail)}
if __name__=='__main__':
    d=json.load(open('resultados.json'))
    rows=[]
    for a in d['winners']+[d['holdout']]:
        ww=list(map(Fraction,a['omega']));r=a['r'];u,v=a['ratio']
        z=analyze(r,ww,u,v,8)
        assert abs(z['min_first']-a['lower'])<1e-20+abs(a['lower'])*3e-4,(a,z)
        rows.append({'r':r,'ratio':[u,v],'omega':a['omega'],**z})
    with open('bloques.json','w') as f:json.dump(rows,f,indent=2)
    for x in rows:print(x)
