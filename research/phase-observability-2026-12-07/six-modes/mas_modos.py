import argparse,itertools,json,math
from fractions import Fraction as Q
import numpy as np
from test import modes

GRID=[Q(13,4)+i for i in range(9)]
TRIO=(0,4,8)
@__import__('functools').lru_cache(None)
def comps(n,m):
    if m==1:return [(n,)]
    return [(k,*r) for k in range(n+1) for r in comps(n-k,m-1)]
def sector(Z,ids,N,i,j):
    k=len(ids);ind=np.array(comps(N,k))
    momentum=ind@np.array(ids,int)
    A=np.prod(Z[:,None,:]**ind[None,:,:],axis=-1)
    D=np.zeros(len(i)); blocks=0
    for m in set(momentum):
        X=A[:,momentum==m]
        if X.shape[1]<2: continue
        blocks+=1
        a,b=np.array(list(itertools.combinations(range(X.shape[1]),2))).T
        W=X[i[:,None],a]*X[j[:,None],b]-X[i[:,None],b]*X[j[:,None],a]
        D+=np.sqrt(np.sum(abs(W)**2,axis=1))
    return D,blocks
def evaluate(Zall,ids,Nmax=2,keep=True):
    Z=np.asarray(Zall[:,ids])
    q=np.mean(abs(Z)**2,axis=0)
    # Force the theoretical occupation equality; tiny numerical diagonal
    # differences are not evidence of discrimination.
    Z=np.sqrt(q)*np.exp(1j*np.angle(Z))
    D0=float(np.prod(1-q))
    u,v=np.array(list(itertools.combinations(range(len(Z)),2))).T
    D=np.zeros(len(u)); nn=[]
    for N in range(2,Nmax+1):
        a,b=sector(Z,ids,N,u,v);D+=D0*a;nn.append(b)
        if N==2: first=D.copy()
    j=int(np.argmin(D)); qmax=float(max(q)); h=len(ids); n=Nmax+1
    # Sum upper bound from coefficients of (1-qmax t)^(-h).
    tail=math.comb(n+h-1,h-1)*qmax**n/(1-qmax*(n+h)/(n+1))
    o=dict(ids=list(ids),omega=[str(GRID[k]) for k in ids],worst=float(D[j]),
           median=float(np.median(D)),near_pair=[int(u[j]),int(v[j])],
           first_worst=float(np.min(first)),sum_mean_pairs=float(sum(q/(1-q))),
           multielement_blocks_by_sector=nn,uncomputed_tail_bound_at_numerical_q=tail)
    if keep:o['pair_values']=list(map(float,D))
    return o
def catalog(r,precision=0):
    return np.array([modes(r,w,precision)[0] for w in GRID]).T
def main():
    train=catalog(4);hold=catalog(5);ref=catalog(5,1)
    registry=[]; choices=[]
    for h in range(3,7):
        plans=[TRIO] if h==3 else [tuple(sorted(set(TRIO)|set(c)))
             for c in itertools.combinations([1,2,3,5,6,7],h-3)]
        scores=[evaluate(train,plan,2,False) for plan in plans]
        best=max(scores,key=lambda x:x['worst'])
        registry+=scores; choices.append((best['ids'],best['worst']))
    out=[]
    for ids,tr in choices:
        rr=evaluate(hold,ids,5);ch=evaluate(ref,ids,5)
        assert abs(rr['worst']-ch['worst'])<1e-20+3e-4*ch['worst']
        assert np.allclose(rr['pair_values'],ch['pair_values'],rtol=3e-4,atol=1e-20)
        X=dict(train_first=tr,**{k:v for k,v in rr.items() if k!='pair_values'},
               repeat_high_precision_worst=ch['worst'])
        out.append(X);print(X,flush=True)
    # Controls with same six-mode budget, selected without phases.
    fixed=(0,1,2,4,6,8); z=evaluate(ref,fixed,5,False)
    print('control fijo:',z)
    print('repeticiones hypot independientes, dos veces la terna:',2*out[0]['worst'])
    with open('resultados.json','w') as f:json.dump(dict(training=registry,holdout=out,control=z),f,indent=2)
if __name__=='__main__':main()

