"""Integer-domain relation audit; the ten-mode example is synthetic."""
import math,json
import numpy as np
from sympy import Matrix,ZZ
from sympy.matrices.normalforms import smith_normal_form
from mas_modos import comps
def rel(ids,N):
    blocks={}
    for v in comps(N,len(ids)):blocks.setdefault(sum(x*y for x,y in zip(ids,v)),[]).append(v)
    return [tuple(x-y for x,y in zip(v,b[0])) for b in blocks.values() for v in b[1:]]
def audit(ids,cut):
    L=[list(r) for n in range(2,cut+1) for r in rel(ids,n)]
    S=smith_normal_form(Matrix(L),domain=ZZ)
    inv=[int(abs(S[i,i])) for i in range(min(S.shape)) if S[i,i]]
    return {'rank':len(inv),'target_rank':len(ids)-2,'invariant_factors':inv,
        'index_if_full_rank':math.prod(inv) if len(inv)==len(ids)-2 else None}
def main():
    out={};d=json.load(open('resultados.json'))
    for h in d['holdout']:
        ids=h['ids']
        out[str(ids)]={N:audit(ids,N) for N in [2,3,4]}
    ids=[0,8,13,18,21,25,27,36,41,42]
    L=rel(ids,2); L3=rel(ids,3)
    assert all(r[5]%2==0 for r in L)
    assert any(r[5]%2 for r in L3)
    one=audit(ids,2);two=audit(ids,3)
    assert one['rank']==two['rank']==8 and one['index_if_full_rank']==2 and two['index_if_full_rank']==1
    out['synthetic_phase_flip_at_25']={2:one,3:two}
    json.dump(out,open('reticulos.json','w'),indent=2)
    for k,v in out.items():print(k,v)
if __name__=='__main__':main()
