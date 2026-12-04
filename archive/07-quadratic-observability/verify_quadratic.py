"""Exact finite controls and deterministic Gaussian-moment calculation.
Static classical ensembles, not a gravitational evolution calculation.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod
import json
import numpy as np


def exact_witness():
    vals = (-2, -1, 1, 2)
    results = []
    for weights in ((4, 4, 4, 4), (5, 2, 6, 3)):
        p = dict(zip(vals, (F(w, 16) for w in weights)))

        def expect(fun, k):
            return sum(fun(*xs)*prod(p[x] for x in xs)
                       for xs in product(vals, repeat=k))

        moments = [expect(lambda x: x**i, 1) for i in range(1, 7)]
        law_sq = {s: sum(p[x] for x in vals if x*x == s) for s in (1, 4)}
        row = dict(moments=moments, law_sq=law_sq)
        for name, rho in (
                ('local', lambda x, y: F(x*x, 4)),
                ('gradient', lambda x, y: F((x-y)**2, 2)+F(x*x, 4))):
            mu = expect(rho, 2)
            row[name] = [mu, expect(lambda x, y: (rho(x,y)-mu)**2, 2),
                         expect(lambda x,y,z: (rho(x,y)-mu)*(rho(y,z)-mu), 3),
                         expect(lambda x,y: (rho(x,y)-mu)**3, 2)]
        results.append(row)
    a,b = results
    assert a['law_sq'] == b['law_sq'] == {1:F(1,2), 4:F(1,2)}
    assert a['moments'][0] == b['moments'][0] == 0
    assert a['moments'][1::2] == b['moments'][1::2]
    assert (a['moments'][2], b['moments'][2]) == (0,F(-3,4))
    assert a['local'] == b['local'] == [F(5,8), F(9,64), 0, 0]
    assert a['gradient'] == [F(25,8), F(517,64), F(27,32), F(675,32)]
    assert b['gradient'] == [F(25,8), F(517,64), F(27,32), F(1233,64)]
    assert b['gradient'][3]-a['gradient'][3] == -F(13,4)*b['moments'][2]**2
    return dict(local_A_B=list(map(str,a['local'])),
                gradient_A=list(map(str,a['gradient'])),
                gradient_B=list(map(str,b['gradient'])),
                delta_third=str(b['gradient'][3]-a['gradient'][3]))


def mul(p,q):
    out = defaultdict(float)
    for a,v in p.items():
        for b,w in q.items():
            out[tuple(sorted(a+b))] += v*w
    return dict(out)


def rho(u,v):
    out = defaultdict(float)
    for coef,p in ((0.75,mul(u,u)), (0.5,mul(v,v)), (-1,mul(u,v))):
        for key,value in p.items():
            out[key] += coef*value
    return dict(out)


def wick(poly, cov):
    @lru_cache(None)
    def moment(key):
        if not key: return 1.0
        if len(key)%2: return 0.0
        return sum(cov[key[0],key[i]]*moment(key[1:i]+key[i+1:])
                   for i in range(1,len(key)))
    return sum(value*moment(key) for key,value in poly.items())


def profile(c, eps):
    n = len(c)
    def phi(i):
        return {(i,):1.0, (i,i):eps, ():-eps*c[0]}
    a,b = rho(phi(0),phi(1)),rho(phi(2),phi(3))
    ab = mul(a,b)
    out = []
    mu = 1.25*(c[0]+2*eps**2*c[0]**2)-(c[1]+2*eps**2*c[1]**2)
    for r in range(n):
        sites = np.array([0,1,r,(r+1)%n])
        cov = c[(sites[:,None]-sites[None,:])%n]
        assert abs(wick(a,cov)-mu)<1e-12
        out.append(wick(ab,cov)-mu**2)
    return mu,np.array(out)


def gaussian_controls():
    n = 64
    k = np.fft.fftfreq(n)*n
    P = np.exp(-(k/9)**2)+0.3*np.exp(-((np.abs(k)-20)/5)**2)
    P[0] = 0
    c = np.fft.ifft(P).real
    rows = []
    for eps in (0.05,0.075,0.1,0.15,0.2):
        T = c+2*eps**2*c*c
        mu,ng = profile(T,0)
        mus,ns = profile(c,eps)
        nk = 25/16*ng+9/16*mu**2
        assert abs(mu-mus)<1e-12
        v,w = c[0],c[1]
        d2 = 28*w**3-32*w*w*v-32*w*v*v+39*v**3
        d4 = 28*w**4-64*w*w*v*v+39*v**4
        assert abs(ns[0]-ng[0]-eps**2*d2-eps**4*d4)<1e-12
        assert d2>=3*v**3 and d4>=3*v**4
        skew = (6*eps*c[0]**2+8*eps**3*c[0]**3)/T[0]**1.5
        d = lambda x: float(np.max(np.abs(x-ng))/np.max(np.abs(ng)))
        rows.append([eps,float(mu),float(skew),d(nk),d(ns)])
    _,mu,sk,dk,ds = rows[3]
    assert abs(dk-0.9844)<0.0001 and abs(ds-0.1711)<0.0001
    assert abs(sk-0.5005)<0.0001
    e = np.array(rows)
    slopes = [float(np.polyfit(np.log(e[:,0]),np.log(e[:,i]),1)[0]) for i in (2,4)]
    return dict(columns=['eps','mean_energy','skew_S','noise_K_over_G','noise_S_over_G'],
                rows=rows, slopes_skew_and_noise=slopes)


def canonical(x, edges):
    seen = set()
    y = list(x)
    for i in range(len(x)):
        if not x[i] or i in seen: continue
        todo = [i]
        seen.add(i)
        sign = 1 if x[i]>0 else -1
        while todo:
            j = todo.pop()
            y[j] *= sign
            for u,v in edges:
                k = v if u==j else u if v==j else None
                if k is not None and x[k] and k not in seen:
                    seen.add(k)
                    todo.append(k)
    return tuple(y)


def graph_controls():
    count = 0
    for n in range(1,5):
        possible = list(combinations(range(n),2))
        for flags in product((False,True),repeat=len(possible)):
            edges = [e for e,b in zip(possible,flags) if b]
            fibres,reverse = {},{}
            for x in product(range(-2,3),repeat=n):
                obs = tuple(v*v for v in x)+tuple(x[i]*x[j] for i,j in edges)
                rep = canonical(x,edges)
                assert fibres.setdefault(obs,rep)==rep
                assert reverse.setdefault(rep,obs)==obs
                count += 1
    return count


if __name__ == '__main__':
    print(json.dumps(dict(exact=exact_witness(),gaussian=gaussian_controls(),
                          graph_field_checks=graph_controls()),indent=2))
