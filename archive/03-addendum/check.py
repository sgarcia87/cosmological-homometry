import numpy as np, math, json, itertools
from pathlib import Path
from phase import family
P=Path(__file__).parent
# D1 is the trace distance contribution from the sector with one total pair.
def D1(zA,zB):
    p=np.abs(zA)**2
    return float(2*np.prod(1-p)*np.sqrt(np.prod(p))*abs(np.sin(np.angle(zA[0]*np.conj(zA[1])*np.conj(zB[0])*zB[1])/2)))
def sector_distance(zA,zB,nmax=50):
    # Direct block vectors, without constructing full Fock density matrices.
    a=np.sqrt(np.prod(1-abs(zA)**2)); b=np.sqrt(np.prod(1-abs(zB)**2)); D=0.; weights=0.
    for n in range(nmax+1):
        i=np.arange(n+1); u=a*zA[0]**i*zA[1]**(n-i); v=b*zB[0]**i*zB[1]**(n-i)
        pa=np.vdot(u,u).real; pb=np.vdot(v,v).real
        # stable formula via exterior products, since trace norm of uu*-vv* = sqrt((pa-pb)^2+4||u wedge v||^2)
        wedge=np.triu(u[:,None]*v[None,:]-v[:,None]*u[None,:],1)
        D+=.5*np.hypot(pa-pb,2*np.linalg.norm(wedge)); weights+=(pa+pb)/2
    return float(D),float(np.sum(np.maximum(abs(zA)**2,abs(zB)**2)**(nmax//2+1)))
rng=np.random.default_rng(20261201); errors=[]; e2=[]
for i in range(1000):
    q=rng.uniform(0,.8,2); a=np.sqrt(q)*np.exp(1j*rng.uniform(-np.pi,np.pi,2)); b=np.sqrt(q)*np.exp(1j*rng.uniform(-np.pi,np.pi,2))
    u=np.sqrt(np.prod(1-q))*a; v=np.sqrt(np.prod(1-q))*b
    D=.5*np.sum(abs(np.linalg.eigvalsh(np.outer(u,u.conj())-np.outer(v,v.conj()))))
    errors.append(abs(D-D1(a,b)))
    # independent general overlap identity, two arbitrary states
    za,zb=rng.uniform(0,.95,2)*np.exp(1j*rng.uniform(-np.pi,np.pi,2)); aa=1/np.sqrt(1-abs(za)**2); ab=1/np.sqrt(1-abs(zb)**2); ba=aa*za; bb=ab*zb
    F=(1-abs(za)**2)*(1-abs(zb)**2)/abs(1-za.conjugate()*zb)**2
    e2.append(abs(F-1/(1+abs(aa*bb-ab*ba)**2)))
rows=[]; ks=np.linspace(.2,30,80)
for r in range(1,7):
    zs=[]; max_occ_err=0
    for k in ks:
        a,b,_=family(r,k); z=b/a
        # bit zero is the lowest digit, index 1 in the iterative concatenation.
        zs.append(z[[0,1]]); max_occ_err=max(max_occ_err,float(np.ptp(abs(b)**2)))
    zs=np.array(zs)
    best=max(((D1(zs[[i,j],0],zs[[i,j],1]),i,j) for i in range(len(ks)) for j in range(i+1,len(ks))),key=lambda x:x[0]); d,i,j=best
    a,b=zs[[i,j],0],zs[[i,j],1]; exact,tail=sector_distance(a,b)
    # common global phase control: all invariant sectors identical
    ctrl,_=sector_distance(a,a*np.exp(.73j))
    assert d>0 and exact+1e-14>=d and ctrl<1e-14
    rows.append(dict(r=r,k1=float(ks[i]),k2=float(ks[j]),D1=d,D_shared_phase=exact,tail_bound=tail,D_control=ctrl,occup_error=max_occ_err,relative_phase_difference=float(np.angle(a[0]*np.conj(a[1])*np.conj(b[0])*b[1]))))
    print(rows[-1],flush=True)
out=dict(random_formula_tests=1000,max_D1_error=max(errors),max_general_fidelity_error=max(e2),grid_points_per_level=len(ks),rows=rows)
(P/'results.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
