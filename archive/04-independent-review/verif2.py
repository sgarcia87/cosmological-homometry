import numpy as np, itertools as it, math
exec(open('verif.py').read().split('# 1) contraste')[0])
# 3b) ¿la razón |beta_p|/sinh q llega a 1 o la supera?
d,w=geom(6); worst=-1
for k in np.geomspace(1e-4,1,30):
    o=math.hypot(m,k); q=m*m*eps*w*I/(2*o); bp=abs(pulse0(o,w)[1,0]); worst=max(worst,bp/math.sinh(q)-1)
print(f'3b) max(|beta_p|/sinh q) - 1 = {worst:.3e}')
# 5) fórmula de fidelidad vs solapamiento en Fock truncado
def tmsv(z,nmax=400): n=np.arange(nmax); return math.sqrt(1-abs(z)**2)*z**n
rng=np.random.default_rng(1); err=0
for _ in range(200):
    rho=rng.uniform(0,.9); p1,p2=rng.uniform(-np.pi,np.pi,2)
    zA,zB=rho*np.exp(1j*p1),rho*np.exp(1j*p2); N=rho**2/(1-rho**2)
    F=abs(np.vdot(tmsv(zA),tmsv(zB)))**2; F2=1/(1+4*N*(N+1)*math.sin((p1-p2)/2)**2)
    err=max(err,abs(F-F2))
print(f'5) fidelidad: fórmula cerrada vs Fock truncado, error máx {err:.2e}')
# 6) control NO homométrico con el mismo desplazamiento: dígito bajo {0,1,3} -> {0,1,2}
#    (3^(r-1) pulsos movidos una distancia d, igual que en la pareja del bit b0)
def wordC(hi): 
    return sorted(sum(x*5**j for j,x in enumerate(xs)) for xs in it.product([0,1,2],*[([0,1,3] if b==0 else [0,2,3]) for b in hi]))
from collections import Counter
def F_pure(MA,MB):
    zA=MA[1,0]/MA[0,0]; zB=MB[1,0]/MB[0,0]
    return (1-abs(zA)**2)*(1-abs(zB)**2)/abs(1-np.conj(zA)*zB)**2
C=math.log(1/.19)
print('6) r | homom.(A vs B): mín copias en malla | control no homom.(A vs C): mín copias | ¿C homométrica a A?')
for r in range(1,6):
    d,w=geom(r); hi=(0,)*(r-1); sA=word((0,)+hi); sB=word((1,)+hi); sC=wordC(hi)
    hom=Counter(x-y for x in sC for y in sC)==Counter(x-y for x in sA for y in sA)
    best=[0,0]
    for k in np.linspace(0.05,40,160):
        o=math.hypot(m,k); M0=pulse0(o,w); MA,MB,MC=(M_word(s,o,d,w,M0) for s in (sA,sB,sC))
        best[0]=max(best[0],-math.log(F_pure(MA,MB))); best[1]=max(best[1],-math.log(F_pure(MA,MC)))
    print(f'   {r} | {math.ceil(C/best[0]):>12d} | {math.ceil(C/best[1]):>12d} | {hom}')
