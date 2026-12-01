import numpy as np, itertools as it, math
exec(open('verif2.py').read().split('# 3b)')[0])
def wordC(hi):
    return sorted(sum(x*5**j for j,x in enumerate(xs)) for xs in it.product([0,1,2],*[([0,1,3] if b==0 else [0,2,3]) for b in hi]))
C=math.log(1/.19)
print('r | control no homométrico: copias con medida óptima | copias solo contando partículas (cota Bhattacharyya)')
for r in range(1,5):
    d,w=geom(r); hi=(0,)*(r-1); sA=word((0,)+hi); sC=wordC(hi)
    bo=bc=0
    for k in np.linspace(0.05,40,160):
        o=math.hypot(m,k); M0=pulse0(o,w); MA,MC=M_word(sA,o,d,w,M0),M_word(sC,o,d,w,M0)
        zA=MA[1,0]/MA[0,0]; zC=MC[1,0]/MC[0,0]
        F=(1-abs(zA)**2)*(1-abs(zC)**2)/abs(1-np.conj(zA)*zC)**2
        ra,rc=abs(zA),abs(zC); BC=math.sqrt((1-ra**2)*(1-rc**2))/(1-ra*rc)   # geométricas: p_n=(1-rho^2)rho^(2n)
        bo=max(bo,-math.log(F)); bc=max(bc,-2*math.log(BC)) if BC<1 else bc
    print(f'{r} | {math.ceil(C/bo):>14d} | {math.ceil(C/bc) if bc>0 else "inf":>16}')
