# Revisión independiente (no importa código del autor). Imagen de interacción con origen global.
import numpy as np, itertools as it, math
from scipy.integrate import solve_ivp, quad
m,eps=3.0,1.0
h=lambda x: np.where(np.abs(x)<1, np.exp(1-1/np.maximum(1-x*x,1e-300)), 0.0)
I=quad(lambda x: math.exp(1-1/(1-x*x)),-1,1,epsabs=1e-14)[0]
def pulse0(o,w,prof=h,tol=1e-12):
    # matriz de interacción de un pulso centrado en 0: (A,B)' = (U/2o)[[-i,-i e^{2ioη}],[i e^{-2ioη},i]](A,B)
    def rhs(t,y):
        U=m*m*eps*prof(np.array(t/w))
        Y=y.reshape(2,2)
        G=(U/(2*o))*np.array([[-1j,-1j*np.exp(2j*o*t)],[1j*np.exp(-2j*o*t),1j]])
        return (G@Y).ravel()
    return solve_ivp(rhs,[-w,w],np.eye(2,dtype=complex).ravel(),rtol=tol,atol=tol*1e-2,method='DOP853',max_step=w/20).y[:,-1].reshape(2,2)
def at(M0,c,o):
    P=np.diag([np.exp(1j*o*c),np.exp(-1j*o*c)]); return P@M0@np.conj(P)   # traslación = conjugación diagonal
def word(bits): 
    return sorted(sum(x*5**j for j,x in enumerate(xs)) for xs in it.product(*[([0,1,3] if b==0 else [0,2,3]) for b in bits]))
def geom(r):
    L=3*(5**r-1)/4; d=1/(L+2); return d,d/4
def M_word(s,o,d,w,M0):
    M=np.eye(2,dtype=complex)
    for p in s: M=at(M0,(p+1)*d,o)@M
    return M
# 1) contraste: traslación por conjugación == integración directa de la palabra completa
def direct(s,o,d,w,prof=h):
    cs=(np.array(s)+1)*d
    def rhs(t,y):
        U=m*m*eps*prof((t-cs)/w).sum(); Y=y.reshape(2,2)
        G=(U/(2*o))*np.array([[-1j,-1j*np.exp(2j*o*t)],[1j*np.exp(-2j*o*t),1j]])
        return (G@Y).ravel()
    return solve_ivp(rhs,[0,1],np.eye(2,dtype=complex).ravel(),rtol=1e-12,atol=1e-14,method='DOP853',max_step=w/10).y[:,-1].reshape(2,2)
r=2; d,w=geom(r); o=math.hypot(m,2.7)
M0=pulse0(o,w); s=word([1,0])
print('1) conjugación vs ODE directa, r=2:', np.abs(M_word(s,o,d,w,M0)-direct(s,o,d,w)).max())
# 2) identidad de transferencia: alfa y |beta| iguales en las 2^r palabras, también con pulso ASIMÉTRICO
asym=lambda x: h(x)*(1+0.8*x)            # perfil no simétrico, positivo
for prof,name in ((h,'simétrico'),(asym,'asimétrico')):
    worst=0
    for r in (1,2,3,4):
        d,w=geom(r)
        for k in (0.05,1.0,2.7,9.0,40.0):
            o=math.hypot(m,k); M0=pulse0(o,w,prof)
            Ms=[M_word(word(b),o,d,w,M0) for b in it.product([0,1],repeat=r)]
            a=np.array([X[0,0] for X in Ms]); b=np.array([X[1,0] for X in Ms])
            worst=max(worst,np.ptp(a.real)+np.ptp(a.imag),np.ptp(abs(b)**2))
    print(f'2) alfa y N iguales en todas las palabras (pulso {name}), r<=4: desviación máx {worst:.2e}')
# 3) lema de norma de un pulso: |beta_p| <= sinh q, q = m^2 eps w I/(2 omega)
rat=0
for r in (1,3,6):
    d,w=geom(r)
    for k in np.geomspace(1e-3,300,25):
        o=math.hypot(m,k); q=m*m*eps*w*I/(2*o); bp=abs(pulse0(o,w)[1,0]); rat=max(rat,bp/math.sinh(q))
print(f'3) max |beta_p|/sinh(q) = {rat:.6f}  (debe ser <=1)')
# 4) cota uniforme |beta_A-beta_B| <= D_r y (N+1)|dbeta|^2 <= B_r, con k en [1e-3, 300] (incluye omega≈m)
for r in range(1,6):
    d,w=geom(r); Q=m*eps*3**r*w*I/2; D=3**(r-1)*m*m*eps*w*I*d*math.exp(Q); B=math.cosh(Q)**2*D*D
    wd=0; wb=0; kw=None
    for k in np.r_[np.geomspace(1e-3,300,60), np.linspace(0.2,30,40)]:
        o=math.hypot(m,k); M0=pulse0(o,w)
        rest=list(it.product([0,1],repeat=r-1))
        for hi in rest:
            A=M_word(word((0,)+hi),o,d,w,M0); Bm=M_word(word((1,)+hi),o,d,w,M0)
            db=abs(A[1,0]-Bm[1,0]); N=abs(A[1,0])**2
            if db>wd: wd,kw=db,k
            wb=max(wb,(N+1)*db*db)
    print(f'4) r={r}: max|dbeta|={wd:.3e} (k={kw:.3g}) <= D_r={D:.3e}: {wd<=D}  ratio={wd/D:.3f};  max(N+1)|dbeta|^2/B_r={wb/B:.3f}')
