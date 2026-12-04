"""Reproduce the phase toy and exact translation-ensemble controls. No gravity dynamics."""
from fractions import Fraction as F
import json
import numpy as np


def moments(x):
    n = len(x)
    mean = sum(x)/n
    corr = [sum(x[i]*x[(i+d)%n] for i in range(n))/n for d in range(n)]
    e = [(x[(i+1)%n]-x[i])**2/2+x[i]**2/4 for i in range(n)]
    em = sum(e)/n
    noise = [sum((e[i]-em)*(e[(i+d)%n]-em) for i in range(n))/n for d in range(n)]
    return mean, corr, sum(v**3 for v in x)/n, em, noise, e


def original():
    n = 256
    k = np.fft.fftfreq(n)*n
    power = np.exp(-(k/18)**2)+0.25*np.exp(-((np.abs(k)-40)/8)**2)
    power[0] = 0
    th = np.random.default_rng(20261204).uniform(0, 2*np.pi, n)
    j = np.arange(n)
    delta = 2.2*np.sin(2*np.pi*j/n)**2+1.3*(j/n)**3*2*np.pi
    def field(t):
        t = t.copy()
        t[0] = t[n//2] = 0
        for i in range(1, n//2):
            t[-i] = -t[i]
        return np.fft.ifft(np.sqrt(power)*np.exp(1j*t)).real*n
    a, b = field(th), field(th+delta)
    # Direct spatial sums (independent of the original FFT autocorrelation).
    am, bm = moments(a), moments(b)
    np.testing.assert_allclose(am[1], bm[1], rtol=0, atol=1e-12)
    np.testing.assert_allclose(am[3], bm[3], rtol=0, atol=1e-12)
    assert abs(am[2]-bm[2]) > 1
    assert abs(am[4][0]-bm[4][0]) > 16
    v = [float(am[4][0]), float(bm[4][0])]
    np.testing.assert_allclose(v, [189.8259967835071,172.87129216341754], rtol=0, atol=1e-10)
    return dict(mean_energy=[float(am[3]),float(bm[3])], energy_variance=v,
                local_energy_rms=float(np.sqrt(np.mean((np.array(am[5])-bm[5])**2))),
                third_moment=[float(am[2]),float(bm[2])])


def exact():
    # Linear convolution of [1,2,3] with [1,1,-2] or its reversal.
    a = list(map(F,[1,3,3,-1,-6,0,0,0]))
    b = list(map(F,[-2,-3,-3,5,3,0,0,0]))
    ma, mb, mc = moments(a), moments(b), moments([-v for v in a])
    assert ma[:2] == mb[:2] == mc[:2]
    assert ma[3] == mb[3] == mc[3] == F(55,8)
    assert ma[2] == -mc[2] != 0 and ma[2] != mb[2]
    assert ma[4][0] == F(5031,64) and mb[4][0] == F(7359,64)
    assert ma[4:] == mc[4:]  # all energy observations, not just variance
    return dict(autocorrelation=list(map(str,ma[1])),
                third_moment=list(map(str,[ma[2],mb[2],mc[2]])),
                mean_energy=str(ma[3]),
                energy_variance=list(map(str,[ma[4][0],mb[4][0],mc[4][0]])))


if __name__ == '__main__':
    print(json.dumps({'phase_toy':original(),'exact_controls':exact()},indent=2))
