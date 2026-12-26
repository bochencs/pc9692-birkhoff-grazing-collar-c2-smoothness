"""Compare exact chord variations with equations (14) and (17), for one Fourier mode.

The perturbation is k(x)=c+delta*cos(n*x) and xi=h*n. Normalize every
quadratic form by the integral of cos(n*x)^2. Use a local arc at c != 1.
These numerical tests of coefficients cannot verify the regularity theorem.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss

np.seterr(divide='raise', invalid='raise', over='raise')
phase = np.arange(24) * (np.pi / 12)
v, weights = leggauss(32)
v = (1+v)/2
weights /= 2
tau, dtau = leggauss(240)
turn = 2*np.pi


def bump(t):
    value = np.zeros_like(t)
    inside = abs(t)<1
    value[inside] = np.exp(-1/(1-t[inside]**2))
    return value


norm = dtau @ bump(tau)


def compare(c, xi, eta):
    angle = c*(turn+eta*tau)/xi
    angular_weight = c*eta*dtau/xi
    profile = -xi*bump(tau)/(angle**2 * norm)
    cost = c*angular_weight @ (np.sin(angle*xi/(2*c))**2*profile**2)
    lam = angle*xi/c
    cosine = 2*(1-np.cos(lam))/lam**2
    sine = np.sin(lam)/lam
    predicted = angular_weight @ (angle**2/c * (-1+2*sine-cosine)*profile)
    assert abs(angular_weight @ (angle**2/c*profile)+eta)<1e-12
    t = ((turn+1.02*eta*tau)/xi)[:, None]
    time_weight = dtau * (1.02*eta/xi)
    shifted = phase+xi*t
    carrier = np.cos(phase)
    transmitted = np.cos(shifted)

    def height(a):
        return -xi*bump((xi*a/c-turn)/eta)/(a*a*norm)

    def edge(h, delta):
        tangent = c*t[:, :, None]*v + delta*(np.sin(
            phase[None, :, None]+xi*t[:, :, None]*v)-np.sin(phase)[None,:,None])/xi
        direction = (np.exp(1j*h*tangent)*weights).sum(axis=2)
        a = 2*np.angle(direction)/h
        b = 2*(c*t+delta*(np.sin(shifted)-np.sin(phase))/xi)-a
        length = h*t*abs(direction)
        factor = np.sin(h*a/2)*np.sin(h*b/2)/length**2
        pair = height(a)*carrier + height(b)*transmitted
        simple = (a*a+b*b)/c
        return 2*time_weight @ np.mean(factor * pair * simple, axis=1), (
            2*time_weight @ np.mean(factor * pair**2, axis=1))

    _, base = edge(1/64, 0)
    computed_cost = c*angular_weight @ profile**2-base
    assert abs(computed_cost - cost) < 2e-11
    errors = []
    for h in [1/32, 1/128, 1/512]:
        delta = 1.e-5*eta
        def derivative(d):
            return (edge(h, d)[0]-edge(h, -d)[0])/(2*d)
        actual = (4*derivative(delta/2)-derivative(delta))/3+eta
        errors.append(abs(actual-predicted))
    print(f'{c:.2f} {xi:.2f} {eta:.3f}  {cost/eta**3:.7g}   {predicted/eta:.8f}   '
          + ' '.join(f'{e:.2e}' for e in errors))
    assert errors[2] < errors[0]/120 + 3.e-8
    assert errors[-1] < 3.e-5
    return cost/eta**3, predicted/eta


print('c    xi   eta     cost/eta^3    mixed/eta    abs error at h=1/32, 1/128, 1/512')
for curvature, frequency in [(1., 1.), (.71, 1.75), (1.37, 1.25)]:
    cases = [compare(curvature, frequency, width) for width in [.8, .4, .2, .1, .05]]
    assert abs(cases[-1][1]-1)<.0001
    assert abs(cases[-1][0]/cases[-2][0]-1)<.005

