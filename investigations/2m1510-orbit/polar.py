"""Conditional polar-orbit examples, using only the public offline ledgers."""
import numpy as np
from scipy.integrate import solve_ivp

import sky
from orbit import INC, PE, T0, fit


def sky_penalty(x, epochs, north, east, allccd=False, floor=.15, inner=False):
    """Profile each simulated wobble over sky rotations and the five plate terms."""
    t, a, y, s = sky.design(x, floor, allccd)
    if inner:
        ph = 2*np.pi*(t-sky.EPOCH)/PE
        a = np.column_stack([a] + [a[:, :2]*f(k*ph[:, None])
                                   for f in (np.cos, np.sin) for k in (1, 2)])
    q = np.linalg.qr(a/s[:, None])[0]

    def project(z):
        z = z/s
        return z - z@q@q.T

    idx = np.searchsorted(epochs, t)
    u, v = north[idx].T, east[idx].T
    b = project(y)
    g = project(u*a[:, 0]+v*a[:, 1])
    h = project(-v*a[:, 0]+u*a[:, 1])
    angle = np.arange(512)[:, None]*2*np.pi/512
    c, d = np.cos(angle), np.sin(angle)
    return (c*c*np.sum(g*g, 1) + d*d*np.sum(h*h, 1) + 2*c*d*np.sum(g*h, 1)
            - 2*(c*(g@b)+d*(h@b))).min(0)


def check(t, y, s, count=16, tol=1e-11, turns=3):
    """Integrate circular scenarios, then an eccentric example and a massless check."""
    period, tp, e, angle, _, _ = fit(t, y, s, p=PE, anchor=True, rate=-343)[0]
    n = 2*np.pi/period
    w = np.deg2rad(angle)
    los = np.array([np.sin(INC)*np.sin(w), np.sin(INC)*np.cos(w), np.cos(INC)])
    east = np.array([np.cos(w), -np.sin(w), 0])
    north = np.cross(los, east)
    # x is the inner eccentricity vector. Outer motion is in the yz plane.
    # Eccentric example starts at signed mean anomaly -36 degrees, periapse +y.
    ratio = 1300/period
    mean = np.r_[np.tile(np.arange(count)*2*np.pi/count, 2), np.pi/5, 0]
    sign = np.r_[np.repeat([1, -1], count), -1, 1]
    z = np.zeros(len(mean))
    eo = z.copy()
    eo[-2] = .6
    # Lubow et al. (2024), eq. 5, with the averaged eccentric tide correction.
    mu = (np.deg2rad(343/3600) * ratio**2 * (1-eo**2)**1.5
          / (2.25*n*365.25*np.sqrt(1-e**2)))
    mu[-1] = 0
    q = mu/(1-mu)  # outer mass / binary mass
    a = (ratio**2*(1+q))**(1/3)
    pericenter = a*(1-eo)
    threshold = 2.8*.85*((1+q)*(1+eo)/np.sqrt(1-eo))**.4
    assert np.all(pericenter > threshold)
    assert abs(los[0]) > .9995  # outer normals are +/-x, hence nearly face on
    E = mean.copy()
    for _ in range(8):
        E -= (E-eo*np.sin(E)-mean)/(1-eo*np.cos(E))
    b = np.sqrt(1-eo**2)
    v = sign*a/ratio/(1-eo*np.cos(E))
    initial = np.column_stack([1-e+z, z, z, z, z+np.sqrt((1+e)/(1-e)), z, z,
                               a*(np.cos(E)-eo), a*b*np.sin(E), z, -v*np.sin(E), v*b*np.cos(E)])

    # Newtonian Jacobi coordinates: inner relative position and companion
    # relative to the midpoint of two equal masses. Use a_in = n_in = 1.
    def force(state):
        r, v, R, V = np.moveaxis(state, -2, 0)

        def gravity(u):
            return u / (u*u).sum(-1, keepdims=True)**1.5

        left, right = gravity(R-r/2), gravity(R+r/2)
        return np.stack([v, -gravity(r)+q[:, None]*(left-right),
                         V, -(1+q[:, None])*(left+right)/2], axis=-2)

    def derivative(_, y):
        return force(y.reshape(-1, 4, 3)).ravel()

    with np.load("sky.npz") as packed:
        x = packed["AB"]
    cycles = np.array([0, 31, 66, 100, 101, 102])
    epochs = T0 + cycles*PE
    dates = np.unique(np.r_[epochs, t, x[:, 0], np.arange(0, turns*1300, 10)+tp])
    times = dates.copy()
    i = np.searchsorted(dates, x[:, 0])
    times[i] -= (dates[i]-43144.5003725)*1.550519768e-8 + 6.55e-5/86400  # TCB -> TDB
    states = np.empty((len(times), len(q), 4, 3))
    for direction in (1, -1):
        k = np.flatnonzero(direction*(times-tp) >= 0)[::direction]
        u = (times[k]-tp)*n
        run = solve_ivp(derivative, (0, u[-1]), initial.ravel(), method="DOP853",
                        t_eval=u, rtol=tol, atol=tol*.05)
        assert run.success
        states[k] = run.y.T.reshape(len(k), -1, 4, 3)
    radial = np.linalg.norm(states[:, :, 2], axis=2)
    assert np.all(radial.min(0) > .95*pericenter) and np.all(radial.max(0) < 1.05*a*(1+eo))

    # One short RK4 step at each epoch. Change time origin and Kepler scale
    # so the actual projected separation minima agree with cycles 0 and 100.
    def shift(state, step):
        h = step[:, :, None, None]
        assert np.max(abs(h)) < .05
        a1 = force(state)
        a2 = force(state+h*a1/2)
        a3 = force(state+h*a2/2)
        a4 = force(state+h*a3)
        return state + h*(a1+2*a2+2*a3+a4)/6

    mid = states[np.searchsorted(dates, epochs)]
    dt = np.zeros(mid.shape[:2])
    for _ in range(5):
        m = shift(mid, dt)
        r, v = m[:, :, 0], m[:, :, 1]
        rp = r - (r@los)[:, :, None]*los
        vp = v - (v@los)[:, :, None]*los
        dt -= (rp*vp).sum(-1)/(vp*vp).sum(-1)
    assert np.all(r@los < 0) and abs((rp*vp).sum(-1)).max() < 1e-10
    scale = n + (dt[3]-dt[0])/(100*PE)
    oc = 1440*(dt-dt[0]-(scale-n)*(epochs[:, None]-T0))/scale
    index = np.searchsorted(dates, np.r_[t, x[:, 0]])
    state = shift(states[index], dt[0]+(scale-n)*(times[index, None]-T0))
    length = (sky.M_AB*1.2668653e8*(86400/scale)**2)**(1/3)  # km
    r, v, R, _ = np.moveaxis(state, 2, 0)
    orbit = -R[len(t):]*(mu*length*sky.PLX/149597870.7)[:, None]
    semester = np.floor((x[:, 0]-56890)/182.625)

    def cost(data=x, **kwargs):
        return sky_penalty(data, x[:, 0], orbit@north, orbit@east, **kwargs)

    nominal = cost()
    stress = np.min([nominal, cost(allccd=True), cost(floor=.4), cost(inner=True)]
                    + [cost(x[semester != k]) for k in np.unique(semester)], axis=0)

    r, v = r[:len(t)], v[:len(t)]
    h = np.cross(r, v)
    ecc = np.cross(v, h)-r/np.linalg.norm(r, axis=2, keepdims=True)
    pole = h/np.linalg.norm(h, axis=2, keepdims=True)
    node = np.cross(los, pole)
    omega = np.arctan2((ecc*np.cross(pole, node)).sum(-1), (ecc*node).sum(-1))
    slope = np.polyfit((t-tp)/365.25, np.rad2deg(np.unwrap(omega, axis=0))*3600, 1)[0]
    speeds = (v@los)*length*scale/86400
    scores = np.sum(((abs(speeds)-y[:, None])/s[:, None])**2, axis=0)
    rates = [fit(t, v, s, p=PE, anchor=True, rate=None, sign=True)[0][-1] for v in speeds.T]
    values = np.column_stack([ratio*2*np.pi/scale, q*sky.M_AB, pericenter, threshold, slope,
                              rates, scores, nominal, stress, oc[1]])
    print("Polar examples: period, mass, pericenter, stability scale, osculating and fitted",
          "rates, UVES score, Gaia penalties, cycle 31 residual (min)")
    print("Circular min/max, eccentric, massless",
          np.round([values[:-2].min(0), values[:-2].max(0), *values[-2:]], 4))
    assert np.max(abs(values[:-1, 0]-1300)) < .05
    assert np.all(abs(values[:, 6]-3.37) < .05)
    assert abs(slope[-1]) < .01 and abs(oc[1, -1]) < .01
    assert abs(slope[:-2]+343).max() < 8 and abs(oc[1, :-2]).max() < .5
    np.testing.assert_allclose([nominal[:-2].min(), stress[:-2].min(), nominal[-2]],
                               [43.37, 20.00, 1.58], rtol=0, atol=.02)
    np.testing.assert_allclose([slope[-2], rates[-2], oc[1, -2]],
                               [-344.14, -412.48, -7.53], rtol=0, atol=.03)
    # Timing offsets, minutes, for TESS cycles 31, 66, 101, 102.
    return oc[[1, 2, 4, 5]].T
