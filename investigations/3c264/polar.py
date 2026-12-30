from measure import *

COEFF = np.array([1.3314, 1.3607, 1.3094])


def polar(intensities, roll):
    f = COEFF * intensities
    a, b, c = f
    st = (2 * a - b - c + 1j * np.sqrt(3) * (b - c)) / f.sum(axis=0)
    return st * np.exp(2j * np.deg2rad(roll - 38.2)) * 1.000216861312415


def fluxes(s, x0=0.42, r=0.1625, pa=PA, mode="local", offset=0):
    x = grid((x0 - 0.18, x0 + 0.18))
    y = grid((-0.25, 0.25))
    X, Y = np.meshgrid(x, y)
    m = np.hypot(X - x0, Y - offset) < r - 1e-9

    def proj(a):
        z = cut([a], x, y, pa, "raw" if mode == "raw" else "opposite")
        if mode != "opposite":
            bg = z[(np.abs(y) > 0.176) & (np.abs(y) < 0.234)].mean(0)
            z = z - bg
        return z[m].sum() * 25.0e-6

    return np.array([proj(a) for a in s])
