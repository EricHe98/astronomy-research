import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

T0 = 60205.75
T1 = 60563.67
TW = 60869.12
TH = 60894.62


def fieldpath(t):
    a, b = np.deg2rad([344.41275, -29.62224])
    axes = np.array(
        [
            [-np.sin(a), np.cos(a), 0],
            [-np.cos(a) * np.sin(b), -np.sin(a) * np.sin(b), np.cos(b)],
        ]
    )
    earth = get_body_barycentric(
        "earth", Time([T0, t], format="mjd", scale="tdb")
    ).xyz.value
    return -np.array([0.32895, -0.16467]) * (t - T0) / 365.25 + 0.12981 * axes @ (
        earth[:, 1] - earth[:, 0]
    )


def predictions(t):
    orig = np.array([-9.588, 8.415])
    velocity = np.array([-0.012, 0.110]) / (357.7 / 365.25)
    dt = (t - T0) / 365.25
    circular = np.array([-0.006, 0.077]) * dt
    return {
        "fast": orig + velocity * dt,
        "circular": orig + circular,
        "reverse": orig - circular,
        "stationary": orig,
        "radial": orig * (1 + dt * np.linalg.norm(velocity) / np.linalg.norm(orig)),
        "background": orig + fieldpath(t),
    }
