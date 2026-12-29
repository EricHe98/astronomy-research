"""Hold out the added Gaia epochs. All coefficients for those predictions come from the EDR3 interval or literature."""

import numpy as np
from orbit import (
    CUT,
    H23,
    K26,
    MJ,
    assess,
    designs,
    fit,
    load,
    plate,
    predict,
    remove,
    unit,
    visits,
)
from dynamics import orbit_fit, integrate, star, elements


def contrast(d, y, bc, err):
    x = plate(d)
    j = d.mjd.to_numpy() < CUT
    b, c = bc.T
    pred = np.column_stack([y, y - b, y - c, y - b - c])
    coef = fit(x[j], pred[j])
    a = pred[~j] - x[~j] @ coef
    e = remove(x, pred)
    return np.sqrt(np.mean(a * a, axis=0)), (e**2).sum(axis=0) / err**2


def from_images(d, model=K26, drop=False):
    p, r = orbit_fit(model=model, drop=drop)
    w = integrate(p, d.mjd.to_numpy())
    m, b, c = p[12:15] * [1, MJ, MJ]
    # Two Jacobi contributions with interaction terms in the positions.
    u = unit(d)
    z = -p[15] * c / (m + c) * np.sum(u * w[:, 3:5, 0], axis=1)
    s = p[15] * np.sum(u * star(p, w)[:, :2, 0], axis=1)
    return np.column_stack((s - z, z)), p, r


def show(d, err=0.1):
    j = d.mjd < CUT
    assert min(j.sum(), (~j).sum()) >= 5
    print("earlier", j.sum(), "later", (~j).sum())
    for name, m in [("Kral", K26), ("Hinkley", H23)]:
        predicted = designs(d, m)
        # Coefficients for no orbit, B, c, both
        y = d.al.to_numpy()
        print(
            name,
            "early standard deviations",
            np.round(
                np.std(
                    remove(
                        plate(d)[j], np.column_stack([y, y - predicted.sum(axis=1)])[j]
                    ),
                    axis=0,
                ),
                4,
            ),
        )
        late, scores = contrast(d, y, predicted, err)
        print("late RMS", late.round(4), "fixed chi", scores.round(2))
        assert np.allclose(late, np.mean(predict(d, y, m) ** 2, axis=0) ** 0.5)
        print("c fixed vs free B", assess(d, y, err, m).round(3))
        print("scales", fit(np.c_[plate(d), predicted], y)[-2:])
        for drop in ([False, True] if name == "Kral" else [False]):
            vec, p, r = from_images(d, m, drop)
            print(
                "images",
                drop,
                "image cost",
                round(r.fun @ r.fun, 2),
                "late + chi",
                [x.round(3) for x in contrast(d, y, vec, err)],
                "scales",
                fit(np.c_[plate(d), vec], y)[-2:],
            )


if __name__ == "__main__":
    show(visits(load("star")))
