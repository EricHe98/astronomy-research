from calibrate import *
from orbit import *
from physical import constrained


def experiment(name="early"):
    d = read(name)
    print("eligible", len(d), d.mjd.min(), d.mjd.max(), d.gate.value_counts().to_dict())
    f = Fit(d)
    results = f.search()
    seen = []
    for sol in results:
        c, p, b, q = sol
        if any(abs(q[0] - v) < 0.05 for v in seen):
            continue
        print("mode", round(c, 2), q.round(4))
        seen.append(q[0])
        if len(seen) > 5:
            break
    sol = results[0]
    print("hubble residuals", np.round((relative(HST[:, 0], sol) - en(HST)), 1))
    print("unseen prediction", relative([52264.54], sol))
    for mass in [0.40, 0.443, 0.50, 0.53, 0.6, 0.8]:
        try:
            r = constrained(f, sol, mass)
            print(
                "wd",
                mass,
                "cost",
                round(r[0], 2),
                r[-1][[0, 4, 5, 6, 7]].round(3),
                "prediction",
                relative([52264.54], r).round(2),
            )
        except Exception as e:
            print(e)
    return f, sol


if __name__ == "__main__":
    experiment()
