from tracks import *
from calibrate import unpack
from spectra import V, phase, P, TC
from science import VARIANTS


def evaluate(inst):
    with np.load(inst.lower() + ".npz") as d:
        m, p = unpack(d, "base")
        u = signal(m[:, 0])
        h = d["primary"]
        print(inst, d["length"], flush=True)
        va = np.array(
            [[peak(V, row) if np.max(row) > 0 else np.nan for row in a] for a in h]
        )
        print(
            np.c_[m[:, 0] - 2450000, phase(m[:, 0]), m[:, 1], m[:, 3:5], va.T].round(3)
        )
        for name in VARIANTS:
            _, q = unpack(d, name)
            print(name, fit(q, u).round(5), flush=True)
        opt = fit(p, u)
        for a in p:
            print("arm", fit([a], u).round(5))
        year = m[:, 0] > (2457000 if inst == "APOGEE" else 2460676)
        for mask in [~year, year]:
            print("era", mask.sum(), fit(p, u, mask).round(5))
        for k in [20, 27.0, -opt[0], opt[0]]:
            print("fixed", k, fit(p, u, speed=np.array([k])))
        jack = np.array([fit(p, u, np.arange(len(m)) != i) for i in range(len(m))])
        print(
            "jack",
            jack.min(axis=0),
            jack.max(axis=0),
            jack.std(axis=0) * np.sqrt(len(m) - 1),
        )
        return opt
