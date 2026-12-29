"""Rebuild the measurement table and exercise every reported decision offline."""

from pathlib import Path
import hashlib
import io, csv
import numpy as np
from scipy.ndimage import maximum_filter1d
from optical import dates, predictions
from obtain import C_KMS
from calibrate import assess, inject
from jet import survey, GAMMA
from transfer import measured, table
from profiles import NIGHTS, broad, outer, profiles, overlap, mismatch, packet
from checks import split, helium, packets, fixed_features

ROOT = Path(__file__).resolve().parent


def ledger(a):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        "mjd branch search transition z height sigma_kms coverage rival score pass".split()
    )
    for t in dates(a):
        p, r = survey(a, t)

        def add(name, line, j, q):
            z, score, h, s, f, rival, ok = q
            w = [z, h, s, f, rival, score]
            writer.writerow(
                [t, ["low", "high"][j], name, line, *[f"{x:.7f}" for x in w], int(ok)]
            )

        for line, rows in r.items():
            for j, q in enumerate(rows):
                add("initial", line, j, q)
        if t >= 58000:
            h, b = measured(a, t, True)
            ir = outer(a, t)
            for j in range(2):
                add("wide", "Ha", j, h[j])
                add("local", ["Pb", "Pa"][j], j, b[j])
                add("independent", "Pb" if j == 0 and p[0] > -0.084 else "Pa", j, ir[j])
    return out.getvalue()


def diagnostics(a):
    for wide in [False, True]:
        active = []
        for t in dates(a):
            if t < 58000:
                continue
            p, r = survey(a, t)
            h, ir = measured(a, t, wide)
            if not all(i[-1] for i in h):
                continue
            if wide:
                ir = outer(a, t)
            if not all(i[-1] for i in ir):
                continue
            x = np.array([i[0] for i in h])
            y = np.array([i[0] for i in ir])
            fixed = x - x.mean() + GAMMA - 1
            rms = lambda z: np.sqrt(np.mean(((y - z) * C_KMS) ** 2))
            active.append([rms(x), rms(fixed), rms(p)])
        print(
            "Night-weighted c dz RMS, visible / fixed / smooth",
            np.sqrt(np.mean(np.square(active), axis=0)).round(),
        )
    for line in ["Hb", "He", "Pg"]:
        trials = 0
        matches = 0
        for t in dates(a):
            if t < 58000:
                continue
            p, r = survey(a, t)
            for x, q in zip(r["Ha"], r[line]):
                if not x[-1]:
                    continue
                trials += 1
                matches += bool(q[-1] and abs(x[0] - q[0]) * C_KMS / (1 + x[0]) < 1200)
        print("Ancillary", line, matches, "of", trials, "original H-alpha flags")


def check():
    path = ROOT / "spectra.npz"
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "e6f575fa349d7d107ccbaF81fb477047e2cbfa046dddacc05acf35fae0c536d3".lower()
    )
    with np.load(path) as src:
        a = dict(src)
    assert len(a) == 132 and len(dates(a)) == 22
    optical = {k: v for k, v in a.items() if int(k[:5]) >= 58000 and "NIR" not in k}
    assert predictions(optical) == (ROOT / "optical.csv").read_text()
    assert ledger(a) == (ROOT / "lines.csv").read_text()
    assert len({v[0] for k, v in a.items() if k.endswith("_meta")}) == 66
    print("All 66 spectra, optical predictions, ledger verified")
    assess(a)
    np.testing.assert_array_equal(
        inject(a), [[234, 146, 15], [221, 147, 18], [185, 130, 32], [169, 114, 36]]
    )
    groups, x, y, cost, rank, n = table(a, False)
    assert groups == [58279, 58288, 58312] and (rank, n) == (1, 6)
    np.testing.assert_allclose(cost, [2.557, 17.227, 16.843], atol=0.003)
    assert table(a, True)[0] == [58251]
    diagnostics(a)
    ar = broad(a)
    sel = ar[ar[:, 1] == 1]
    assert list(sel[:, 0]) == [58251, 58289, 58290, 58312, 58313]
    agree = np.all(
        (abs(sel[:, 2:4] - sel[:, 4:6]) * C_KMS / (1 + sel[:, 2:4])) <= 1200, axis=1
    )
    assert list(sel[agree, 0]) == NIGHTS
    step = sel[1:3, -2:].mean(axis=0) - sel[0, -2:]
    print("wide steps", step.round())
    np.testing.assert_allclose(step, [3401, 2909], atol=1)
    packs, stats = profiles(a)
    changes = np.array([g[1:].mean(axis=0) - g[0] for g in stats.values()])
    assert 3172 < changes.min() < 3176 and 3417 < changes.max() < 3422
    np.testing.assert_allclose(
        stats["normal", False], [[-1968, -1972], [1263, 1137], [1516, 1372]], atol=1
    )
    variants = []
    for wide in (False, True):
        p = (
            packs
            if not wide
            else [[packet(a, t, j, True) for j in range(4)] for t in NIGHTS]
        )
        D, opt = overlap(p)
        D, nir = overlap(p, 1)
        cross = nir[np.arange(3), 0, opt[:, 0].argmax(axis=1)]
        print("IR intersections at optical centers", cross.round(3))
        assert cross.min() > 0.72
        if not wide:
            np.testing.assert_allclose(cross, [0.934, 0.800, 0.761], atol=0.002)
        variants.append(np.stack([opt, nir]))
        for arr in [opt, nir]:
            stress = maximum_filter1d(arr.max(axis=1), 17, axis=1).min(axis=0).max()
            print("Best fixed minimum under mixed stress", round(stress, 4))
            assert stress < 0.16
    upper = np.max(variants, axis=(0, 3))
    # Let the rival choose every window, profile treatment, and ±225 km/s
    # independently by night, then choose one overall center per arm.
    bound = maximum_filter1d(upper, 19, axis=2).min(axis=1).max(axis=1)
    print("fixed overlap upper envelope on measured grid", bound.round(4))
    np.testing.assert_allclose(bound, [0.1602, 0.112], atol=0.001)
    mismatch(packs)
    assert np.ptp(fixed_features(a), axis=0).max() < 100
    split(a)
    centers, m = packets(a)
    np.testing.assert_allclose(
        centers / C_KMS, [-0.032616, -0.024121, -0.018107], atol=0.00002
    )
    h = helium(a)
    assert (
        h.shape == (19, 11)
        and np.isfinite(h[:, 2]).sum() == 17
        and np.nanmin(h[:, 4]) > 0.12
    )
    print(
        "PASS | 22 nights, 3 original blocks, 1 local survivor, 3 retrospective cross-line matches. Launch speed unresolved."
    )


if __name__ == "__main__":
    check()
