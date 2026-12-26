"""Stage 2. Compute discovery templates without access to validation data."""

import json
import sys
import threading
import zipfile

CUTS = threading.BoundedSemaphore(4)
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from calibrate import manifest, plan
from identify import matched
from light import fetch
from orbits import P, digest
from pulse import Curve, decide, scan


def lookup(o, tic, part, record=None):
    curves = {}
    errors = {int(s): v for s, v in record["failed"].items()} if record else {}
    pinned = {i["sector"]: i for i in record["inputs"]} if record else {}
    for sec in sorted({s for s, k, a in o["events"] if a == part}):
        if sec in errors:
            continue
        preferred = pinned[sec]["kind"] if record else None
        try:
            try:
                if not tic or preferred in ("short", "cut"):
                    raise OSError("use other product")
                t, y, dt, meta = fetch(tic, sec, preferred)
                if len(t) <= 10 and not record:
                    raise ValueError("too few usable cadences in published product")
            except (OSError, AssertionError, KeyError, ValueError, StopIteration, TypeError):
                from cutouts import cutout

                if preferred in ("spoc", "qlp"):
                    raise
                with CUTS:
                    t, y, dt, meta = cutout(o, tic, sec)
            if record and meta != pinned[sec]:
                raise RuntimeError(f"changed science data {tic} S{sec}")
            # A sector containing both partitions is split before the baseline and noise fits.
            events = [(k, a) for s, k, a in o["events"] if s == sec]
            if len(set(a for k, a in events)) > 1:
                k = np.rint((t - o["tc"]) / o["period"]).astype(int)
                take = np.isin(k, [n for n, a in events if a == part])
                t, y = t[take], y[take]
            if len(t) > 10:
                curves[sec] = Curve(t, y, dt, meta)
            else:
                errors[sec] = "no valid cadences"
        except (
            OSError,
            AssertionError,
            KeyError,
            ValueError,
            StopIteration,
            TypeError,
            zipfile.BadZipFile,
        ) as err:
            errors[sec] = type(err).__name__ + " " + str(err)[:100]
    if record and set(pinned) != set(curves):
        raise RuntimeError(f"could not replay {tic} {errors}")
    return curves, errors


def fit(o, tic, sep, part, forecast=None):
    data, fail = lookup(o, tic, part)
    f = scan(o, data, part, forecast) if data else None
    return dict(
        id=o["id"], tic=tic, sep=sep, inputs=[q.meta for q in data.values()], failed=fail, fit=f
    )


def rows(group):
    table = pd.read_csv(manifest(group))
    return table[(table.group == group) & (table.status == "split")].source_id.tolist()


def frozen(sid, group):
    return P / f"locked_{group}" / f"{sid}.json"


def save(path, value):
    text = json.dumps(value, default=lambda v: v.item(), allow_nan=False)
    tmp = path.with_suffix(".part")
    tmp.write_text(text)
    tmp.replace(path)


def solve(group, mode, nworker=6):
    # Late sectors get a fixed-aperture fallback. No template can change after locking.
    if mode not in ("ready", "fill", "rescue", "complete", "final", "validate", "validate_final"):
        raise ValueError(mode)
    roster = plan(group)
    assert (P / "trials.json").exists()
    assert all(
        x["joint"]["passed"] for x in json.loads((P / "benchmark.json").read_text()).values()
    )
    pairs = matched(group)
    ids = rows(group)
    work = P / f"{group}_V"
    work.mkdir(exist_ok=True)
    (P / f"{group}_D").mkdir(exist_ok=True)
    (P / f"locked_{group}").mkdir(exist_ok=True)

    def one(sid):
        path = frozen(sid, group)
        result = work / f"{sid}.json"
        o = roster[str(sid)]
        tic, sep = pairs.get(sid, (0, None))
        if mode in ("ready", "fill", "rescue", "complete", "final"):
            if path.exists():
                assert json.loads(path.read_text())["tic"] == tic
                return
            src = P / f"{group}_D" / f"{sid}.json"
            d = json.loads(src.read_text()) if src.exists() else None
            if mode == "rescue" and (
                d is None
                or not d["failed"]
                or any(
                    int(s) >= 105 and int(s) != 1751 and not (P / f"lc{sid}_{s}.fits").exists()
                    for s in d["failed"]
                )
            ):
                return
            if d is None or d["failed"] or d["tic"] != tic:
                if mode == "ready" or (
                    mode == "fill"
                    and (
                        not d
                        or any(
                            int(s) > 104 and not (P / f"lc{sid}_{s}.fits").exists()
                            for s in d["failed"]
                        )
                    )
                ):
                    return
                d = fit(o, tic, sep, "D")
            if d["failed"] and mode != "final":
                save(P / f"{group}_D" / f"{sid}.json", d)
                return
            save(path, d)
            return
        if not path.exists() or result.exists():
            return
        d = json.loads(path.read_text())
        if not d["fit"] or d["fit"]["snr"] < 4:
            return
        assert d["tic"] == tic
        out = fit(o, tic, sep, "V", d["fit"])
        out["forecast_sha"] = digest(path)
        out["joint"] = decide(d["fit"], out["fit"])
        if out["failed"] and mode != "validate_final":
            save(P / f"{group}_D" / f"v_{sid}.retry", out)
            return
        save(result, out)

    start = time.monotonic()
    with ThreadPoolExecutor(nworker) as pool:
        for j, _ in enumerate(pool.map(one, ids)):
            if j % 1000 == 999:
                print(j + 1, "elapsed", int(time.monotonic() - start), flush=True)
    print(
        group,
        mode,
        "locked",
        len(list((P / f"locked_{group}").glob("*.json"))),
        "challenged",
        len(list(work.glob("*.json"))),
    )


if __name__ == "__main__":
    solve(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 6)
