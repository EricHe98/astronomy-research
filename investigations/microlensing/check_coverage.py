"""Offline consistency and counting checks for the 18 December 2026 coverage snapshot."""
from collections import Counter
import json
from pathlib import Path

OUT = Path(__file__).resolve().parent / "evidence"


def read(name):
    return json.loads((OUT/name).read_text(encoding="utf-8"))


def main():
    events = read("coverage.json")["events"]
    images = read("wfi_headers.json")
    external = read("external_epochs.json")["observations"]
    if len({e["name"] for e in events}) != 21 or Counter(e["role"] for e in events) != {
            "sample":20, "control":1}:
        raise ValueError("Sample changed")
    expected = {(e["name"], f["fileSetName"]) for e in events for f in e["frames"]}
    if len(expected) != len(images) or expected != {(r["event"],r["dataset"]) for r in images}:
        raise ValueError("Incomplete header set")
    counts = Counter(r["event"] for r in images)
    if counts != {"MOA-2011-BLG-040":80,"MOA-2011-BLG-274":74,"OGLE-2012-BLG-0456":29}:
        raise ValueError("Unexpected coverage")
    if len({r["dataset"] for r in images}) != 177:
        raise ValueError("Unexpected distinct detector file count")
    for r in images:
        x, y = r["x"], r["y"]
        if (min(x,y,4087-x,4087-y) != r["edge_pix"] or r["edge_pix"] < 85 or
                r["truncated"] or r["hga_move"] or r["engineering"] != "OK"):
            raise ValueError(r["dataset"])
    for target, n in counts.items():
        if not any(o["proposal_id"] == "17776" and o["dataRights"] == "PUBLIC" and
                   o["filters"] == "F814W" for o in external[target]):
            raise ValueError("Missing Hubble F814W observation")
        print(target,n,"Roman matches plus public Hubble F814W coverage")


if __name__ == "__main__":
    main()
