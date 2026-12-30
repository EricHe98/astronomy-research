"""Fetch the public ARAS spectra and retain the inventory for selection accounting."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import time, requests, re, io
import numpy as np
from astropy.io import fits

C = Path(__file__).resolve().parents[2] / "data/cache/ch-cyg"
ARAS = "https://aras-database.github.io/database/"


def fetch(name, url, check):
    C.mkdir(parents=True, exist_ok=True)
    p = C / name
    if not p.exists():
        for i in range(4):
            try:
                r = requests.get(url, timeout=55)
                r.raise_for_status()
                if check not in r.content[:2000]:
                    raise ValueError("format " + str(name))
                p.write_bytes(r.content)
                break
            except Exception:
                if i == 3:
                    raise
                time.sleep(3 + 5 * i)
    return p


def inventory(star):
    page = fetch(star + ".html", ARAS + star + ".html", b"ARAS")
    for section in page.read_text(encoding="utf8").split("</tr>"):
        m = re.search(r'href="(spectra/[^"]+\.fit)"', section)
        if m:
            rec = re.findall(r"<td>(.*?)</td>", section, re.S)
            yield (
                float(rec[2]),
                rec[3],
                rec[4],
                int(rec[5]),
                int(rec[7]),
                int(rec[8]),
                m[1],
            )


def sample(star):
    allrows = list(inventory(star))
    return sorted(r for r in allrows if r[3] >= 10000 and r[4] < 6300 and r[5] > 6900)


def download(row):
    path = row[-1]
    return fetch(path.split("/")[-1], ARAS + path, b"SIMPLE")


def get(star):
    rows = sample(star)
    print(star, len(rows), len(set(r[-1] for r in rows)), flush=True)
    with ThreadPoolExecutor(4) as pool:
        return list(pool.map(download, rows))


def kitt_peak():
    """Read Hinkle et al. (2009) Table 1, including their printed O-C for a sign check."""
    from pypdf import PdfReader

    p = fetch("0811.0631.pdf", "https://arxiv.org/pdf/0811.0631", b"%PDF")
    book = PdfReader(p)
    out = []
    for page in book.pages[33:37]:
        for ln in page.extract_text().replace("−", "-").replace(",", "").splitlines():
            if re.match(r"^\d{5}\.\d", ln):
                out.append(ln.split()[:3])
    assert len(out) == 106
    (C / "infrared.csv").write_text(
        "hjd,rv,oc\n" + "".join(",".join(line) + "\n" for line in out), encoding="utf8"
    )
