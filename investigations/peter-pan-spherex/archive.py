"""Fetch SPHEREx PSF photometry and WISE light curves for the sample.

Usage: ``python archive.py CACHE_DIR [--workers N] [--only spherex|wise]``

The program reads ``data/sample.csv`` beside this file and writes
``data/spherex.csv.gz`` and ``data/wise.csv.gz``. Everything it downloads
stays under ``CACHE_DIR``, so an interrupted run resumes where it stopped
instead of starting again. Importing this module downloads nothing.

SPHEREx photometry comes from HTTP byte-range reads of the full Level 2
files at IRSA, never from cutouts or cubes. A file is about 68 MB, but one
target needs only a small stamp from IMAGE and VARIANCE, the compressed
FLAGS rows covering that stamp, and a few headers. Reading the original
pixels keeps the exact ``MJD-AVG`` and the dichroic ``OBSID`` with every
measurement, and the ``OBSID`` is what pairs the two detectors that saw a
star at the same instant. Gaia DR4 supplies the target position, its
proper motion, and the neighbouring stars that share the stamp, because
those neighbours are fitted at the same time as the target rather than
treated as noise.

The WISE side is deliberately raw. AllWISE multi-epoch and NEOWISE-R
single-exposure rows come back from IRSA TAP in chunks of 25 targets, and
the table keeps every row within the query circle, with its separation
from the sample position. Quality cuts belong to the analysis, so this
module doesn't make them and doesn't invent ``ph_qual`` or ``qual_frame``
values that AllWISE never reported.

Only IRSA serves the Level 2 files here. The exploratory work also tried
the NASA S3 mirror, which doesn't answer multi-range requests, so each
stamp became whole detector rows fetched one request at a time. That
fallback would need a second stamp layout and a second connection budget
for the same pixels, and it isn't worth carrying.

Cache names for Gaia cones, SIA inventories, and per-file extractions
match the exploratory cache, so an existing cache directory can be passed
straight in. That compatibility has one consequence worth knowing about.
An extraction is keyed by file URL and target ids, and a cone is keyed by
target id, so changed sample positions or scenes need a fresh cache.
Cached extractions that contain an ``error:`` status aren't trusted,
whether this program wrote them or the exploratory scripts did.
"""

import argparse
import gzip
import hashlib
import io
import json
import os
import re
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates, spline_filter

HERE = Path(__file__).resolve().parent
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_SIA = "https://irsa.ipac.caltech.edu/SIA"
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"

# Pixels carrying any of these FLAGS bits never enter a fit. Named from
# the MSKN cards in a Level 2 FLAGS header, the bits are TRANSIENT,
# SUR_ERROR, NONFUNC, DICHROIC, MISSING_DATA, HOT, COLD, PHANMISS,
# NONLINEAR, PERSIST, OUTLIER, CROSSTALK, GHOST, GHOST_FPA, GHOST_EXT,
# STREAK, BLOOM, SNOWBALL, and HALO. Bit 29 has no MSKN card in the R7
# files sampled, and it stays masked because the exploratory mask had it.
# FULLSAMPLE (12) is excluded in new extractions. The deposited legacy
# photometry pre-dates this change. OVERFLOW (1) and SOURCE (21) alone
# do not reject a pixel. SOURCE marks pixels
# mapped to a known source, so masking it would remove the stars.
MASK_BITS = (0, 2, 6, 7, 9, 10, 11, 12, 14, 15, 17, 19, 20, 22, 23, 24, 25, 26, 27, 28, 29)
MASK = sum(1 << bit for bit in MASK_BITS)

DETECTOR_PIXELS = 2040
SPHEREX_COLUMNS = (
    "url det mjd obsid l1 l2 id wl bw x y core_flags npix fraction nsrc status "
    "flux error flux_alone flux_broad neigh_flux neigh20_flux neigh_close rms sky"
).split()
WISE_COLUMNS = (
    "id survey mjd ra dec sep w1mpro w1sigmpro w2mpro w2sigmpro "
    "ph_qual cc_flags qual_frame qi_fact"
).split()


def flag_mask(flags):
    """True where a FLAGS value carries any bit the fit rejects."""
    return (np.asarray(flags, dtype=np.int64) & MASK) != 0


def mjd_to_year(mjd):
    """Decimal year of an MJD, on the exploratory 2016.0 anchor."""
    return 2016.0 + (mjd - 57388.5) / 365.25


def propagate(ra, dec, pmra, pmdec, epoch, mjd):
    """Move a Gaia position to ``mjd`` with its proper motion.

    Proper motions are Gaia's mas/yr, with ``pmra`` already carrying the
    cos(dec) factor, and ``epoch`` is the reference epoch in decimal
    years. A missing or non-finite proper motion counts as zero, which is
    what a target Gaia didn't identify needs. Parallax isn't applied.
    The exploratory code didn't apply it either, and at SPHEREx pixel
    scales it moves these cluster stars by far less than a pixel.
    """
    dt = mjd_to_year(mjd) - epoch
    pmra = pmra if pmra is not None and np.isfinite(pmra) else 0.0
    pmdec = pmdec if pmdec is not None and np.isfinite(pmdec) else 0.0
    return (
        ra + pmra * dt / 3.6e6 / np.cos(np.deg2rad(dec)),
        dec + pmdec * dt / 3.6e6,
    )


def merge_spans(spans):
    """Merge overlapping or contiguous byte spans.

    Spans are ``(start, end)`` pairs with ``end`` exclusive. The result
    pairs each merged span with the indices of the spans it absorbed, so
    a caller that fetches the merged bytes can slice the originals back
    out in their original order.
    """
    spans = [(int(a), int(b)) for a, b in spans]
    merged, members = [], []
    for i in sorted(range(len(spans)), key=lambda i: spans[i]):
        a, b = spans[i]
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            members[-1].append(i)
        else:
            merged.append((a, b))
            members.append([i])
    return merged, members


def parse_header(data, pos=0):
    """Parse one FITS header starting at ``pos`` in ``data``.

    Returns the header and its padded length in bytes, since that length
    is what locates the data unit or the next header in the file.
    """
    cards, p = [], pos
    while p + 80 <= len(data):
        card = data[p : p + 80].decode("ascii", "ignore")
        p += 80
        cards.append(card)
        if card.startswith("END     ") or card.rstrip() == "END":
            break
    else:
        raise ValueError("header END not found")
    return fits.Header.fromstring("".join(cards), sep=""), _padded(p - pos)


def _padded(size):
    return ((size + 2879) // 2880) * 2880


def hdu_size(hdr):
    """Unpadded data-unit size in bytes, heap included for binary tables."""
    if hdr.get("NAXIS", 0) == 0:
        return 0
    n = 1
    for i in range(1, hdr["NAXIS"] + 1):
        n *= hdr[f"NAXIS{i}"]
    if hdr.get("XTENSION", "").strip() == "BINTABLE":
        return n + hdr.get("PCOUNT", 0)
    return abs(hdr["BITPIX"]) // 8 * n * hdr.get("GCOUNT", 1)


# IRSA throttles hard once a client opens many connections at once, and
# the exploratory runs met steady 503s above roughly 16 in flight. This
# semaphore is therefore the real concurrency limit for Level 2 traffic.
# Worker threads only queue behind it, so raising --workers buys more
# fitting parallelism without asking IRSA for more connections. Twelve
# was the value that kept the full run moving; SPX_CONN overrides it.
_CONNECTIONS = threading.Semaphore(int(os.environ.get("SPX_CONN", "12")))
_SESSION = requests.Session()
_SESSION.mount(
    "https://",
    requests.adapters.HTTPAdapter(pool_connections=128, pool_maxsize=128, max_retries=3),
)


def _get(url, headers, timeout):
    """One range request, retried through IRSA's 503s and dropped sockets."""
    for attempt in range(8):
        try:
            with _CONNECTIONS:
                reply = _SESSION.get(url, headers=headers, timeout=timeout)
            if reply.status_code < 500:
                return reply
        except requests.RequestException:
            if attempt == 7:
                raise
        if attempt < 7:
            time.sleep(2 + 2 * attempt)
    return reply


def ranges(url, spans):
    """Fetch byte spans of one file, returning bytes in the order asked.

    Spans are ``(start, end)`` with ``end`` exclusive. Contiguous spans
    merge before anything is requested, because stamps for clustered
    targets overlap and FLAGS tiles often touch. Replies are checked
    against the lengths requested, so a server that ignores the Range
    header fails loudly instead of handing back a whole file to slice.
    """
    spans = [(int(a), int(b)) for a, b in spans]
    if not spans:
        return []
    merged, members = merge_spans(spans)
    if len(merged) < len(spans):
        out = [None] * len(spans)
        for (a, _), blob, covered in zip(merged, ranges(url, merged), members):
            for i in covered:
                out[i] = blob[spans[i][0] - a : spans[i][1] - a]
        return out
    if len(spans) == 1:
        a, b = spans[0]
        reply = _get(url, {"Range": f"bytes={a}-{b - 1}"}, 120)
        reply.raise_for_status()
        if len(reply.content) != b - a:
            raise RuntimeError(f"range {a}-{b} returned {len(reply.content)} bytes: {url}")
        return [reply.content]
    # IRSA also caps how long a request header may be, and a grouped file
    # easily wants several hundred spans. Long Range headers earned 400s
    # during the exploratory run, so requests carry at most 60 spans each.
    # The chunks run concurrently, still behind the connection semaphore.
    if len(spans) > 60:
        chunks = [spans[i : i + 60] for i in range(0, len(spans), 60)]
        with ThreadPoolExecutor(min(16, len(chunks))) as pool:
            parts = list(pool.map(lambda chunk: ranges(url, chunk), chunks))
        return [blob for part in parts for blob in part]
    spec = ",".join(f"{a}-{b - 1}" for a, b in spans)
    reply = _get(url, {"Range": f"bytes={spec}"}, 180)
    reply.raise_for_status()
    content_type = reply.headers.get("Content-Type", "")
    if "multipart" not in content_type:
        raise RuntimeError(f"expected multipart, got {content_type} {len(reply.content)}")
    boundary = content_type.split("boundary=")[-1].strip().encode()
    out = {}
    for part in reply.content.split(b"--" + boundary):
        match = re.search(rb"Content-Range: bytes (\d+)-(\d+)/", part)
        if not match:
            continue
        body = part.split(b"\r\n\r\n", 1)[1]
        if body.endswith(b"\r\n"):
            body = body[:-2]
        out[(int(match.group(1)), int(match.group(2)) + 1)] = body
    if set(out) != set(spans) or any(len(out[a, b]) != b - a for a, b in spans):
        raise RuntimeError(f"multipart reply didn't match the spans requested: {url}")
    return [out[span] for span in spans]


# The FLAGS header begins here in the usual R7 layout, right after the
# primary header, a 23040-byte IMAGE header, and the IMAGE data. Asking
# for it alongside the start of the file makes the common case one
# request. The offsets the headers themselves imply still decide where
# everything is, and a file laid out differently gets a second request.
_FLAGS_GUESS = (16672320, 16692480)
_VARIANCE_HEADER = 11520


def _fetch_header(url, pos, blocks=8):
    """One header at a known offset, widening the window if it won't fit.

    This doesn't go through :func:`ranges`, because a header window may
    run past the end of the file. WCS-WAVE sits close enough to the end
    that IRSA clamps the reply, and a short reply still holds the whole
    header. Data spans keep their exact-length check.
    """
    while True:
        reply = _get(url, {"Range": f"bytes={pos}-{pos + 2880 * blocks - 1}"}, 120)
        reply.raise_for_status()
        if not 0 < len(reply.content) <= 2880 * blocks:
            raise RuntimeError(f"header at {pos} returned {len(reply.content)} bytes: {url}")
        try:
            return parse_header(reply.content)
        except ValueError:
            if blocks >= 64 or len(reply.content) < 2880 * blocks:
                raise
            blocks *= 2


def layout(url):
    """Locate IMAGE, FLAGS, and VARIANCE in a Level 2 file.

    Each extension maps to ``(header, data start, data size)``. The
    VARIANCE header isn't parsed yet, because fetching it here would cost
    every file another round trip. Its length was 11520 bytes in every
    R7 file sampled, so :func:`extract_file` reads that header along with
    the stamps and refuses the file if the assumption doesn't hold.
    """
    head, guessed = ranges(url, [(0, 2880 * 12), _FLAGS_GUESS])
    _, primary = parse_header(head, 0)
    try:
        image, image_header = parse_header(head, primary)
    except ValueError:
        image, image_header = _fetch_header(url, primary, blocks=16)
    pos = primary + image_header
    ext = {"IMAGE": (image, pos, hdu_size(image))}
    flags_pos = pos + _padded(hdu_size(image))
    flags = None
    if _FLAGS_GUESS[0] <= flags_pos < _FLAGS_GUESS[1] - 2880:
        try:
            flags, flags_header = parse_header(guessed, flags_pos - _FLAGS_GUESS[0])
        except ValueError:
            flags = None
    if flags is None or flags.get("EXTNAME", "").strip() != "FLAGS":
        flags, flags_header = _fetch_header(url, flags_pos)
    if flags.get("EXTNAME", "").strip() != "FLAGS":
        raise RuntimeError(f"expected FLAGS at {flags_pos}, got {flags.get('EXTNAME')}: {url}")
    ext["FLAGS"] = (flags, flags_pos + flags_header, hdu_size(flags))
    variance_pos = flags_pos + flags_header + _padded(hdu_size(flags))
    ext["_variance_pos"] = variance_pos
    ext["VARIANCE"] = (None, variance_pos + _VARIANCE_HEADER, DETECTOR_PIXELS**2 * 4)
    ext["_after_variance"] = variance_pos + _VARIANCE_HEADER + DETECTOR_PIXELS**2 * 4
    return ext


def tail_layout(url, ext):
    """Extend :func:`layout` past VARIANCE to ZODI, EPSF, and WCS-WAVE."""
    pos = ext["_after_variance"]
    for name, window in (("ZODI", 6), ("EPSF", 4), ("WCS-WAVE", 3)):
        hdr, header = _fetch_header(url, pos, blocks=window)
        if hdr.get("EXTNAME", "").strip() != name:
            raise RuntimeError(f"expected {name} at {pos}, got {hdr.get('EXTNAME')}: {url}")
        ext[name] = (hdr, pos + header, hdu_size(hdr))
        pos += header + _padded(hdu_size(hdr))
    return ext


def stamp_spans(start, x0, x1, y0, y1, naxis1=DETECTOR_PIXELS, bpp=4):
    """One span per detector row of a stamp in an uncompressed image."""
    return [(start + (y * naxis1 + x0) * bpp, start + (y * naxis1 + x1) * bpp)
            for y in range(y0, y1)]


def _hdu_bytes(hdr, data):
    """A one-extension FITS file in memory, for Astropy to decode."""
    buf = io.BytesIO()
    fits.PrimaryHDU().writeto(buf)
    header = hdr.tostring().encode()
    buf.write(header + b" " * (_padded(len(header)) - len(header)))
    buf.write(data + b"\x00" * (_padded(len(data)) - len(data)))
    buf.seek(0)
    return buf


def decompress_flags(hdr, tiles):
    """Decode Rice-compressed FLAGS row tiles fetched from the heap.

    FLAGS uses one tile per detector row, so the rows a stamp needs can
    travel on their own. Astropy won't decode loose tiles, though. This
    reassembles them into a small compressed FITS file whose header
    copies the original with the row count and heap size corrected, and
    then lets Astropy do the Rice decoding. Rows come back in tile order.
    """
    hdr = hdr.copy()
    hdr["NAXIS2"] = hdr["ZNAXIS2"] = len(tiles)
    heap = b"".join(tiles)
    hdr["PCOUNT"] = len(heap)
    descriptors, offset = b"", 0
    for tile in tiles:
        descriptors += np.array([len(tile), offset], dtype=">i4").tobytes()
        offset += len(tile)
    with fits.open(_hdu_bytes(hdr, descriptors + heap)) as hdus:
        return np.array(hdus[1].data)


def _curl(dest, args, looks_right, attempts, delay):
    """Fetch ``dest`` once, retrying until the reply looks like the query.

    TAP and SIA services return error pages with a success status, so a
    cached file has to pass a cheap content check before later runs trust
    it. The download lands beside its destination and only takes the
    final name once it passes. These queries go through curl rather than
    requests, following ``sample.py``, whose environment couldn't make
    Python's SSL stack talk to every archive.
    """
    dest = Path(dest)
    if dest.exists() and looks_right(dest):
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    for attempt in range(attempts):
        subprocess.run(["curl", "-sL", "-o", str(part), *args], check=False)
        if part.exists() and looks_right(part):
            part.replace(dest)
            return dest
        if attempt + 1 < attempts:
            time.sleep(delay(attempt))
    head = part.read_bytes()[:300] if part.exists() else b""
    raise RuntimeError(f"{dest.name} never looked like the expected reply: {head!r}")


def _starts_with(prefix):
    return lambda path: path.read_bytes()[: len(prefix)] == prefix


def gaia_cone(ra, dec, path, radius=0.02, gmax=19.5):
    """Cache the Gaia DR4 cone around one target.

    The cone radius is 0.02 degrees, which is 72 arcsec. Scene building
    then keeps neighbours within 80 arcsec, so in practice the cone is
    the limit that binds. Both numbers come from the exploratory runs,
    so neither was quietly changed here. A neighbour between 72 and
    80 arcsec would sit near the fit's 12-pixel consideration radius
    anyway, where little of its point-spread function lands in the stamp.
    """
    cols = (
        "source_id,ra,dec,ref_epoch,parallax,parallax_error,pmra,pmdec,"
        "phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,ruwe"
    )
    query = (
        f"SELECT {cols} FROM gaiadr4.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),"
        f"CIRCLE('ICRS',{ra},{dec},{radius}))=1 AND phot_g_mean_mag<{gmax}"
    )
    return _curl(
        path,
        ["--max-time", "180",
         "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
         "--data-urlencode", "FORMAT=csv", "--data-urlencode", f"QUERY={query}", GAIA_TAP],
        _starts_with(b"source_id"),
        attempts=30,
        delay=lambda a: min(30, 4 + 3 * a),
    )


def sia_inventory(ra, dec, collection, path):
    """Cache one IRSA SIA inventory, as the four columns the run needs.

    The search circle is 0.002 degrees around the Gaia position. That's
    wide enough to catch exposures whose footprint edge falls near the
    star, and the extraction itself decides whether the star is on the
    detector. The VOTable reply stays beside the CSV in the cache.
    """
    from astropy.table import Table

    path = Path(path)
    if path.exists() and _starts_with(b"obs_id,")(path):
        return pd.read_csv(path)
    xml = path.with_name(path.name + ".xml")

    def parse(candidate):
        try:
            table = Table.read(candidate, format="votable", use_names_over_ids=True)
        except Exception:
            return False
        return {"obs_id", "energy_bandpassname", "access_url", "t_min"} <= set(table.colnames)

    _curl(
        xml,
        ["--max-time", "300", "-G", IRSA_SIA,
         "--data-urlencode", f"COLLECTION=spherex_{collection}",
         "--data-urlencode", f"POS=circle {ra} {dec} 0.002"],
        parse,
        attempts=6,
        delay=lambda a: 5,
    )
    table = Table.read(xml, format="votable", use_names_over_ids=True)
    frame = table.to_pandas()[["obs_id", "energy_bandpassname", "access_url", "t_min"]]
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    frame.to_csv(part, index=False)
    part.replace(path)
    return frame


def _native(value):
    if value is None or (not isinstance(value, (list, dict)) and pd.isna(value)):
        return None
    return value.item() if isinstance(value, np.generic) else value


def prepare(sample, cache, workers=6):
    """Attach a Gaia scene and SPHEREx file list to every sample row.

    The nearest Gaia DR4 source within 4 arcsec becomes the target, and
    its DR4 position, proper motion, reference epoch, parallax, and
    photometry replace or join the sample's values. Every other cone
    source within 80 arcsec joins the scene as ``[ra, dec, pmra, pmdec,
    epoch, gmag, source_id, sep]``, in separation order. A target with
    no Gaia match keeps its sample position, gets zero proper motion at
    epoch 2016.0, and still carries a scene and an inventory, because
    dropping it here would hide it from the analysis.

    Separations use the flat-sky approximation of the exploratory code,
    with no wrap in right ascension. SIA inventories for DR1 and QR3 are
    queried at the updated position, though not propagated to a SPHEREx
    epoch, and their URLs merge into one sorted set per target.
    """
    cache = Path(cache)
    (cache / "gaia").mkdir(parents=True, exist_ok=True)
    (cache / "sia").mkdir(parents=True, exist_ok=True)
    rows = [{k: _native(v) for k, v in row.items()}
            for row in sample.to_dict("records")]

    def one(target):
        tid, name = str(target["id"]), quote(str(target["id"]), safe="-._")
        cone = gaia_cone(target["ra"], target["dec"], cache / "gaia" / f"{name}.csv")
        g = pd.read_csv(cone)
        g["sep"] = np.hypot(
            (g.ra - target["ra"]) * np.cos(np.deg2rad(target["dec"])), g.dec - target["dec"]
        ) * 3600
        g = g.sort_values("sep")
        matched = g.iloc[0] if len(g) and g.iloc[0].sep < 4 else None
        out = dict(target, id=tid)
        out["scene"] = [
            [float(r.ra), float(r.dec),
             float(r.pmra) if np.isfinite(r.pmra) else 0.0,
             float(r.pmdec) if np.isfinite(r.pmdec) else 0.0,
             float(r.ref_epoch), float(r.phot_g_mean_mag), int(r.source_id), float(r.sep)]
            for r in g.itertuples()
            if r.sep < 80 and (matched is None or r.source_id != matched.source_id)
        ]
        if matched is not None:
            out.update(
                ra=float(matched.ra), dec=float(matched.dec),
                pmra=float(matched.pmra), pmdec=float(matched.pmdec),
                epoch=float(matched.ref_epoch), gaia_dr4=int(matched.source_id),
                gmag_dr4=float(matched.phot_g_mean_mag),
                bp_rp_dr4=float(matched.bp_rp) if np.isfinite(matched.bp_rp) else None,
                parallax_dr4=float(matched.parallax),
                ruwe=float(matched.ruwe) if np.isfinite(matched.ruwe) else None,
                gaia_sep=float(matched.sep),
            )
        else:
            out.update(pmra=out.get("pmra") or 0.0, pmdec=out.get("pmdec") or 0.0,
                       epoch=out.get("epoch") or 2016.0, gaia_dr4=None)
        urls = []
        for collection in ("dr1", "qr3"):
            inventory = sia_inventory(
                out["ra"], out["dec"], collection, cache / "sia" / f"{name}_{collection}.csv"
            )
            urls += inventory.access_url.tolist()
        out["urls"] = sorted(set(urls))
        return out

    with ThreadPoolExecutor(workers) as pool:
        targets = list(pool.map(one, rows))
    (cache / "targets.json").write_text(
        json.dumps([{k: v for k, v in t.items() if k != "urls"} for t in targets])
    )
    return targets


def fetch_calibration(cache):
    """Cache EPSF and WCS-WAVE once per detector, from DR1 files.

    One copy per detector serves the whole run, as it did in the
    exploratory work, because refetching these extensions per file would
    add several megabytes to every extraction. The DR1 and QR3 copies
    sampled then were byte for byte identical for all six detectors,
    which is why DR1 alone is cached now. The source is the first DR1
    file a cached SIA inventory names for each detector, taken in sorted inventory order so the choice is stable.
    """
    cache = Path(cache)
    calib_dir = cache / "calib"
    calib_dir.mkdir(parents=True, exist_ok=True)
    wanted = {
        det: [calib_dir / f"{name}_{det}_dr1.{suffix}"
              for name in ("EPSF", "WCS-WAVE") for suffix in ("bin", "hdr")]
        for det in range(1, 7)
    }
    missing = {det for det, paths in wanted.items() if not all(p.exists() for p in paths)}
    if not missing:
        return calib_dir
    sources = {}
    for path in sorted((cache / "sia").glob("*_dr1.csv")):
        inventory = pd.read_csv(path)
        for row in inventory.itertuples():
            det = int(str(row.energy_bandpassname).rsplit("D", 1)[-1])
            sources.setdefault(det, row.access_url)
        if missing <= set(sources):
            break
    if not missing <= set(sources):
        raise RuntimeError(f"no DR1 inventory file for detectors {sorted(missing - set(sources))}")
    for det in sorted(missing):
        url = sources[det]
        ext = tail_layout(url, layout(url))
        if int(ext["IMAGE"][0]["DETECTOR"]) != det:
            raise RuntimeError(f"inventory said D{det}, header says otherwise: {url}")
        for name in ("EPSF", "WCS-WAVE"):
            hdr, start, size = ext[name]
            data = ranges(url, [(start, start + size)])[0]
            (calib_dir / f"{name}_{det}_dr1.bin").write_bytes(data)
            (calib_dir / f"{name}_{det}_dr1.hdr").write_text(hdr.tostring())
    return calib_dir


def load_calibration(cache, detectors=range(1, 7)):
    """Load cached calibration, with wavelength interpolators ready."""
    calib_dir = Path(cache) / "calib"
    out = {}
    for det in detectors:
        entry = {}
        for name in ("EPSF", "WCS-WAVE"):
            hdr = fits.Header.fromstring((calib_dir / f"{name}_{det}_dr1.hdr").read_text())
            data = (calib_dir / f"{name}_{det}_dr1.bin").read_bytes()
            with fits.open(_hdu_bytes(hdr, data)) as hdus:
                entry[name] = np.array(hdus[1].data)
        table = entry["WCS-WAVE"][0]
        # VALUES holds wavelength and bandwidth on a 9x9 grid of
        # one-based detector coordinates, so callers add 1 to x and y.
        entry["wave"] = RegularGridInterpolator(
            (table["Y"].astype(float), table["X"].astype(float)),
            table["VALUES"],
            bounds_error=False,
        )
        entry["splines"] = {}
        out[det] = entry
    return out


def extract_file(url, targets, calibration, half=9):
    """Fit every target sharing one Level 2 file, in a few requests total.

    Targets travel together because clustered stars share exposures and
    their stamps overlap. IMAGE and VARIANCE rows, the FLAGS tile
    descriptors, and the VARIANCE header come back in one span list, then
    the unique FLAGS tiles follow. Each target gets a record either way.
    A file that failed data-quality assessment gives ``quality``, and a
    star off the detector or outside the wavelength grid gives ``edge``
    rather than disappearing.
    """
    ext = layout(url)
    hdr = ext["IMAGE"][0]
    det, mjd = int(hdr["DETECTOR"]), float(hdr["MJD-AVG"])
    base = dict(url=url, det=det, mjd=mjd, obsid=hdr["OBSID"],
                l1=hdr.get("L1DQAFLG", ""), l2=hdr.get("L2DQAFLG", ""))
    if any(hdr.get(k) != "Pass" for k in ("L1DQAFLG", "L2DQAFLG")):
        return [dict(base, id=t["id"], status="quality") for t in targets]
    wcs, cal = WCS(hdr, naxis=2), calibration[det]
    jobs = []
    for target in targets:
        ra, dec = propagate(target["ra"], target["dec"], target.get("pmra", 0.0),
                            target.get("pmdec", 0.0), target.get("epoch", 2016.0), mjd)
        x, y = wcs.all_world2pix([[ra, dec]], 0)[0]
        if not (-half <= x < DETECTOR_PIXELS + half
                and -half <= y < DETECTOR_PIXELS + half):
            jobs.append((target, None))
            continue
        wl, bw = cal["wave"]([[y + 1, x + 1]])[0]
        jobs.append((target, dict(ra=ra, dec=dec, x=float(x), y=float(y),
                                  wl=float(wl), bw=float(bw))))
    active = [(t, j) for t, j in jobs if j is not None and np.isfinite(j["wl"])]
    records = {
        t["id"]: dict(base, id=t["id"],
                      status="edge" if j is None or not np.isfinite(j["wl"]) else "?")
        for t, j in jobs
    }
    if not active:
        return list(records.values())

    flags_hdr, flags_start, _ = ext["FLAGS"]
    spans, meta = [], []
    for _, job in active:
        job.update(
            x0=max(0, int(round(job["x"])) - half),
            x1=min(DETECTOR_PIXELS, int(round(job["x"])) + half + 1),
            y0=max(0, int(round(job["y"])) - half),
            y1=min(DETECTOR_PIXELS, int(round(job["y"])) + half + 1),
        )
        own = (
            stamp_spans(ext["IMAGE"][1], job["x0"], job["x1"], job["y0"], job["y1"])
            + stamp_spans(ext["VARIANCE"][1], job["x0"], job["x1"], job["y0"], job["y1"])
            + [(flags_start + job["y0"] * 8, flags_start + job["y1"] * 8)]
        )
        meta.append((len(spans), len(own)))
        spans += own
    parts = ranges(url, spans + [(ext["_variance_pos"],
                                  ext["_variance_pos"] + _VARIANCE_HEADER)])
    variance, variance_header = parse_header(parts[-1])
    if variance.get("EXTNAME", "").strip() != "VARIANCE" or variance_header != _VARIANCE_HEADER:
        raise RuntimeError(
            f"VARIANCE header isn't {_VARIANCE_HEADER} bytes at the expected offset: {url}"
        )
    parts = parts[:-1]

    descriptors = {}
    for (_, job), (offset, _) in zip(active, meta):
        ny = job["y1"] - job["y0"]
        job["img"] = np.array([np.frombuffer(p, dtype=">f4")
                               for p in parts[offset : offset + ny]], float)
        job["var"] = np.array([np.frombuffer(p, dtype=">f4")
                               for p in parts[offset + ny : offset + 2 * ny]], float)
        rows = np.frombuffer(parts[offset + 2 * ny], dtype=">i4").reshape(-1, 2)
        for i, y in enumerate(range(job["y0"], job["y1"])):
            descriptors[y] = tuple(rows[i])
    heap = flags_start + flags_hdr["NAXIS1"] * flags_hdr["NAXIS2"]
    rows = sorted(descriptors)
    tiles = ranges(url, [(heap + descriptors[y][1],
                          heap + descriptors[y][1] + descriptors[y][0]) for y in rows])
    flag_rows = dict(zip(rows, decompress_flags(flags_hdr, tiles)))
    for target, job in active:
        job["flags"] = np.stack([flag_rows[y][job["x0"] : job["x1"]]
                                 for y in range(job["y0"], job["y1"])])
        records[target["id"]] = fit_stamp(base, target, job, wcs, cal)
    return list(records.values())


def _solve(a, b):
    cov = np.linalg.pinv(a.T @ a, hermitian=True, rcond=1e-10)
    x = cov @ (a.T @ b)
    return x, np.sqrt(np.maximum(0, cov.diagonal())), b - a @ x


def fit_stamp(base, target, job, wcs, cal):
    """Fit one stamp: the target, its Gaia neighbours, and a sky plane.

    Pixels within 8.5 pixels of the target enter when FLAGS allows them,
    the image and variance are finite, and the variance isn't suspiciously
    small next to the stamp median. Fewer than 60 such pixels gives
    ``masked``. Neighbours start within 12 pixels and stay only when at
    least a quarter of the point-spread-function power they put in the
    stamp lands on usable pixels, while a target keeping less than half
    of its own gives ``core``. Fluxes are microjansky, converted from
    MJy/sr with the pixel solid angle at the target.

    The effective point-spread function is the nearest cached grid cell,
    oversampled five times and normalised over a 19x19 pixel grid at each
    source's own subpixel position. After the weighted fit, pixels beyond
    6 sigma and 3 pixels from the target drop out for one refit, provided
    60 pixels remain. ``flux_alone`` and ``flux_broad`` repeat the fit
    without neighbours and with an 8% broader profile, both on the kept
    pixels, so the analysis can see how much the scene and the profile
    matter. Neighbour distances in ``neigh_close`` use a nominal
    6.15 arcsec per pixel.
    """
    x, y = job["x"], job["y"]
    flags = job["flags"].astype(np.int64)
    yy, xx = np.mgrid[job["y0"] : job["y1"], job["x0"] : job["x1"]]
    arc = np.array([3600 * np.cos(np.deg2rad(job["dec"])), 3600.0])
    jac = np.diff(wcs.all_pix2world([[x + 1, y], [x, y], [x, y + 1]], 0), axis=0) * arc
    jac[0] *= -1
    conv = abs(np.linalg.det(jac)) * (np.pi / 648000) ** 2 * 1e12
    img, var = job["img"] * conv, job["var"] * conv**2
    usable_var = var > 0.25 * np.nanmedian(var[var > 0]) if np.any(var > 0) else var > 0
    ok = ~flag_mask(flags) & np.isfinite(img + var) & usable_var
    ok &= np.hypot(xx - x, yy - y) <= 8.5
    core = np.hypot(xx - x, yy - y) <= 2.5
    rec = dict(
        base, id=target["id"], wl=job["wl"], bw=job["bw"], x=x, y=y,
        core_flags=int(np.bitwise_or.reduce(flags[core].ravel())) if np.any(core) else 0,
        npix=int(ok.sum()),
    )
    if ok.sum() < 60:
        return dict(rec, status="masked")

    sources = [(job["ra"], job["dec"])] + [
        propagate(s[0], s[1], s[2], s[3], s[4], base["mjd"])
        for s in target.get("scene", [])
    ]
    xy = np.array(wcs.all_world2pix(np.array(sources), 0), float)
    xy = xy[[0] + [i for i in range(1, len(xy)) if np.hypot(*(xy[i] - xy[0])) <= 12]]
    table = cal["EPSF"]
    nearest = int(np.argmin((table["XCENTER"] - x) ** 2 + (table["YCENTER"] - y) ** 2))
    if nearest not in cal["splines"]:
        cal["splines"][nearest] = spline_filter(table["EPSF"][nearest].astype(float))
    epsf = cal["splines"][nearest]
    center = (epsf.shape[0] - 1) / 2

    def render(loc, scale=1.0):
        sx = xx[None] - loc[:, 0, None, None]
        sy = yy[None] - loc[:, 1, None, None]
        psf = map_coordinates(epsf, [center + sy * 5 / scale, center + sx * 5 / scale],
                              order=3, prefilter=False)
        grid = np.arange(-9, 10)
        den = []
        for a, b in loc:
            lx, ly = np.round(a) + grid - a, np.round(b) + grid - b
            den.append(map_coordinates(
                epsf,
                np.broadcast_arrays(center + ly[:, None] * 5 / scale,
                                    center + lx[None] * 5 / scale),
                order=3, prefilter=False,
            ).sum())
        den = np.array(den)
        return (psf / np.where(den > 0, den, 1)[:, None, None]).reshape(len(loc), -1).T

    plane = np.stack([np.ones_like(xx, float), xx - x, yy - y], axis=2).reshape(-1, 3)
    sig, b = np.sqrt(var[ok]), img[ok] / np.sqrt(var[ok])

    def mat(a):
        return np.column_stack((a, plane))[ok.ravel()] / sig[:, None]

    a0 = render(xy)
    fraction = (a0[ok.ravel()] ** 2).sum(0) / np.maximum(1e-9, (a0**2).sum(0))
    good = [0] + [i for i in range(1, len(xy)) if fraction[i] > 0.25]
    xy, a0 = xy[good], a0[:, good]
    rec["fraction"], rec["nsrc"] = float(fraction[0]), len(xy)
    if fraction[0] < 0.5:
        return dict(rec, status="core")

    a = mat(a0)
    coef, err, res = _solve(a, b)
    keep = (np.abs(res) < 6) | (np.hypot(xx - x, yy - y)[ok] < 3)
    if keep.sum() >= 60 and not keep.all():
        coef, err, res = _solve(a[keep], b[keep])
    alone = _solve(mat(a0[:, :1])[keep], b[keep])[0][0]
    broad = _solve(mat(render(xy, 1.08))[keep], b[keep])[0][0]
    d = np.hypot(*(xy[1:] - xy[0]).T) if len(xy) > 1 else np.array([])
    rec.update(
        status="ok", flux=float(coef[0]), error=float(err[0]),
        flux_alone=float(alone), flux_broad=float(broad),
        neigh_flux=float(coef[1 : len(xy)].sum()) if len(xy) > 1 else 0.0,
        neigh20_flux=float(coef[1 : len(xy)][d <= 3.25].sum()) if len(d) else 0.0,
        neigh_close=[[float(dd * 6.15), float(f)]
                     for dd, f in zip(d, coef[1 : len(xy)]) if dd <= 6],
        rms=float(np.std(res)), sky=float(coef[-3]),
    )
    return rec


def extract_all(targets, cache, workers=32):
    """Fit every inventoried file once, however many targets share it.

    A successful file lands in ``cache/files`` under a hash of its URL
    and target ids plus the pixel mask. Files that still
    fail after four attempts produce ``error:`` rows in the table but
    nothing in the cache, and cached error rows are refetched rather
    than trusted. The exploratory cache holds thousands of 400 and 503
    rows from before range chunking existed, so trusting them would
    quietly preserve a header-length bug as missing photometry.
    """
    cache = Path(cache)
    (cache / "files").mkdir(parents=True, exist_ok=True)
    by_file = {}
    for target in targets:
        for url in target["urls"]:
            by_file.setdefault(url, []).append(target)
    print(f"{len(targets)} targets, {len(by_file)} unique files, "
          f"{sum(len(v) for v in by_file.values())} pairs", flush=True)
    calibration = load_calibration(cache)

    def one(item):
        url, shared = item
        key = hashlib.sha256(
            (str(MASK) + "|" + url + "|" + "|".join(sorted(str(t["id"]) for t in shared))).encode()
        ).hexdigest()[:20]
        path = cache / "files" / f"{key}.json"
        if path.exists():
            try:
                cached = json.loads(path.read_text())
                if cached and not any(str(r.get("status", "")).startswith("error:")
                                      for r in cached):
                    return cached
            except (ValueError, TypeError):
                pass
        for attempt in range(4):
            try:
                records = extract_file(url, shared, calibration)
                break
            except Exception as error:
                if attempt == 3:
                    return [dict(url=url, id=t["id"],
                                 status=f"error:{type(error).__name__}:{error}")
                            for t in shared]
                time.sleep(3 + 3 * attempt)
        part = path.with_name(path.name + ".part")
        part.write_text(json.dumps(records))
        part.replace(path)
        return records

    started, records = time.time(), []
    with ThreadPoolExecutor(workers) as pool:
        for done, got in enumerate(pool.map(one, by_file.items()), 1):
            records += got
            if done % 1000 == 0:
                print(done, "/", len(by_file), round(time.time() - started), "s", flush=True)
    frame = pd.DataFrame(records).reindex(columns=SPHEREX_COLUMNS)
    order = {t["id"]: i for i, t in enumerate(targets)}
    frame = (frame.assign(_order=frame.id.map(order))
             .sort_values(["_order", "mjd", "det", "url"], kind="stable")
             .drop(columns="_order").reset_index(drop=True))
    print(frame.status.str.split(":").str[0].value_counts().to_string())
    return frame


WISE_TABLES = {
    "neo": (
        "NEOWISE", "neowiser_p1bs_psd",
        "neowiser_p1bs_psd.ra,neowiser_p1bs_psd.dec,mjd,w1mpro,w1sigmpro,"
        "w2mpro,w2sigmpro,ph_qual,cc_flags,qual_frame",
        {},
    ),
    "mep": (
        "AllWISE", "allwise_p3as_mep",
        "allwise_p3as_mep.ra,allwise_p3as_mep.dec,mjd,w1mpro_ep,w1sigmpro_ep,"
        "w2mpro_ep,w2sigmpro_ep,cc_flags,qi_fact",
        {"w1mpro_ep": "w1mpro", "w1sigmpro_ep": "w1sigmpro",
         "w2mpro_ep": "w2mpro", "w2sigmpro_ep": "w2sigmpro"},
    ),
}


def fetch_wise(sample, cache, chunk=25):
    """Fetch AllWISE and NEOWISE-R light curves by IRSA TAP upload.

    Targets go up 25 at a time, the chunk size the exploratory queries
    settled on for these synchronous uploads. Each query searches a
    0.0014-degree circle, about 5 arcsec, around the sample position
    rather than the Gaia-updated one. Cache names carry a hash of the uploaded positions
    and the query, since ``idx`` means nothing once the sample changes.

    The returned table keeps every row IRSA sent, adds the separation
    from the sample position, and renames the AllWISE ``_ep`` columns to
    their NEOWISE-R counterparts. Columns a survey doesn't report stay
    empty. Separation and quality cuts are left to the analysis, along
    with any decision about which nearby WISE source is the star.
    """
    cache = Path(cache) / "wise"
    cache.mkdir(parents=True, exist_ok=True)
    sample = sample.reset_index(drop=True)
    frames = []
    for start in range(0, len(sample), chunk):
        piece = sample.iloc[start : start + chunk]
        upload_frame = pd.DataFrame(
            {"idx": piece.index, "ra": piece.ra.values, "dec": piece.dec.values}
        )
        for tag, (survey, table, cols, rename) in WISE_TABLES.items():
            query = (
                f"SELECT TAP_UPLOAD.t.idx AS idx, {cols} FROM {table} "
                "WHERE CONTAINS(POINT(ra,dec), "
                "CIRCLE(TAP_UPLOAD.t.ra, TAP_UPLOAD.t.dec, 0.0014))=1"
            )
            digest = hashlib.sha256(
                upload_frame.to_csv(index=False).encode() + query.encode()
            ).hexdigest()[:12]
            upload = cache / f"up_{start}_{digest}.csv"
            upload_frame.to_csv(upload, index=False)
            path = _curl(
                cache / f"{tag}_{start}_{digest}.csv",
                ["--max-time", "1200", "-F", "UPLOAD=t,param:table",
                 "-F", f"table=@{upload}", "-F", "FORMAT=csv",
                 "-F", f"QUERY={query}", IRSA_TAP],
                _starts_with(b"idx,"),
                attempts=10,
                delay=lambda a: 15,
            )
            frame = pd.read_csv(path, dtype={"ph_qual": str, "cc_flags": str})
            frames.append(frame.rename(columns=rename).assign(survey=survey))
            print(survey, start, "of", len(sample), len(frame), "rows", flush=True)
    frame = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    if frame.empty:
        return pd.DataFrame(columns=WISE_COLUMNS)
    frame["id"] = sample.id.values[frame.idx.astype(int)]
    ra = sample.ra.values[frame.idx.astype(int)]
    dec = sample.dec.values[frame.idx.astype(int)]
    frame["sep"] = np.hypot((frame.ra - ra) * np.cos(np.deg2rad(dec)),
                            frame.dec - dec) * 3600
    order = {tid: i for i, tid in enumerate(sample.id)}
    return (frame.assign(_order=frame.id.map(order))
            .sort_values(["_order", "survey", "mjd", "ra", "dec"], kind="stable")
            .reindex(columns=WISE_COLUMNS).reset_index(drop=True))


def wise_quality(sample, data, raw=None):
    """Upload all 119 positions. Preserve extra matches until the offline fit."""
    old = sample[(sample.group == "old") & sample.figure_status.isin(["exact", "secure"])]
    old = old.reset_index(drop=True)
    if raw is None:
        query = """SELECT TAP_UPLOAD.t.idx AS idx, allwise_p3as_psd.designation,
        allwise_p3as_psd.ra, allwise_p3as_psd.dec, w1mpro, w2mpro, w3mpro,
        w3sigmpro, w3snr, w3rchi2, w4mpro, w4sigmpro, w4snr, w4rchi2,
        cc_flags, ph_qual, ext_flg, nb, na FROM allwise_p3as_psd
        WHERE CONTAINS(POINT(allwise_p3as_psd.ra,allwise_p3as_psd.dec),
        CIRCLE(TAP_UPLOAD.t.ra,TAP_UPLOAD.t.dec,0.0014))=1"""
        up = old[["ra", "dec"]].rename_axis("idx").reset_index().to_csv(index=False)
        response = requests.post(IRSA_TAP, files={"table": ("positions.csv", up, "text/csv")},
                                 data={"QUERY": query, "FORMAT": "csv", "UPLOAD": "t,param:table"},
                                 timeout=180)
        response.raise_for_status()
        raw = io.BytesIO(response.content)
    match = pd.read_csv(raw, dtype={"cc_flags":str})
    if set(match.idx) != set(old.index):
        raise ValueError("Missing or unrecognized AllWISE target")
    match.insert(0, "id", old.id.iloc[match.idx].to_numpy())
    match.drop(columns="idx").sort_values(["id","designation"]).to_csv(
        data / "allwise-quality.csv", index=False, lineterminator="\n")


def _write_gzip(frame, path):
    """Write a CSV whose bytes don't change just because the clock did."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    if "core_flags" in frame:
        frame = frame.copy()
        frame["core_flags"] = frame.core_flags.astype("Int64")
    part.write_bytes(gzip.compress(frame.to_csv(index=False, lineterminator="\n").encode(), mtime=0))
    part.replace(path)
    print(path, len(frame), "rows")
    return path


def main(cache, data_dir=None, workers=32, only=None):
    """Run the archive stages and write the requested tables.

    SPHEREx runs first when both stages are wanted, since it's the long
    one and the WISE queries can follow in a separate sitting through
    ``only="wise"``. The module returns a dict holding whichever tables
    it wrote.
    """
    cache = Path(cache)
    data = Path(data_dir) if data_dir is not None else HERE / "data"
    sample = pd.read_csv(data / "sample.csv", dtype={"id": str})
    if sample.id.duplicated().any() or sample[["ra", "dec"]].isna().any().any():
        raise ValueError("sample.csv needs unique ids and a position for every row")
    out = {}
    if only in (None, "spherex"):
        targets = prepare(sample, cache)
        missing = [t["id"] for t in targets if t.get("gaia_dr4") is None]
        if missing:
            print("no Gaia DR4 match within 4 arcsec:", ", ".join(missing))
        fetch_calibration(cache)
        out["spherex"] = extract_all(targets, cache, workers=workers)
        _write_gzip(out["spherex"], data / "spherex.csv.gz")
    if only in (None, "wise"):
        out["wise"] = fetch_wise(sample, cache)
        _write_gzip(out["wise"], data / "wise.csv.gz")
    if only in (None, "quality"):
        wise_quality(sample, data)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cache", help="directory for cached archive downloads")
    parser.add_argument("--workers", type=int, default=32,
                        help="fitting threads; IRSA connections stay capped separately")
    parser.add_argument("--only", choices=("spherex", "wise", "quality"),
                        help="run one stage instead of both")
    args = parser.parse_args()
    main(args.cache, workers=args.workers, only=args.only)
