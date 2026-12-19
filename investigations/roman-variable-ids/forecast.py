"""Predict the same way at each orbital phase. No input from either dip table."""
import io
import re
import asdf
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from scipy.spatial import cKDTree
from inputs import CACHE, FILES, BANDS, OLD, json, np, pd, get, ogle, save, sha256

PHASES = {"primary": 0., "minus": -.25, "plus": .25, "half": .5}
VISITS = {"late": ("r0101802001", 648), "early": ("r0101801003", 216)}
ARC = 180 / np.pi * 3600


def number(s):
    return np.nan if s.strip() in ("", "-") else float(s)


def deg(s, hours=False):
    a,b,c = [abs(float(x)) for x in s.replace(":", " ").split()]
    return (a+b/60+c/3600) * (-1 if s.startswith("-") else 1) * (15 if hours else 1)


def unit(ra, dec):
    a,d = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack([np.cos(a)*np.cos(d), np.sin(a)*np.cos(d), np.sin(d)], axis=-1)


def optical(cls):
    params = {}
    for kind in BANDS[cls].split():
        for line in ogle(cls, kind+".dat").read_text(errors="replace").splitlines():
            if not line.strip():
                continue
            k = line.split()[0]
            assert k not in params, k
            if cls == "ecl":
                nums = [number(line[a-1:b]) for a,b in [(21,26),(28,33),(35,46),(49,60),(63,67),(69,73)]]
            else:
                nums = [number(v) for v in line.split()[1:4]] + [np.nan]*3
            params[k] = [kind, *nums]
    triplet = r"\d{1,2}[: ]+\d{1,2}[: ]+\d{1,2}\.\d+"
    pattern = re.compile(r"("+triplet+r")\s+([+-]"+triplet+r")")
    rows = []
    lines = ogle(cls, "ident.dat").read_text(errors="replace").splitlines()
    for line in lines:
        if not line.strip():
            continue
        m = pattern.search(line)
        assert m, line
        ra, dec = deg(m[1], True), deg(m[2])
        if 79.30 <= ra <= 81.26 and -70.05 <= dec <= -69.06:
            head = line[:m.start()].split()
            k = head[0]
            rows.append([k, cls, ra, dec, " ".join(head[1:]), *params.get(k, ["missing"]+[np.nan]*6)])
    x = pd.DataFrame(rows, columns="ogle family ra dec subtype file I V P T0 depth1 depth2".split())
    assert x.ogle.is_unique
    if cls == "ecl":
        assert x.file.ne("missing").all() and x.P.gt(0).all()
    print(cls, len(lines), len(x), "in box,", (x.file=="missing").sum(), "without parameters")
    return x


def geometry():
    f = CACHE/"geometry.json"
    if not f.exists():
        from astroquery.mast import MastMissions
        q = MastMissions(mission="roman_wfi").query_criteria(program="1018",
            exposure_type="WFI_IMAGE", limit=99000,
            select_cols=["program","detector","optical_element","productLevel","exposure_start_time"])
        assert 0 < len(q) < 99000
        f.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    t = pd.DataFrame(json.loads(f.read_text()))
    t = t[t.exposure_start_time <= "2026-12-18T17:36:15.2370000"].sort_values("fileSetName")
    assert t.fileSetName.is_unique and len(t) == 15570 and t.optical_element.eq("F146").all()
    s = t[["fileSetName","s_region","productLevel","exposure_start_time"]].to_csv(index=False, lineterminator="\n")
    FILES[f.name] = dict(file="sorted footprint columns", url="MAST roman_wfi 1018 WFI_IMAGE",
                         bytes=len(s.encode()), sha256=sha256(s.encode()).hexdigest())
    return t


def coverage(sky, t, n):
    assert len(t)==18*n and t.productLevel.str.contains("4").all()
    tree = cKDTree(sky)
    counts = np.zeros((len(sky),18), int)
    any_in = np.zeros(len(sky), int)
    for row in t.itertuples():
        corners = np.fromstring(row.s_region.removeprefix("POLYGON ICRS "), sep=" ").reshape(4,2)
        v = unit(*corners.T)
        centre = v.mean(axis=0)
        normals = np.cross(v,np.roll(v,-1,axis=0))
        normals /= np.linalg.norm(normals,axis=1)[:,None]
        normals *= np.sign(normals@centre)[:,None]
        ix = np.asarray(tree.query_ball_point(centre, np.max(np.linalg.norm(v-centre,axis=1))+.0001),int)
        dist = ARC*np.arcsin((sky[ix] @ normals.T).min(axis=1))
        counts[ix[dist>5], int(row.detector[-2:])-1] += 1
        any_in[ix[dist>0]] += 1
    return counts.max(axis=1), np.where(counts.max(axis=1)>0, counts.argmax(axis=1)+1, 0), any_in


def anchor(key):
    path = get(key+".yaml", "https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/1018/L2/"
               + key + "_cal.asdf", header=True)
    with asdf.open(io.BytesIO(path.read_bytes()), lazy_load=True, memmap=False, lazy_tree=True) as h:
        m = h["roman"]["meta"]
        e = m["ephemeris"]
        assert str(e["ephemeris_reference_frame"])=="ICRS/BCRS"
        a,b = [Time(str(m["exposure"][name]),scale="utc") for name in ("start_time","end_time")]
        t = a + (b-a)/2
        r = np.array([e["spatial_"+c] for c in "xyz"])
        v = np.array([e["velocity_"+c] for c in "xyz"])
        dt = (t.mjd-float(e["time"]))*86400
        assert abs(dt)<300 and 1.4e8 < np.linalg.norm(r) < 1.6e8
        sun = get_body_barycentric("sun", t).xyz.to_value("km")
        return [key,t.mjd,*((r+v*dt-sun)/299792.458)]


def predict(x, meta, date, clocks):
    prefix,n = VISITS[date]
    t = meta[meta.fileSetName.str.startswith(prefix)]
    sky = unit(x.ra,x.dec)
    s = x.copy()
    s["visit"] = date
    s["core"],s["det"],s["covered"] = coverage(sky,t,n)
    keys = t[t.detector.eq("WFI11")].sort_values("exposure_start_time").fileSetName
    rows = [anchor(key) for key in keys.iloc[[0,n//2-1,n-1]]]
    clocks.extend([[date,*r] for r in rows])
    times = np.array([r[1:] for r in rows])
    epochs = times[:,0,None]+2400000.5+(times[:,1:]@sky.T)/86400
    s["start"],s["end"] = epochs[0],epochs[-1]
    frac = (times[1,0]-times[0,0])/(times[2,0]-times[0,0])
    error = (epochs[1]-(epochs[0]+frac*(epochs[2]-epochs[0])))*86400
    print(date,"maximum midpoint interpolation error (s)", np.abs(error).max())
    assert np.abs(error).max() < 0.1
    s["status"] = np.select([s.reserved,s.file.ne("ecl"),~s.depth1.gt(0),s.P.lt(2),
                             s.covered.eq(0),s.core.lt(.95*n)],
                            ["reserved","ellipsoidal","no_depth","short","outside","edge"],"eligible")
    centre = (s.start+s.end)/2
    for name,f in PHASES.items():
        k = np.rint((centre-s.T0)/s.P-f)
        pred = s.T0+(k+f)*s.P
        s[name+"_hjd"] = pred
        s[name] = s.status.eq("eligible") & (pred>=s.start+2/24) & (pred<=s.end-2/24)
    print(s.status.value_counts().to_dict(),s[list(PHASES)].sum().to_dict(),s[s.primary].det.nunique())
    return s


def main():
    x = optical("ecl")
    old = pd.read_csv(get("excluded.csv", OLD))
    assert len(old)==27 and "OGLE-LMC-ECL-31706" in set(old.ogle)
    x["reserved"] = x.ogle.isin(old.ogle)
    assert x.reserved.sum()==27
    meta = geometry()
    clocks = []
    views = [predict(x, meta, d, clocks) for d in VISITS]
    save(pd.DataFrame(clocks, columns="visit key mjd x_s y_s z_s".split()),"anchors")
    save(pd.concat(views), "forecasts")
    save(pd.DataFrame(FILES.values()), "forecast_sources")


if __name__ == "__main__":
    main()
