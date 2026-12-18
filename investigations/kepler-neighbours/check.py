"""Offline integrity and arithmetic checks. Run from any directory with Python 3.12."""
from pathlib import Path
from hashlib import sha256
import json
import re
import sys

import numpy as np
import pandas as pd
from PIL import Image

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
IGNORED={"exofop.csv","j_catalogue.csv","SHA256SUMS"}


def read(name):
    return pd.read_csv(HERE/(name+".csv"))


def main():
    c=read("population").query("koi_disposition=='CONFIRMED'")
    p=c[c.secure>=2]
    assert (len(c),c.kepid.nunique(),c.kepoi_name.nunique())==(285,176,268)
    assert (len(p),p.kepid.nunique(),p.kepoi_name.nunique())==(181,108,169)
    assert len(p.drop_duplicates(["kepid","m_KOI","Sep"]))==116
    assert read("physical").pl_name.count()==266 and read("aliases").matches.sum()==5
    assert read("app_files").found.sum()==258
    assert read("app_files").query("kepoi_name in @p.kepoi_name").found.sum()==161
    assert len(read("ukirt_files").dropna(subset=["sha256"]))==216
    assert read("j_fields").epoch.count()==107
    for prefix,n in [("",336),("held_",332)]:
        files=read(prefix+"images")
        assert len(files)==n and not files.duplicated(["kepid","file"]).any()
        assert len(read(prefix+"quality"))==len(read(prefix+"requests"))==n
        for k in ("sha_dq","sha_data","sha_err","header"):
            assert files[k].str.fullmatch("[a-f0-9]{64}").all()
    assert read("images").file.nunique()==331
    six=read("six").query("rule=='main' and match==True")
    assert len(six)==six.kepid.nunique()==6 and six.diverse.all()
    assert six.n.sum()==14 and six.span.max()<=.12 and abs(six.delta).max()<=.18
    assert np.allclose(np.hypot(six.east,six.north),six.sep)
    assert read("confusion").near_prior.sum()==21
    assert read("radius_null").hit.sum()==25 and len(read("radius_null"))==120
    angle=read("angle_null").query("match and angle>0")
    assert len(angle)==132 and not angle.hit.any()
    tests=read("j_tests")
    for method in ("moffat","rotation"):
        j=tests[(tests.method==method)&(tests.angle==0)&(tests.source=="Fung")]
        assert set(j.loc[j.n==1,"kepid"])=={7211141,3756264,11125613}
    z=tests.query("source=='Furlan' and method=='moffat' and available")
    assert z[z.angle==0].hit.sum()==67 and z[z.angle>0].hit.sum()==3
    assert read("j_nearest").groupby("kepid").sep.nsmallest(2).groupby(level=0).max().min()>5
    assert read("rv_controls").calibrate.sum()==37
    assert read("eclipse_audit").both.sum()==176 and read("eclipse_audit").apparent_reversal.sum()==3
    g=read("geometry")
    for f in ("oot","kic"):
        for who in ("primary","secondary"):
            name=f+"_"+who
            dx=g[f+"_e"]-g[name+"_pred_e"]
            dy=g[f+"_n"]-g[name+"_pred_n"]
            assert np.allclose(np.hypot(dx,dy),g[name+"_dist"],equal_nan=True,atol=1.e-7)
    w=read("outcomes")
    assert len(w)==285 and (w.secure>=2).sum()==181
    assert set(w[(w.source=="Fung")&w.all_geometries].planet)=={"Kepler-1254 c"}
    assert (w.query("source=='Furlan'").status=="geometric tension").sum()==20
    x=read("masks")
    assert len(x[~x.held])==57 and len(x[x.held])==146
    assert not (set(x[x.held].kepid)&set(x[~x.held].kepid))
    info=json.loads((HERE/"masks.json").read_text())
    for flag,lab in [(True,"held"),(False,"development")]:
        u=x[(x.held==flag)&x.matched]
        m=u.groupby(["kepid","mask"]).error.max().groupby(level=1).median()
        assert abs(m[True]-m[False]-info[lab]["delta"])<1.e-7
    v=read("veto").query("held")
    assert len(v)==146 and v.original.sum()==122 and v.recut_hit.sum()==72
    assert (v.original & (v.original_err>.1)).sum()==41
    assert v[v.recut_hit].recut_err.max()<.060 and not v.recut_ambiguous.any()
    assert len(v[v.original & ~v.recut_hit & (v.original_err<=.1)])==9
    assert len(v[(v.saturated>0)&v.original])==43
    assert len(v[(v.saturated>0)&v.original&(v.original_err>.1)])==40
    for name in ("fields","offsets","mask_check"):
        with Image.open(HERE/(name+".png")) as im:
            assert im.width>1200
            im.verify()
    for file in list(HERE.glob("*.md"))+list(ROOT.glob("*.md")):
        for link in re.findall(r"\]\(([^)]+)\)",file.read_text(encoding="utf8")):
            if not link.startswith(("https:","http:","#","mailto:")):
                assert (file.parent/link.split("#")[0]).exists(),(file,link)
    files=[x for x in sorted(HERE.iterdir()) if x.is_file() and x.name not in IGNORED]
    digests=[]
    for path in files:
        data=path.read_bytes()
        if path.suffix!=".png":
            data=data.replace(b"\r\n",b"\n")
        digests.append(sha256(data).hexdigest()+"  "+path.name)
    target=HERE/"SHA256SUMS"
    if "--record" in sys.argv:
        target.write_text("\n".join(digests)+"\n",encoding="utf8",newline="\n")
    if "--results-only" not in sys.argv:
        assert target.read_text().splitlines()==digests,"Reference release has changed"
    print("PASS: coverage, source tables, comparison failures, offsets, mask split, images and links")
    print("Verified",len(files),"files" if "--results-only" in sys.argv else "release checksums")


if __name__=="__main__":
    main()
