"""Physical context under explicit LMC and pulsation hypotheses. No individual distance fit."""
import re
from bs4 import BeautifulSoup
from windows import *
from images import LEAD

MAP="https://ogle.astrouw.edu.pl/cgi-ogle/get_ms_ext.py"


def reddening(source=LEAD):
    cache=C/("extinction-"+source[-5:]+".html")
    record=next(a.split() for a in loadfile("ident.dat").read_text().splitlines() if a.startswith(source))
    if not cache.exists():
        r=requests.get(MAP,params=dict(radec=" ".join(record[2:4]),coord="rd"),timeout=65)
        r.raise_for_status()
        cache.write_bytes(r.content)
    pre=BeautifulSoup(cache.read_bytes(),"html.parser").find("pre").get_text()
    segments=next(row for row in pre.splitlines() if re.match(r"^\s*5:19:",row))
    e=segments.split()
    assert len(e)==13 and abs(float(e[2])*15-degrees(record[2],True))<1.e-5
    return dict(zip(["E_VI","minus","plus","RC","RC0","peak","SFD","box_arcmin","grid_arcmin"],
                    map(float,e[4:])))


def compare(source=LEAD,prefix=""):
    t=ogle()
    a=t[t.id==source].iloc[0]
    q=read("optical").set_index("id").loc[source]
    d=read(prefix+"periods").set_index("mode").adopted_IV_error.groupby(level=0).first()
    L,S=a.p,1/q.freq
    ratio=S/L
    # Sum error contributions to avoid assuming independent frequency errors.
    err_ratio=ratio*(d.primary/q.f0+d.second/q.freq)
    v=t[t.ratio.between(.755,.785)].copy()
    v["long"]=v[["p","p2"]].max(axis=1)
    v["short"]=v[["p","p2"]].min(axis=1)
    v["log_distance"]=abs(np.log10(v.long/L))
    v["close"]=v.log_distance<.03
    # Descriptive metric, fixed scale 0.1 dex and 0.005 in ratio. Also list all peers.
    v["distance"]=np.hypot(v.log_distance/.1,(v.ratio-ratio)/.005)
    v=v.sort_values("distance")
    save(v[["id","I","V","long","short","ratio","amp","amp2","log_distance","close","distance"]],prefix+"peers")
    peers=v[v.close].I
    dust=reddening(source)
    E=dust["E_VI"]
    i0=a.I-1.5*E
    f=lambda p:16.778-3.203*np.log10(p)
    o=lambda p:16.290-3.353*np.log10(p)
    result=dict(I=a.I,red_clump=dust,A_I=1.5*E,I0=i0,M_I_assuming_LMC=i0-18.477,
            I0_dust_sensitivity=[a.I-1.7*(E+dust["plus"]),a.I-1.1*max(0.,E-dust["minus"])],
            predict_I0_fundamental=f(L),predict_I0_overtone=o(S),mislabel_short_as_f=f(S),
            mislabel_long_as_o=o(L),mag_offset=f(S)-f(L),
            distance_if_short_used_over_correct=10**(-(f(S)-f(L))/5),
            correct_distance_over_short_used=10**((f(S)-f(L))/5),
            longer_h=L*24,shorter_h=S*24,beat_h=24/(q.freq-q.f0),ratio=ratio,
            conditional_ratio_scale=err_ratio,shorter_error_s=d.second/q.freq**2*86400,
            longer_error_s=d.primary/q.f0**2*86400,closest_metric=v.id.iloc[0],
            n_band=len(v),n_close=len(peers),peer_I=peers.quantile([.16,.5,.84]).to_list(),
            density_solar_if_radial=[(.0315/L)**2,(.033/L)**2],
            separation_AU_per_0p1_arcsec_at_49p59_kpc=49590*.1)
    (HERE/(prefix+"context.json")).write_text(json.dumps(result,indent=2)+"\n",encoding="utf8",newline="\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    compare()
