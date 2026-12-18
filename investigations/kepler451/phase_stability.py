"""Does a pooled zero phase lag hide a time-dependent offset?"""
import numpy as np
import pandas as pd
from budget import read
from wise_test import fit
from preflight import save


def main():
    rows=[]
    for b in ["w1","w2"]:
        z=read(b,"target")
        z=z[(z.survey=="neo")&z.outside]
        for name,mask in [("standard",z.usable),("strict",z.tight),
                          ("usable_plus_degraded",z.clean&(z.qual>0)),
                          ("scan_plus",z.usable&(z.scan==1)),("scan_minus",z.usable&(z.scan==-1))]:
            for model in ["free","double"]:
                for part,cut in [("early",z.season<=10),("late",z.season>10)]:
                    x=z[mask&cut]
                    f=fit(x,model)
                    rows.append(dict(band=b,cut=name,model=model,part=part,**f))
    v=pd.DataFrame(rows)
    save(v,"phase_stability")
    print(v[v.model=="free"][["band","cut","part","n","epochs","lag","lag_lo","lag_hi"]].round(4).to_string(index=False))


if __name__=="__main__":
    main()
