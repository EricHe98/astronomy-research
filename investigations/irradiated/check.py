"""Offline audit of the denominator, clock losses, field edges and one repeat."""
from pathlib import Path
import json
import pandas as pd

HERE=Path(__file__).resolve().parent


def read(n):
    return pd.read_csv(HERE/(n+".csv"))


def main():
    t=read("source_rows")
    sample=read("sample")
    more=read("recent")
    roman=read("roman")
    z=read("matches")
    assert len(t)==153 and len(sample)==147 and t.key.nunique()==147
    assert sample.groupby("group").size().to_dict()=={"HW Vir":51,"reflection":96}
    assert len(more)==6 and set(more.key)&set(t.key)=={"TIC4161582"}
    m=more[more.same_id].iloc[0]
    assert m.separation_arcsec<2 and m.period_hr==m.prior_period_hr==6.18
    assert len(set(more.key)|set(t.key))==152 and not more.detectors.any()
    assert int(sample.Per.notna().sum())==18 and int(sample.clock_screen.sum())==3
    assert int((sample.detectors>0).sum())==4 and int((sample.blocks>=2).sum())==1
    assert set(sample[sample.blocks>1].key)=={"TIC271164763"}
    assert not sample[sample.clock_screen].blocks.any()
    assert json.loads((HERE/"wide.json").read_text())==dict(positions=159,products=302,missing=0,extra=0)
    assert read("wide_extra").empty
    assert len(roman)==302 and roman.fileSetName.is_unique
    assert len(roman[roman.edge_arcsec<0])==2
    assert len(z)==7 and (z.frames>=z.epochs).all() and (z.possible==1).all()
    assert set(z.key)==set(sample.loc[(sample.blocks>0)|sample.clock_screen,"key"])
    assert set(z.loc[z.epochs>=10,"key"])&set(sample.loc[sample.clock_screen,"key"])=={"TIC396004353"}
    print("OK: 153 + 6 rows, 152 distinct positions, four Roman-covered positions, one repeat, zero new repeat fields")


if __name__=="__main__":
    main()
