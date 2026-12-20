"""Document potential training overlap without requesting literature periods or new labels."""
from census import VIZ,HERE,SOURCES,get,save,sha256,pd,re


def main():
    v=pd.read_csv(HERE/"positions.csv",dtype={"source_id":str})
    v=v[v.eclipse|v.pulsator].copy()
    ids=sorted(v.source_id)
    rows=[]
    for j in range(0,len(ids),100):
        sub=ids[j:j+100]
        q={"-source":"J/A+A/674/A22/catalog","-out":"GaiaDR3,psuperclass,pvarTypes,pCat",
           "-out.max":"unlimited","GaiaDR3":",".join(sub)}
        name="literature_"+sha256(q["GaiaDR3"].encode()).hexdigest()[:16]+".tsv"
        text=get(name,VIZ,q).decode("latin1")
        assert "J/A+A/674/A22/catalog" in text and "truncated" not in text.lower()
        assert "GaiaDR3\tpsuperclass\tpvarTypes\tpCat" in text or "no object" in text.lower()
        take=0
        for l in text.splitlines():
            if not re.match(r"^ *\d{18,19}\t",l):
                continue
            k,c,t,cat=[a.strip() for a in l.split("\t")]
            assert k in sub
            rows.append((k,c,t,cat))
            take+=1
        if j%500==0 or not take:
            print(j,take,flush=True)
    y=pd.DataFrame(rows,columns=["source_id","superclass","class_label","prior_catalogue"])
    x=v[["source_id","area","ogle","legacy","pulsator","ready"]].merge(
        y,on="source_id",how="left",validate="one_to_one",indicator=True)
    x["in_literature"]=x.pop("_merge").eq("both")
    x["prior_ogle"]=x.prior_catalogue.fillna("").str.contains("OGLE",case=False)
    print(x.groupby(["area","legacy","pulsator"])[["in_literature","prior_ogle"]].agg(["size","sum"]).to_string())
    save(x,"literature")
    save(pd.DataFrame(SOURCES),"literature_sources")


if __name__=="__main__":
    main()
