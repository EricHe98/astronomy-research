"""How dependent is the result on band medians and field-only scatter?"""
import argparse
import warnings

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import secondary
from inputs import CACHE,HERE,np,pd,OGLE,get,FILES
from lightcurves import med,LOCAL
from ground import bands,load
from score import cut,mask_statistics
from replay import differences
from evaluate import compare

NAME = "OGLE-LMC-ECL-12946"
OLD = "https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/ecl/phot/I/"
RULES = ["hit","mean_hit","local_hit","both_hit"]


def write(data,key):
    data.to_csv(OUT/(key+".csv"),index=False,float_format="%.15g",lineterminator="\n")


def measure(a,alt,old):
    folder = CACHE/"comparison_first" if alt else LOCAL
    with np.load(folder/(a.visit+"-"+a.ogle+".npz")) as rec:
        z = dict(rec)
    t,f,code,ncal,coverage,n,values,down,_ = cut(z,a.centre)
    groups = bands(t)
    control = z["role"]=="control"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        avg = np.array([np.nanmean(f[m],axis=0) for m in groups])
    avg[~np.isfinite(values)] = np.nan
    mean = mask_statistics(avg,control,1)
    target = np.flatnonzero(z["role"]=="target")
    i = target[0] if len(target) else None
    hit = sd = mean_ok = False
    amplitude = average = scatter = avg_mad = avg_std = np.nan
    pairs = 0
    if i is not None:
        y = f[:,i]
        delta = np.diff(y)
        pairs = np.isfinite(delta).sum()
        if pairs>=10:
            scatter = np.sqrt(np.nanmean(delta**2)/2)/med(y)
        hit = down["pass_3"][i]
        sd = down["pass_sd"][i]
        amplitude,average = down["corrected"][i],mean["corrected"][i]
        mean_ok = mean["pass_sd"][i]
        avg_mad,avg_std = mean["mad"],mean["sd"]
        if a.ogle==NAME and alt and not old and a.phase=="plus":
            report_control(z,t,f,i,control,down,groups)
    assert hit==a.hit and sd==a.sd_hit
    local_ok = sd and amplitude>=5*scatter
    return dict(visit=a.visit,ogle=a.ogle,phase=a.phase,centre=a.centre,det=a.det,
                allocation="controls" if alt else "calibrators",calendar="old" if old else "new",
                status=a.status,median_contrast=amplitude,mean_contrast=average,
                mean_mad=avg_mad,mean_sd=avg_std,pairs=pairs,successive_rms=scatter,
                hit=hit,mean_hit=mean_ok,local_hit=local_ok,both_hit=local_ok and mean_ok)


def report_control(z,t,f,i,control,down,groups):
    good = control & down["usable"]
    assert good.sum()==29
    sel = np.r_[i,np.flatnonzero(control)]
    norm = med(f[:,sel],axis=0)
    rows = []
    for k,j in enumerate(sel):
        rows.append(pd.DataFrame(dict(hour=t,row=z["row"][j],role=z["role"][j],
                                     measurable=down["usable"][j],relative=f[:,j]/norm[k],
                                     band=np.select(groups,["left","middle","right"],"gap"))))
    write(pd.concat(rows,ignore_index=True),"quarter_series")


def stats(x):
    ref = pd.read_csv(HERE/"paired_watches.csv")
    rows = []
    for (visit,order),y in x.groupby(["visit","allocation"]):
        z = y[y.calendar=="new"]
        parent = ref.loc[ref.visit==visit,["ogle","det"]].copy()
        for key in ["old","new"]:
            q = y[(y.calendar==key)&y.phase.isin(["primary","half"])].set_index("ogle")
            assert q.index.is_unique
            for name in ["phase"]+RULES:
                parent[key+"_"+name] = parent.ogle.map(q[name])
        for rule in RULES:
            u = compare(z,z.phase=="primary",z.phase.isin(["minus","plus"]),rule)
            rows.append(dict(visit=visit,allocation=order,rule=rule,test="quarter",
                             reference=u["other_hits"],m=u["m"],updated=u["hits"],n=u["n"],
                             change=u["gain"],low=u["gain_low"],high=u["gain_high"],draws=u["draws"]))
            for mode in ["primary","either"]:
                r = differences(parent,mode,rule,"all",visit)
                rows.append(dict(visit=visit,allocation=order,rule=rule,test=mode,
                                 reference=r["old_hits"],m=r["old_n"],updated=r["new_hits"],n=r["new_n"],
                                 change=r["change"],low=r["change_low"],high=r["change_high"],draws=r["draws"]))
    return pd.DataFrame(rows)


def exception():
    secondary.OGLE_ROWS = get("ecl_ecl.dat",OGLE+"ecl/ecl.dat").read_text().splitlines()
    get("III_"+NAME+".dat",OLD+NAME+".dat")
    get("I-"+NAME+".dat",OGLE+"ecl/phot/I/"+NAME+".dat")
    write(pd.DataFrame(FILES.values()),"quarter_inputs")
    a = pd.read_csv(HERE/"forecasts.csv").query("ogle==@NAME and visit=='late'").iloc[0]
    fits = pd.DataFrame([secondary.model(NAME,a.P,a.T0,old) for old in [True,False]])
    write(fits,"quarter_fits")
    return a,fits


def picture():
    a,fits = exception()
    s = pd.read_csv(OUT/"quarter_series.csv")
    q = pd.read_csv(OUT/"scatter_watches.csv")
    r = q[(q.ogle==NAME)&(q.calendar=="new")&(q.allocation=="controls")].iloc[0]
    ink,teal,red,grey = "#152d45","#007175","#ad4b20","#586b7c"
    fig,axes = plt.subplots(2,1,figsize=(10.5,7.8))
    fig.subplots_adjust(top=.845,bottom=.14,left=.108,right=.963,hspace=.63)
    fig.text(.062,.938,"The one dip in a comparison window",color=ink,fontsize=19,weight="bold")
    fig.text(.062,.89,"OGLE-LMC-ECL-12946    /    Roman F146 • 29–30 November • comparison stars allocated first",color=grey,fontsize=11)
    ax,bx = axes
    u = s[s.role=="target"]
    for left,right in [(-2,-1.25),(-.4,.4),(1.25,2)]:
        ax.axvspan(left,right,fc="#f9ebd9",zorder=0)
    c = s[(s.role=="control")&s.measurable]
    ax.scatter(c.hour,c.relative,color="#93b6bc",alpha=.23,s=4,label="29 local stars")
    ax.scatter(u.hour,u.relative,color=ink,s=14,label="Target")
    for k,group in u[u.band!="gap"].groupby("band"):
        ax.hlines(group.relative.median(),group.hour.min(),group.hour.max(),color=red,lw=2.4)
    ax.set(xlim=(-2.03,2.03),ylabel="Light / watch median",xlabel="Hours from the quarter-orbit prediction")
    ax.set_ylim(bottom=min(.887,ax.get_ylim()[0]))
    ax.legend(frameon=False,ncol=2,fontsize=9,loc="lower left",markerscale=1.3)
    ax.set_title(f"Band medians in orange give a {100*r.median_contrast:.1f}% drop. Band means give {100*r.mean_contrast:.1f}%.",
                 fontsize=11,loc="left",color=ink,pad=9)
    for old,col,label,marker in [(True,teal,"OGLE-III","o"),(False,ink,"OGLE-IV","^")]:
        _,v = load(NAME,old)
        phase = ((v[:,0]-a.T0)/a.P+.10)%1-.10
        f = 10**(-.4*(v[:,1]-a.I))
        bx.errorbar(phase,f,yerr=.4*np.log(10)*v[:,2]*f,fmt=marker,ls="none",color=col,
                    alpha=.65,elinewidth=.55,ms=3.3,label=label)
    bx.axvspan(.25-2/(24*a.P),.25+2/(24*a.P),color="#f9ebd9",zorder=0,label="Roman watch")
    bx.axvline(.5,ls=":",color=grey,lw=1.2,label="Half orbit")
    bx.set(ylabel="Light / catalogue maximum",xlabel="Fraction of one orbit from the published primary",xlim=(-.1,.9))
    bx.set_title("Earlier optical observations put the second dip near 0.44 of an orbit.",loc="left",fontsize=11,color=ink,pad=9)
    bx.set_ylim(bottom=min(.905,bx.get_ylim()[0]))
    bx.legend(loc="lower right",frameon=False,ncol=2,fontsize=9)
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.tick_params(colors=grey)
    fig.text(.06,.039,"All points are individual measurements. The sparse OGLE-IV fit fails the stability rule. The comparison watch still counts.",
             color=grey,fontsize=10)
    fig.savefig(OUT/"quarter.png",dpi=150)
    plt.close(fig)


def main():
    rows = []
    for v in ["early","late"]:
        for alt in [False,True]:
            for old in [False,True]:
                file = ("swap_" if alt else "")+("older_" if old else "")+"direct_"+v+".csv"
                for a in pd.read_csv(HERE/file).itertuples():
                    rows.append(measure(a,alt,old))
    x = pd.DataFrame(rows)
    assert len(x)==2*(70+410+34+162)
    write(x,"scatter_watches")
    tests = stats(x)
    write(tests,"scatter_tests")
    picture()
    print(tests[tests.test!="quarter"].round(3).to_string(index=False))
    print(x[x.ogle==NAME].round(5).to_string(index=False))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--preview",action="store_true")
    OUT = CACHE/"stress" if parser.parse_args().preview else HERE
    OUT.mkdir(exist_ok=True)
    main()
