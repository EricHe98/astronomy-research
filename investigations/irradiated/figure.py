"""Coverage and clock screening only. No target light curves."""
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.patches import Rectangle

HERE=Path(__file__).resolve().parent


def main():
    a=pd.read_csv(HERE/"sample.csv").set_index("key")
    m=pd.read_csv(HERE/"matches.csv").set_index("key")
    order=["TIC271164763","TIC360026652","TIC137306463","TIC428683815","TIC396004353","TIC259864042","TIC425064757"]
    a=a.loc[order]
    ink="#173348"
    grey="#526d7f"
    f=plt.figure(figsize=(12,6.3))
    f.text(.055,.915,"Only the original binary has repeated Roman visits",weight="bold",fontsize=19,color=ink)
    f.text(.055,.85,"152 distinct catalogue positions   /   7 have Roman imaging or pass the optical timing screen",color=grey,fontsize=12)
    grid=f.add_gridspec(1,3,left=.247,right=.96,bottom=.2,top=.725,width_ratios=[1.2,1,1.3],wspace=.19)
    names=["Kepler-451","J194649+395937","KBS 13","EC 11575−1845","EVR-CB-0003","EC 02406−6908","AA Dor"]
    for j,heading in enumerate(["Roman visits","TESS clock screen","NEOWISE seasons"]):
        ax=f.add_subplot(grid[j])
        ax.set_ylim(6.6,-.55)
        ax.set_xlim(0,1)
        ax.set_axis_off()
        ax.set_title(heading,weight="bold",color=ink,pad=10,fontsize=12)
        for k,key in enumerate(order):
            if j==0:
                ax.text(-.06,k,names[k],ha="right",va="center",color=ink,weight="bold" if not k else "normal",fontsize=11)
            value=int([a.loc[key].blocks,a.loc[key].clock_screen,m.loc[key].epochs][j])
            active=[value>=2,value==1,value>=10][j]
            if j==1:
                label="Pass" if active else ("Too uncertain" if k==0 else "No entry")
            else:
                label=str(value)
            ax.add_patch(Rectangle((.02,k-.403),.96,.806,color="#d8eee8" if active else "#edf1f3",ec="none"))
            ax.text(.5,k,label,ha="center",va="center",fontsize=11,color="#005e50" if active else grey,weight="bold" if active else "normal")
    f.text(.055,.12,"The seven rows use the same cuts. Kepler-451 has a more precise published clock outside this TESS catalogue.",color=ink,fontsize=10.7)
    f.text(.055,.071,"Green marks ≥2 Roman visits, a usable catalogue clock or ≥10 NEOWISE seasons. Matching a position does not guarantee usable flux.",color=grey,fontsize=10)
    f.savefig(HERE/"coverage.png",dpi=170)
    plt.close(f)


if __name__=="__main__":
    main()
