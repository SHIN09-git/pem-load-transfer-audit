"""Step curves of necessary model discrepancy, not statistical survival estimates."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, PercentFormatter
import numpy as np

from summary import read, RESULTS


def main():
    rows = read("distances")
    palette = [("PtC","Pt/C","#9D3629","-"),("PtBlack","PtBlack","#205588","--"),
               ("PtNano","PtNano","#007354","-."),("Reference","Reference","#744590",":")]
    fig,(a,b) = plt.subplots(1,2,figsize=(11,4.6),sharey=True)
    fig.subplots_adjust(left=.09,right=.98,bottom=.20,top=.76,wspace=.12)
    for ax,phase,title in [(a,"GEIS_12A","A    12 A"),(b,"GEIS_1A","B    1 A")]:
        ax.set(xscale="log",xlim=(.01,1),ylim=(-2,102))
        ax.set_title(title,loc="left",weight="bold",pad=10,fontsize=13)
        ax.set_xlabel("Allowed deviation per component (mΩ)",labelpad=8)
        ax.set_xticks([.01,.025,.05,.1,.25,.5,1],["0.01","0.025","0.05","0.1","0.25","0.5","1"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_major_formatter(PercentFormatter(decimals=0))
        ax.tick_params(axis="both",which="both",length=0,pad=6)
        ax.grid(axis="y",color="#d7e1e8")
        ax.axvline(.1,lw=1.3,color="#7c8993",zorder=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for key,name,color,style in palette:
            data = [r for r in rows if (r["mea"],r["phase"])==(key,phase)]
            n = len(data)
            assert n==138
            vals = np.r_[.01,sorted(float(r["lower_mohm"]) for r in data),1]
            pct = np.r_[np.arange(n,-1,-1)*100/n,0]
            ax.step(vals,pct,where="post",lw=2,color=color,ls=style,label=name)
            below = sum(float(r["upper_mohm"])<=.1 for r in data)
            above = sum(float(r["lower_mohm"])>.1 for r in data)
            assert below+above==n
            ax.scatter([.1],[above*100/n],s=28,c=color,zorder=4)
    a.set_ylabel("Scans above the allowance",labelpad=8)
    fig.legend(*a.get_legend_handles_labels(),loc="upper center",ncols=4,fontsize=11,
               bbox_to_anchor=(.52,.99),frameon=False,handlelength=3.)
    fig.savefig(RESULTS/"exceedance.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    main()
