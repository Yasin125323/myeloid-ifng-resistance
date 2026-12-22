import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import os
out=os.path.dirname(os.path.abspath(__file__))
fig, ax = plt.subplots(figsize=(12,7.2), dpi=300)
ax.set_xlim(0,12); ax.set_ylim(0,7.2); ax.axis("off")
NAVY="#0b2a4a"; TEAL="#0e7c86"; LIGHT="#e8f3f5"; AMBER="#fff3e0"; GREY="#5a6b7a"; RED="#b23a48"
def box(x,y,w,h,title,body,face="white",edge=TEAL,tc=NAVY):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.08,rounding_size=0.18",facecolor=face,edgecolor=edge,lw=1.6))
    ax.text(x+w/2,y+h-0.42,title,ha="center",va="center",fontsize=11,weight="bold",color=tc,wrap=True)
    ax.text(x+w/2,y+h/2-0.35,body,ha="center",va="center",fontsize=9.2,color="#223140",linespacing=1.45)
def arrow(x1,y1,x2,y2):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=16,color=NAVY,lw=1.8,shrinkA=2,shrinkB=2))
ax.text(6,6.95,"Cell-type-resolved IFN-γ signaling in melanoma immunotherapy resistance",ha="center",fontsize=14,weight="bold",color=NAVY)
ax.text(6,6.58,"Discovery in single-cell data, tested in bulk data — and why the bulk signal is masked",ha="center",fontsize=10,color=GREY)
box(0.3,4.55,3.5,1.65,"1  DISCOVERY  ·  GSE120575","16,291 CD45+ single cells\n48 tumor samples\nanti-PD-1 / anti-CTLA-4",LIGHT)
box(4.25,4.55,3.5,1.65,"2  MYELOID GATING","18-gene myeloid vs 12-gene\nlymphoid score\n1,728 myeloid-enriched cells","white")
box(8.2,4.55,3.5,1.65,"3  PSEUDOBULK + PATHWAYS","33 samples (≥10 myeloid cells)\nlimma, patient-blocked\nfgsea Hallmark",LIGHT)
arrow(3.85,5.38,4.2,5.38); arrow(7.8,5.38,8.15,5.38)
box(8.2,2.55,3.5,1.55,"KEY RESULT","IFN-γ response enriched in\nnon-responder myeloid cells\nNES = 2.835, padj = 1.22×10⁻²²",AMBER,RED,RED)
box(4.25,2.55,3.5,1.55,"4  BULK TEST  ·  GSE91061","49 pre-treatment samples\n39 non-responders / 10 responders\np = 0.398, AUC = 0.59","white")
box(0.3,2.55,3.5,1.55,"5  WHY BULK MISSES IT","Bulk IFN-γ tracks T cells\nr = 0.872 vs myeloid r = 0.771\nT-cell β = 0.335, myeloid β = 0.131",LIGHT)
arrow(9.95,4.5,9.95,4.15); arrow(8.15,3.32,7.8,3.32); arrow(4.2,3.32,3.85,3.32)
ax.add_patch(FancyBboxPatch((1.6,0.75),8.8,1.25,boxstyle="round,pad=0.08,rounding_size=0.18",facecolor=NAVY,edgecolor=NAVY))
ax.text(6,1.68,"Conclusion",ha="center",fontsize=11,weight="bold",color="white")
ax.text(6,1.15,"Chronic myeloid IFN-γ marks resistance, but T-cell-inflamed bulk profiles dilute and confound it.\nCell-type-resolved scoring is required.",ha="center",fontsize=9.5,color="white",linespacing=1.4)
ax.text(6,0.35,"Muhammad Yasin · BioVerse   |   Code: github.com/Yasin125323/myeloid-ifng-resistance   |   DOI: 10.5281/zenodo.25531783",ha="center",fontsize=8,color=GREY)
plt.tight_layout(pad=0.4)
fig.savefig(os.path.join(out,"../figures/Figure1.png"),bbox_inches="tight")
fig.savefig(os.path.join(out,"../figures/Figure1.pdf"),bbox_inches="tight")
print("done")
