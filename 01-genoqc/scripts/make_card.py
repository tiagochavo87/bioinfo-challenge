# Gera docs/img/genoqc_card.png (cartão de resultados da E. coli; valores fixos do relatório). Rode a partir da raiz do desafio.
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
import matplotlib.image as mpimg
plt.rcParams["font.family"]="DejaVu Sans"
BG="#f5f0ff"; P="#5b3fa8"; P2="#8b6fd6"; INK="#1f1440"; MUT="#6b5b95"
fig=plt.figure(figsize=(12,6.75),dpi=150); fig.patch.set_facecolor(BG)
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,120); ax.set_ylim(0,67.5); ax.axis("off")
def box(x,y,w,h,fc="white",ec="#d9ccf5",r=1.6,lw=1.2):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f"round,pad=0,rounding_size={r}",fc=fc,ec=ec,lw=lw))
# header
box(4,58,22,5.5,fc="#e6dcff",ec="none",r=2.7)
ax.text(15,60.75,"PROJETO 01 / 10",ha="center",va="center",fontsize=12,color=P,fontweight="bold")
ax.text(4,51.5,"GenoQC",fontsize=38,fontweight="bold",color=INK,va="center")
ax.text(37,51.2,"Genome Quality Control",fontsize=17,color=P,va="center",style="italic")
ax.text(4,45.5,"Escherichia coli K-12 MG1655  ·  NC_000913.3  ·  genoma completo",fontsize=12.5,color=MUT,va="center")
# DNA helix decoration
import numpy as np
t=np.linspace(0,4*np.pi,200); xs=104+3.2*np.sin(t); xs2=104-3.2*np.sin(t); ys=44+t*1.45
ax.plot(xs,ys,color=P2,lw=3,alpha=.8); ax.plot(xs2,ys,color="#c9b6f5",lw=3,alpha=.9)
for k in range(0,200,12): ax.plot([xs[k],xs2[k]],[ys[k],ys[k]],color="#b9a3ee",lw=1.5)
# tiles
tiles=[("4,64 Mb","tamanho do genoma",P),("50,79 %","conteúdo GC",P),("0","bases N / ambíguas",P),("PASS","veredito de QC","#2a9d8f")]
for i,(v,l,c) in enumerate(tiles):
    x=4+i*28.5; box(x,28,26,13)
    ax.add_patch(FancyBboxPatch((x,39.6),26,1.4,boxstyle="round,pad=0,rounding_size=0.7",fc=c,ec="none"))
    ax.text(x+13,35.2,v,ha="center",va="center",fontsize=26,fontweight="bold",color=c)
    ax.text(x+13,30.6,l,ha="center",va="center",fontsize=11,color=MUT)
# skew panel
box(4,3,70,22.5)
img=mpimg.imread("01-genoqc/docs/img/ecoli_windows.png")
h=img.shape[0]; crop=img[int(h*0.655):int(h*0.985),:]
iax=fig.add_axes([0.045,0.06,0.57,0.305]); iax.imshow(crop); iax.axis("off")
# findings
box(76.5,3,39.5,22.5,fc="#efe8ff")
ax.text(79,22.4,"Destaques biológicos",fontsize=13.5,fontweight="bold",color=INK)
items=["oriC estimado: 3,93 Mb (real ≈ 3,92 Mb)","terminus estimado: 1,55 Mb (região ter)",
       "227 janelas de GC atípico (2,45%)","→ coincidem com profagos crípticos:","   DLP12, e14, Qin, CPS-53, CP4-57",
       "CpG o/e = 1,16 (sem depleção de CpG)"]
for j,s in enumerate(items):
    ax.text(79,18.6-j*2.75,("• " if not s.startswith(("→","   ")) else "")+s,fontsize=10.6,color=INK)
ax.text(116,0.8,"Python · Biopython · NumPy · pandas · SciPy · matplotlib",ha="right",fontsize=9,color=MUT)
fig.savefig("01-genoqc/docs/img/genoqc_card.png",facecolor=BG)
