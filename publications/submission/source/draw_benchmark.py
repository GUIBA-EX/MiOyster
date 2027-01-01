"""Manuscript comparison charts, drawn directly from the supplementary data."""
from mioyster_data import base,out,read,Counter,defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from pathlib import Path
import math
for path in Path('/System/Library/Fonts/Supplemental').glob('Arial*.ttf'):
    font_manager.fontManager.addfont(str(path))
plt.rcParams.update({'font.family':['Arial','DejaVu Sans'],'font.size':8.5,'pdf.fonttype':42,'axes.linewidth':.65})
D={r['assay']:r for r in read(out/'S24_benchmark.tsv') if r['panel']=='main'}
common=defaultdict(Counter)
for r in read(out/'S30_oyster_windows.tsv'):
    if int(r['common']):
        for key in ['exact','wc1','wc2']:common[r['assay']][key]+=int(r[key])
        common[r['assay']]['n']+=1
own={'16S-S','16S-SD','COI-SD','COI-LD'}
colors=['#24658C','#D58626','#914779']
ink='#192634'
def save(fig,k):
    for ext,dpi in [('png',350),('pdf',300),('tif',600)]:
        fig.savefig(base/'figures'/(k+'.'+ext),dpi=dpi,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tif' else {}))
    plt.close(fig)
fig=plt.figure(figsize=(7.0,4.45))
for col,(left,w,title) in enumerate([(.166,.204,'Mitogenomes'),(.456,.19,'Shared windows'),(.745,.188,'Non-targets')]):
    ax=fig.add_axes([left,.113,w,.732])
    ax.set_ylim(13.05,-.72)
    ax.set_yticks([])
    ax.set_title('ABC'[col]+'   '+title,fontsize=9.5,loc='left',weight='bold',pad=9)
    ax.spines[['top','right','left']].set_visible(False)
    ax.tick_params(axis='x',labelsize=7.5,length=2,pad=3)
    ax.axhline(5.05,color='#a7b4bc',lw=.65,clip_on=False,xmin=-.76 if col==0 else -.4,xmax=1.3)
    if col<2:
        ax.set_xlim(-.045,1.045)
        ax.set_xticks([0,.5,1],['0','50','100'])
        ax.set_xlabel('Matched (%)',fontsize=8.5)
    else:
        ax.set_xlim(-.12,4.8)
        ax.set_xticks([math.log10(x+1) for x in [0,10,100,1000,10000]],['0','10','100','1k','10k'])
        ax.set_xlabel('Records',fontsize=8.5)
    ax.grid(axis='x',lw=.4,color='#d5dce0')
    for j,(a,r) in enumerate(D.items()):
        y=j+1 if j>=5 else j
        if not col:
            ax.text(-.086,y,a,ha='right',va='center',fontsize=8.25,color=ink,weight='bold' if a in own else 'normal')
        if col==1 and a not in common:
            ax.text(.5,y,'—',ha='center',va='center',color='#8b969e',bbox=dict(fc='white',ec='none',pad=0))
            continue
        if col<2:
            xs=[int(r['core_'+k])/43 if not col else common[a][k]/common[a]['n'] for k in ['exact','wc1','wc2']]
            ax.plot(xs,[y-.2,y,y+.2],lw=.7,color='#879098')
            for k,x in enumerate(xs):ax.plot(x,y+(k-1)*.2,marker='o^s'[k],ms=4.6,color=colors[k],mec='#101820',mew=.35,clip_on=False)
            value=int(r['core_wc2']) if not col else common[a]['wc2']
        else:
            value=int(r['bg_wc2'])
            ax.barh(y,math.log10(1+value),height=.39,color=colors[2],zorder=3)
        ax.text(1.05,y,f'{value:,}',transform=ax.get_yaxis_transform(),va='center',ha='left',color=ink,fontsize=7.8)
fig.legend(handles=[Line2D([],[],color=c,marker=m,ms=5.5,ls='',mec='black',mew=.45,label=l) for c,m,l in zip(colors,'o^s',['Exact','≤1 mismatch','≤2 mismatches'])],ncol=3,loc='upper center',frameon=False,fontsize=9.1)
save(fig,'Fig5')
lookup={(r['assay'],r['label']):r for r in read(out/'S28_benchmark_labels.tsv')}
fig=plt.figure(figsize=(7.1,8.2))
cmap=LinearSegmentedColormap.from_list('fraction',['#f4f7f9','#b7e0dc','#67b8b8','#247e90','#123b61'])
bar=fig.colorbar(ScalarMappable(norm=Normalize(0,100),cmap=cmap),cax=fig.add_axes([.55,.965,.425,.016]),orientation='horizontal',ticks=[0,25,50,75,100])
bar.ax.xaxis.set_major_formatter('{x:.0f}%')
bar.ax.tick_params(length=0,pad=2,labelsize=8)
bar.outline.set_visible(False)
fig.text(.01,.965,'Target records matched by label',weight='bold',fontsize=11,color=ink)
for g,top in [('16S',.926),('COI',.462)]:
    names=[a for a in D if D[a]['marker']==g]
    labels=sorted(lab for a,lab in lookup if a==names[0])
    ax=fig.add_axes([0,top-.432,1,.432])
    ax.set(xlim=(0,180),ylim=(len(labels)+3.5,-.25))
    ax.axis('off')
    ax.text(1,.5,('A   ' if g=='16S' else 'B   ')+g,fontsize=11,weight='bold',color=ink)
    ax.text(1,1.8,'Label',weight='bold',color=ink)
    ax.text(37,1.8,'n',ha='right',weight='bold',color=ink)
    dx=139/len(names)
    for j,a in enumerate(names):
        x=39.5+dx*(.5+j)
        ax.text(x,1.8,a,ha='center',weight='bold' if a in own else 'normal',fontsize=7.5,color=ink)
        for i,lab in enumerate(labels+['All records']):
            total=i==len(labels)
            y=i+2.8
            n=int(D[a]['records'] if total else lookup[a,lab]['records'])
            hits=int(D[a]['target_wc2'] if total else lookup[a,lab]['wc2'])
            if j==0:
                kw=dict(va='center',fontsize=8.4,color=ink,weight='bold' if total else 'normal')
                ax.text(1,y,lab if total else lab[0]+'. '+lab.split()[1],style='normal' if total else 'italic',**kw)
                ax.text(37,y,f'{n:,}',ha='right',**kw)
            ax.add_patch(Rectangle((x-dx/2+.25,y-.475),dx-.5,.95,fc=cmap(hits/n),ec='none'))
            ax.text(x,y,f'{hits:,}',ha='center',va='center',color='white' if hits/n>=.71 else ink,weight='bold' if total else 'normal',fontsize=8.25)
save(fig,'FigS2')
