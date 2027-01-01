from pathlib import Path
import csv,shutil
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image

arial=Path('/System/Library/Fonts/Supplemental/Arial.ttf')
if arial.exists(): font_manager.fontManager.addfont(str(arial))
plt.rcParams.update({'font.family':('Arial' if arial.exists() else 'DejaVu Sans'),'font.size':8.4,'axes.titlesize':9.5,
                     'axes.labelsize':8.4,'xtick.labelsize':8,'ytick.labelsize':8,
                     'legend.fontsize':8,'pdf.fonttype':42,'ps.fonttype':42,'hatch.linewidth':0.65})
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle, Patch

import sys
from mioyster_data import base,read,out as data
out=base/'figures'
def draw(gene,name,first,last,coordinate_rows):
    rows=[r for r in read(data/'S19_windows.tsv') if r['marker']==gene]
    panel=[dict(accession=r['midori_id'],organism=r['label'],order=r['label'].split()[0]) for r in rows]
    alignment={r['midori_id']:r['projection'] for r in rows}
    chosen=sorted([t for t,r in zip(panel,rows) if r['displayed']=='1'],key=lambda r:(r['organism'],r['accession']))
    order_names=['Crassostrea','Magallana']
    coords=list(range(1-first,last+1-first))
    left,right=0,last-first+1
    reference='A'*right
    allarr=np.array([list(alignment[r['accession']][left:right]) for r in panel])
    freq={base:(allarr==base).mean(axis=0) for base in 'ACGT'}
    shown=np.array([list(alignment[r['accession']][left:right]) for r in chosen])
    # Use one column per reference position so all coordinate ticks are equidistant.
    keep=np.array([c!='-' for c in reference[left:right]])
    shown=shown[:,keep]
    freq={b:v[keep] for b,v in freq.items()}
    offset=keep.cumsum()-1
    coords=[left+int(offset[v-left]) if left<=v<right else v for v in coords]

    values=np.full(shown.shape,4)
    for i,row in enumerate(shown):
        for j,base in enumerate(row):
            if base in freq:
                f=freq[base][j]
                values[i,j]=0 if f==1 else 1 if f>=.8 else 2 if f>=.6 else 3
    # Group headers create breathing room without changing the alignment columns.
    display_rows=[]
    labels=[]
    row_records=[]
    header_rows=[]
    source_index=0
    for order in order_names:
        header_rows.append(len(display_rows))
        display_rows.append(np.full(values.shape[1],4))
        labels.append(order)
        row_records.append(None)
        for record in [r for r in chosen if r['order']==order]:
            display_rows.append(values[source_index])
            labels.append(record['organism'])
            row_records.append(record)
            source_index+=1
    fig=plt.figure(figsize=(210/25.4,297/25.4))
    grid=fig.add_gridspec(2,1,height_ratios=[2.8,14],hspace=.06)
    top=fig.add_subplot(grid[0])
    ax=fig.add_subplot(grid[1])
    fig.subplots_adjust(left=.265,right=.985,top=.97,bottom=.10)
    colors=['#151515','#783789','#ed5260','#faf5a0','#ffffff']
    ax.imshow(display_rows,cmap=ListedColormap(colors),vmin=0,vmax=4,aspect='auto',interpolation='nearest')
    ax.set_yticks([])
    label_x=(.018-.265)/(.985-.265)
    for index,label in enumerate(labels):
        if index in header_rows:
            ax.axhspan(index-.5,index+.5,xmin=label_x,xmax=1,color='#f2f4f5',lw=0,clip_on=False)
            ax.text(label_x,index,label,transform=ax.get_yaxis_transform(),ha='left',va='center',
                    fontsize=10,fontweight='bold',color='#20262b',clip_on=False)
        else:
            record=row_records[index]
            ax.text(label_x,index-.18,label,transform=ax.get_yaxis_transform(),ha='left',va='center',
                    fontsize=8.3,fontstyle='italic',color='#20262b',clip_on=False)
            ax.text(label_x,index+.23,'.'.join(record['accession'].split('.')[:2]),transform=ax.get_yaxis_transform(),ha='left',va='center',
                    fontsize=6.8,color='#69747b',clip_on=False)
    ticks=list(range(17530,17720,20) if gene=='16S' else range(150,541,50))
    ax.set_xticks([coords[x-1]-left for x in ticks],ticks,fontsize=9)
    ax.tick_params(axis='x',length=3,color='#a8afb5')
    ax.set_xlabel('16S position on NC_001276.1 (1-based)' if gene=='16S' else 'COI coding position on KJ855241.1 (1-based)',fontsize=10,labelpad=9)
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color('#a8afb5')
    ax.spines['bottom'].set_linewidth(.6)
    top.set_xlim(ax.get_xlim())
    top.set_ylim(-.55,3.7)
    for y,record in zip(np.linspace(2.85,.40,len(coordinate_rows)),coordinate_rows):
        label,a,b,c,d=record
        top.plot([coords[a-1]-left,coords[d-1]-left],[y,y],color='#c9d9b8',lw=1.4,zorder=1)
        for u,v,col,direction in [(a,b,'#165b3a','F'),(d,c,'#81b54c','R')]:
            x0,x1=coords[u-1]-left,coords[v-1]-left
            top.arrow(x0,y,x1-x0,0,width=.078,head_width=.226,
                      head_length=min(abs(x1-x0)*.58,4.5*int(keep.sum())/429),
                      length_includes_head=True,color=col,lw=0,zorder=2)
            top.text((coords[u-1]+coords[v-1])/2-left,y+.20,direction,
                     ha='center',fontsize=9,fontweight='bold',color=col)
        top.text((coords[b-1]+coords[c-1])/2-left,y+.15,f'{d-a+1} bp',
                 ha='center',fontsize=9,color='#56616a')
    top.set_yticks(np.linspace(2.85,.40,len(coordinate_rows)),[r[0] for r in coordinate_rows],fontsize=11,fontweight='bold')
    top.set_xticks([])
    top.spines[:].set_visible(False)
    top.tick_params(length=0,pad=7)
    fig.legend(handles=[Patch(facecolor=c,edgecolor='#aab0b4' if i==4 else 'none',
                             linewidth=.5,label=l)
                        for i,(c,l) in enumerate(zip(colors,['100%','80–<100%','60–<80%','<60%','Gap / ambiguous']))],
               loc='lower center',bbox_to_anchor=(.5,.015),ncol=5,frameon=False,
               fontsize=8.5,title='Nucleotide frequency across the reference panel',
               title_fontsize=10,handlelength=1.4,columnspacing=1.3)

    fig.canvas.draw()
    assert all(t.get_window_extent().x1 < ax.bbox.x0-2 for t in ax.texts)
    fig.savefig(out/(name+'.pdf'),format='pdf',dpi=600,metadata={'Title':gene+' primer positions and nucleotide frequencies'})
    fig.savefig(out/(name+'.png'),dpi=400)
    plt.close(fig)

draw('16S','Fig1',17520,17720,[('SD v1',17546,17566,17689,17707),('S',17547,17566,17672,17694),('SD',17550,17566,17672,17692)])
draw('COI','Fig2',150,540,[('SD',370,389,496,512),('LD',178,197,445,461)])
