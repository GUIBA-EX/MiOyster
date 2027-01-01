"""Render MiOyster insert identity and label-specific coverage from the archived tables."""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np

FONT_DIR = Path('/System/Library/Fonts/Supplemental')
for font_path in FONT_DIR.glob('Arial*.ttf'):
    font_manager.fontManager.addfont(str(font_path))
FONT = 'Arial' if (FONT_DIR/'Arial.ttf').exists() else 'DejaVu Sans'
mpl.rcParams.update({'font.family': FONT, 'font.size': 10,
                     'pdf.fonttype': 42, 'ps.fonttype': 42,
                     'savefig.facecolor': 'white'})
INK = '#142a40'
SECONDARY = '#536276'
from mioyster_data import base,read,out as data,name
out=base/'figures'
def save(fig, out, name):
    fig.savefig(out/(name+'.pdf'), dpi=600, metadata={'CreationDate': None})
    fig.savefig(out/(name+'.png'), dpi=350)
    fig.savefig(out/(name+'.tif'), dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)


def assay_panels(src):
    for a,label in [('16S-A6','16S-S / 16S-SD'),('S303','COI-SD'),('L207','COI-LD')]:
        for g in ['Crassostrea','Magallana']:
            subset=[r for r in read(data/'S20_identity_panel.tsv') if r['assay']==name(a) and r['label'].split()[0]==g]
            arr=np.array([list(r['aligned']) for r in subset])
            matrix=[]
            for query in arr:
                valid=(arr!='-')&(query!='-')
                matrix.append(((arr==query)&valid).sum(axis=1)/valid.sum(axis=1))
            pct=np.array(matrix)*100
            assert np.allclose(pct,pct.T)
            yield label+'   '+g,subset,pct
def draw_genus(fig, data, left, top, side, enlarged=False):
    """Draw a square matrix and its own scale. Dimensions are in millimetres."""
    width, height = fig.get_size_inches()*25.4
    order, subset, matrix = data
    lower_edge = 1-(top+side)/height
    ax = fig.add_axes([left/width, lower_edge, side/width, side/height])
    img = ax.imshow(matrix, vmin=50, vmax=100, cmap='plasma', interpolation='nearest')
    ticks=list(range(len(subset)))
    labels=[r['label'].split()[1] for r in subset]
    size=14 if enlarged else 9.5
    ax.set_yticks(ticks,labels,fontsize=size,fontstyle='italic')
    ax.set_xticks(ticks,labels,rotation=90,fontsize=size,fontstyle='italic')
    ax.tick_params(length=5 if enlarged else 3, pad=4 if enlarged else 3)
    ax.set_title(f'{order} (n = {len(subset)})', fontsize=21 if enlarged else 14,
                 color=INK, pad=10 if enlarged else 5)
    gap, bar_width = (4.8, 5) if enlarged else (2.1, 3)
    cax = fig.add_axes([(left+side+gap)/width, lower_edge, bar_width/width, side/height])
    bar = fig.colorbar(img, cax=cax, orientation='vertical', ticks=[50, 60, 70, 80, 90, 100])
    bar.ax.yaxis.set_major_formatter('{x:.0f}%')
    bar.ax.tick_params(labelsize=15.5 if enlarged else 10.25,
                       length=5 if enlarged else 3, pad=4 if enlarged else 3)
    bar.outline.set_linewidth(.75)
    if enlarged:
        bar.set_label('Pairwise identity', fontsize=15, labelpad=5)


def identity_figure(src):
    """Full-width A3 figure with six identically scaled primer and genus panels."""
    fig = plt.figure(figsize=(269/25.4, 366/25.4))
    for panel, data in enumerate(assay_panels(src)):
        left = [32, 166][panel % 2]
        top = [8, 131.25, 247.6][panel // 2]
        draw_genus(fig, data, left, top, 85.5)
    return fig


def genus_page(data):
    fig = plt.figure(figsize=(269/25.4, 256/25.4))
    draw_genus(fig, data, 53, 19.5, 180, enlarged=True)
    return fig


def genus_pages(src, path):
    """Provide a large, separately readable page for each of the six panels."""
    with PdfPages(path, metadata={'CreationDate': None,
                                  'Title': 'MiOyster insert identity by genus'}) as pages:
        for data in assay_panels(src):
            fig = genus_page(data)
            pages.savefig(fig, dpi=350)
            plt.close(fig)



def coverage_figure():
    records={(r['design'],r['label']):r for r in read(data/'S2_labels.tsv') if r['group']=='target'}
    labels=sorted({k[1] for k in records})
    assays=[name(k) for k in ['16S-A5','16S-A6','S303','L207']]
    for a in assays:
        records[a,'ALL']={q:sum(int(records[a,o][q]) for o in labels if (a,o) in records) for q in ['evaluable','exact','WC1','WC2']}
    width,height=174,217
    fig=plt.figure(figsize=(width/25.4,height/25.4))
    scale=LinearSegmentedColormap.from_list('match',['#f4f7f9','#b7e0dc','#67b8b8','#247e90','#123b61'])
    fig.text(1.5/width,1-5.2/height,'Records matched by label',va='center',weight='bold',fontsize=14,color=INK)
    legend=fig.add_axes([103/width,1-5.15/height,66/width,3.55/height])
    bar=fig.colorbar(ScalarMappable(norm=Normalize(0,100),cmap=scale),cax=legend,orientation='horizontal',ticks=[0,25,50,75,100])
    bar.ax.xaxis.set_major_formatter('{x:.0f}%')
    bar.ax.tick_params(length=0,labelsize=9.5,colors=SECONDARY,pad=2)
    bar.outline.set_visible(False)
    centres=[1.5,40,56,74,90,108,124,142,158]
    for k,title in enumerate(['Exact matches','≤1 mismatch per primer','≤2 mismatches per primer']):
        ax=fig.add_axes([0,1-(12.25+68*k+67.5)/height,1,67.5/height])
        ax.set(xlim=(0,width),ylim=(67.5,0))
        ax.set_axis_off()
        ax.text(1.5,3,'ABC'[k]+'   '+title,va='center',weight='bold',color=INK,fontsize=11)
        for j,(x,v) in enumerate(zip(centres,['Label','n','16S-S','n','16S-SD','n','COI-SD','n','COI-LD'])):
            ax.text(x,8.7,v,ha='center' if j else 'left',va='center',fontsize=8,color=INK,weight='bold')
        for i,lab in enumerate(labels+['ALL']):
            y=12.75+i*2.94;allrow=lab=='ALL';wt='bold' if allrow else 'normal'
            ax.text(1.5,y,'All records' if allrow else lab[0]+'. '+lab.split()[1],va='center',color=INK,fontsize=7.7,fontstyle='normal' if allrow else 'italic',weight=wt)
            for j,a in enumerate(assays):
                pos=centres[2*j+1];x=centres[2*j+2]
                if (a,lab) not in records:
                    for u in [pos,x]:ax.text(u,y,'–',ha='center',va='center',color=SECONDARY,fontsize=7)
                    continue
                r=records[a,lab];n=int(r['evaluable']);value=100*int(r[['exact','WC1','WC2'][k]])/n
                ax.text(pos,y,str(n),ha='center',va='center',color=SECONDARY,weight=wt,fontsize=7.5)
                ax.add_patch(Rectangle((x-9.25,y-1.36),18.5,2.72,linewidth=0,facecolor=scale(value/100)))
                ax.text(x,y,f'{value:.1f}'.removesuffix('.0'),ha='center',va='center',weight=wt,fontsize=7.4,color='white' if value>=72 else '#0b2133')
    return fig
save(identity_figure(data),out,'Fig4')
genus_pages(data,out/'Fig4_by_genus.pdf')
save(coverage_figure(),out,'FigS1')
