"""Render MiOyster coverage and non-target matches from the archived tables."""
from pathlib import Path
import sys,csv,math
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import font_manager
from mioyster_data import base,read,out as data,name
out=base/'figures'
for p in Path('/System/Library/Fonts/Supplemental').glob('Arial*.ttf'):font_manager.fontManager.addfont(str(p))
font='Arial' if Path('/System/Library/Fonts/Supplemental/Arial.ttf').exists() else 'DejaVu Sans'
mpl.rcParams.update({'font.family':font,'font.size':9,'axes.linewidth':.65,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'xtick.major.size':3,'xtick.major.width':.65,'ytick.major.width':.65,'ytick.major.size':3,'xtick.labelsize':8.3,'ytick.labelsize':8.3,'legend.fontsize':8.7,'axes.labelpad':6})
D={r['design']:r for r in read(data/'S1_assays.tsv')}
form=['16S-S','16S-SD','COI-SD','COI-LD','SD-alt','LD-alt']
rows=[D[name(k)] for k in ['16S-A5','16S-A6','S303','L207','S111','L111']]
targets={(a,k):100*int(r['target_'+s])/int(r['target_evaluable']) for a,r in zip(form,rows) for k,s in enumerate(['exact','WC1','WC2'])}
bg={(a,k):int(r['background_'+s]) for a,r in zip(form,rows) for k,s in enumerate(['exact','WC1','WC2'])}
fig,axes=plt.subplots(1,2,figsize=(7.09,3.2))
fig.subplots_adjust(left=.089,right=.981,top=.813,bottom=.164,wspace=.395)
colors=['#24658C','#D58626','#914779']
for col,(a,values) in enumerate(zip(axes,[targets,bg])):
    a.text(-.205 if not col else -.275,1.111,'AB'[col],weight='bold',fontsize=12,transform=a.transAxes)
    a.set_xticks(range(len(form)),form,fontsize=7.1,rotation=23,ha='right')
    a.set_xlim(-.53,len(form)-.47)
    a.set_axisbelow(True)
    a.grid(axis='y',lw=.4,color='#dadada')
    if col==0:
        a.set_ylabel('Target records matched (%)')
        a.set_yticks([0,20,40,60,80,100])
        a.set_ylim(-4.5,104.5)
    else:
        a.set_ylabel('Non-target records')
        ticks=[0,1,2,3,4,5,6]
        a.set_yticks([math.log10(x+1) for x in ticks],[f'{x:,}' for x in ticks])
        a.set_ylim(-.05,.88)
    for j,name in enumerate(form):
        vals=[values[name,k] for k in range(3)]
        vals=[v if not col else math.log10(1+v) for v in vals]
        a.plot([j-.217,j,j+.217],vals,color='#737373',lw=.74,zorder=1)
        for k,y in enumerate(vals):
            a.plot(j+.217*(k-1),y,ls='',marker=['o','^','s'][k],mec='#151515',mew=.43,mfc=colors[k],ms=[5.5,5.9,5.1][k],zorder=2)
fig.legend(handles=[Line2D([],[],color=c,marker=m,ms=5.45,ls='',mec='black',mew=.45,label=l) for c,m,l in zip(colors,'o^s',['Exact','≤1 mismatch','≤2 mismatches'])],loc='upper center',ncol=3,columnspacing=2,frameon=False,handletextpad=.37,bbox_to_anchor=(.51,.998))
for ext in ('pdf','png','tif'):
    kw={'pdf':{'metadata':{'CreationDate':None}},'png':{},'tif':{'pil_kwargs':{'compression':'tiff_lzw'}}}[ext]
    fig.savefig(out/('Fig3.'+ext),dpi=600 if ext=='tif' else 380,**kw)
