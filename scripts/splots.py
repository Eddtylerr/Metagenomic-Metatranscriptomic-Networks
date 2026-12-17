from matplotlib import pyplot as p,font_manager as fm
from pathlib import Path
for f in Path('/System/Library/Fonts/Supplemental').glob('Arial*.ttf'):fm.fontManager.addfont(f)
Path('build/figures').mkdir(parents=True,exist_ok=True)
try: fm.findfont('Arial',fallback_to_default=False); font='Arial'
except ValueError: font='DejaVu Sans'
p.rcParams.update({'font.family':font,'svg.fonttype':'none','pdf.fonttype':42})
import numpy as np,json
from matplotlib.colors import LinearSegmentedColormap as CM
from matplotlib.lines import Line2D
p.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.65,'axes.titleweight':'bold','axes.titlepad':11,'font.size':10,'legend.frameon':False})
t='#005f73';g='#009e73';l='#b9f227';o='#ff6d00';co=[g,'#80ca77'];cs=['Influent','Effluent']
classes=['bacteria','archaea','virus','marker_DNA','marker_RNA'];cn=['Bacteria','Archaea','Virus','DNA marker','RNA marker'];colors=['#d2b48c','#56b4e9','#111111','#00aeef',o]
def legend():
 p.gcf().legend(handles=[Line2D([],[],marker=m,ls='',mfc=c,mec='#344650',mew=.45,label=v) for m,c,v in zip('ooDhp',colors,cn)],loc='lower center',ncol=5)
def save(i):
 for e in ['pdf','svg','png']:p.savefig(f'build/figures/Figure_S{i}.'+e,dpi=365,bbox_inches='tight',pad_inches=.15)
 p.close()
import csv
def convert(v):
 try: return int(v)
 except ValueError:
  try:return float(v)
  except ValueError:return v
def rows(i):
 with open(f'data/tables/S{i}.tsv') as f:
  return [[convert(v) for v in x] for x in list(csv.reader(f,delimiter=chr(9)))[1:]]
over,ns,ms,es,ds,vs=map(rows,range(1,7))
for j,r in enumerate(over):
 f,a=p.subplots(figsize=(6,4.1));a.set_title(r[0]+'   /   Jaccard similarity')
 a.imshow([[1,r[7]],[r[7],1]],vmin=0,vmax=1,cmap=CM.from_list('t',['#ffffff',t]),aspect='auto')
 a.set_xticks([0,1],cs);a.set_yticks([0,1],cs)
 for i in range(2):
  for k in range(2):a.text(i,k,'1.000' if i==k else f'{r[7]:.3f}',ha='center',va='center',color='white' if i==k else t,fontsize=15)
 save(j+1)
f,aa=p.subplots(3,1,figsize=(7,5.5),layout='constrained')
for a,r in zip(aa,over):
 v=[r[4],r[3],r[5]];q=a.barh(range(3),v,color=[co[0],t,co[1]],height=.65);a.bar_label(q,labels=[f'{x:,}' for x in v],padding=4);a.set_yticks(range(3),['Influent only','Shared','Effluent only']);a.invert_yaxis();a.set_title(r[0],loc='left');a.set_xlim(0,max(v)*1.23);a.spines.bottom.set_visible(False);a.set_xticks([])
save(4)
for j in [5,6,7]:
 f,aa=p.subplots(1,2,figsize=(8,4.6),sharey=True);f.subplots_adjust(bottom=.24,wspace=.15)
 for a,c in zip(aa,cs):
  a.set_title(c)
  rows=[r for r in ns if r[0]==c]
  if j==5:
   for i,z in enumerate(classes):
    n=sum(r[3]==z for r in rows);k=sum(r[3]==z and r[-1]=='connector' for r in rows)
    a.bar(i,n-k,color=colors[i],width=.7);a.bar(i,k,bottom=n-k,color='#ff10f0',width=.7);a.text(i,n+5,str(n),ha='center')
   a.set_xticks(range(5),cn,rotation=35,ha='right');a.set_ylim(0,262)
  if j==6:
   for i,z in enumerate(classes):
    r=np.array([[r[7],r[6],r[5]] for r in rows if r[3]==z]);a.scatter(*r[:,:2].T,s=r[:,2]*.55,marker='ooDhp'[i],c=colors[i],ec='#344650',lw=.45,alpha=.8)
   a.axvline(.62,c=t,lw=.75,ls='--');a.axhline(2.5,c=t,lw=.75,ls='--');a.set_xlim(-.04,.83);a.set_xlabel('Participation coefficient')
  if j==7:
   for r in ms:
    if r[0]!=c:continue
    h=a.scatter(int(r[1][1]),r[2],s=r[3]*.085,c=[r[4]/r[3]],vmin=.7,vmax=1,cmap=CM.from_list('s',[l,t]),ec='#344650',lw=.6)
    a.text(int(r[1][1]),r[2]+24,str(r[2]),ha='center')
   a.set_xticks(range(1,5 if c==cs[0] else 4),['M1','M2','M3','M4'][:4 if c==cs[0] else 3]);a.set(xlim=(.5,4.5),ylim=(-5,207))
 aa[0].set_ylabel(['Nodes','Within-module degree (z)','Nodes per module'][j-5])
 if j==6:legend()
 if j==7:f.colorbar(h,ax=aa,label='Positive fraction')
 save(j)
pairs=sorted(set(x[1] for x in es));f,aa=p.subplots(1,2,figsize=(7.8,6.2),sharey=True);f.subplots_adjust(wspace=.12)
for a,sg,col in zip(aa,['+','-'],[t,l]):
 a.set_title('Positive' if sg=='+' else 'Negative',color=t)
 z=np.array([[next((r[5]*100 for r in es if r[0]==c and r[1]==v and r[2]==sg),np.nan) for c in cs] for v in pairs])
 a.imshow(z,cmap=CM.from_list('m',['white',col]),vmin=0,vmax=42,aspect='auto')
 a.set_xticks(range(2),cs);a.xaxis.tick_top()
 for (i,k),v in np.ndenumerate(z):
  if np.isfinite(v):a.text(k,i,f'{v:.2f}%',ha='center',va='center',color='white' if v>24 and sg=='+' else 'black',fontsize=9)
aa[0].set_yticks(range(len(pairs)),[' – '.join(cn[classes.index(v)] for v in x.split('||')) for x in pairs]);save(8)
f,aa=p.subplots(2,2,figsize=(8,5.7),sharey=True);f.subplots_adjust(hspace=.55,bottom=.18)
for a,k,v in zip(aa.flat,['edge_rand','edge_strong','node_rand','node_degree_high'],['Edges, random','Edges, strongest first','Nodes, random','Nodes, highest degree first']):
 a.set_title(v)
 for c,col,m in zip(cs,co,'os'):
  q=sorted([r[2:] for r in ds if r[0]==c and r[1]==k]);a.plot(*zip(*q),color=col,marker=m,ms=4,lw=1.35,label=c)
 a.set_xticks([0,.25,.5,.75,.9])
f.supylabel('Global efficiency',x=.04);f.supxlabel('Fraction removed',y=.075);f.legend(*aa[0,0].get_legend_handles_labels(),loc='lower center',ncol=2);save(9)
f,aa=p.subplots(2,1,figsize=(8,8.5));f.subplots_adjust(hspace=.36,bottom=.11)
for a,c in zip(aa,cs):
 q=sorted([r for r in vs if r[0]==c],key=lambda r:-r[-1])[:15]
 a.set_title(c,loc='left');a.barh(range(15),[r[-1]*100 for r in q],color=[colors[classes.index(r[3])] for r in q]);a.set_yticks(range(15),[r[2] for r in q],fontsize=8);a.invert_yaxis();a.set_xlabel('Relative loss of efficiency (%)')
legend();save(10)
