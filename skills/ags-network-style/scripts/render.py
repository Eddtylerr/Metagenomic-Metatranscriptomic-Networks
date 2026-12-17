"""Render simple undirected GEXF networks using the Acosta manuscript style."""
import argparse,csv,math,xml.etree.ElementTree as ET
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.colors as mc,matplotlib.patheffects as pe
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.collections import LineCollection
import networkx as nx
import numpy as np
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('files',type=Path,nargs='+')
parser.add_argument('--out',type=Path,required=True)
parser.add_argument('--title',required=True)
parser.add_argument('--panels',nargs='+',required=True)
parser.add_argument('--ags',action='store_true',help='Use archived AGS coordinates and MAG matches')
parser.add_argument('--note',default='')
parser.add_argument('--top',type=int,default=3)
args=parser.parse_args()
if len(args.files) not in [1,2] or len(args.panels)!=len(args.files) or len(set(args.panels))!=len(args.files) or args.top<0:
 parser.error('Supply one or two files with distinct matching panel names and a nonnegative label count.')
out=args.out
if out.exists() and any(out.iterdir()):parser.error('Use a new or empty output directory.')
out.mkdir(parents=True,exist_ok=True)
for font in Path('/System/Library/Fonts/Supplemental').glob('Arial*.ttf'):fm.fontManager.addfont(font)
try: fm.findfont('Arial',fallback_to_default=False); font='Arial'
except ValueError: font='DejaVu Sans'; print('Arial unavailable. Using DejaVu Sans.')
mpl.rcParams.update({'font.family':font,'pdf.fonttype':42,'svg.fonttype':'none','text.color':'#192e40'})
classes={'bacteria':'Bacteria','archaea':'Archaea','marker_DNA':'DNA marker','marker_RNA':'RNA marker','virus':'Viral population'}
pal=dict(zip(classes,['#d2b48c','#56b4e9','#00aeef','#ff6d00','#111111']))
phy={'Firmicutes':'#8b5cf6','Pseudomonadota':'#009e73','Bacteroidota':'#e69f00','Actinomycetota':'#cc79a7','Other bacterial phyla':'#d2b48c'}
sh={'marker_RNA':'p','marker_DNA':'h','bacteria':'o','archaea':'o','virus':'D'}
sg=['#005f73','#b9f227']
template={}
if args.ags:
 with open(Path(__file__).resolve().parents[1]/'assets/ags.tsv') as f:
  for row in csv.DictReader(f,delimiter='\t'):template[row['condition'],row['feature_id']]=row
seen=set();audit=[]
def draw(ax,c,f,index):
 root=ET.parse(f);g=root.find('.//{*}graph')
 if g.get('defaultedgetype')!='undirected' or g.get('mode','static')!='static':raise ValueError('Expected static undirected GEXF')
 ns=root.getroot().tag.split('}')[0][1:];viz=ns+'/viz'
 ET.register_namespace('',ns);ET.register_namespace('viz',viz)
 titles={a.get('id'):a.get('title') for a in root.findall('.//{*}attribute')}
 def attrs(x):return {titles.get(v.get('for'),v.get('for')):v.get('value') for v in x.findall('.//{*}attvalue')}
 def visual(x,what,/,**kw):
  for v in x.findall('{*}'+what):x.remove(v)
  ET.SubElement(x,'{'+viz+'}'+what,kw)
 def color(x,col):visual(x,'color',**dict(zip('rgb',[str(round(v*255)) for v in mc.to_rgb(col)])))
 G=nx.Graph();pos={};keys={}
 for x in root.findall('.//{*}node'):
  a=x.get('id');r=attrs(x);key=r.get('feature_id',a)
  if key in keys.values() or a in keys:raise ValueError('Duplicate ID '+key)
  keys[a]=key
  if args.ags:
   if (c,key) not in template:raise ValueError('No AGS anchor for '+c+' '+key)
   t=template[c,key];cat=t['class'];col=t['color'];mag=t['mag']=='1'
   if r.get('node_class',cat)!=cat:raise ValueError(key+' class mismatch')
   pos[a]=np.array([float(t['x']),float(t['y'])])
  else:
   cat=r['node_class'];col=pal[cat];mag=r.get('mag_match','').lower() in ['true','1','yes']
   if cat=='bacteria':col=next((v for k,v in phy.items() if k in r.get('lineage','').split('|') or 'p__'+k in r.get('lineage','').split('|') or r.get('phylum')==k),col)
   point=x.find('{*}position')
   if point is None:raise ValueError('Export viz:position from Gephi for '+key)
   pos[a]=np.array([float(point.get(i)) for i in 'xy'])
  seen.add(col.lower())
  G.add_node(a,cat=cat,col=col,mag=mag,label=x.get('label',key),xml=x)
 for e in root.findall('.//{*}edge'):
  a,b=e.get('source'),e.get('target')
  if a==b or a not in G or b not in G or G.has_edge(a,b) or e.get('type','undirected')!='undirected':raise ValueError('Invalid or duplicate edge')
  sign=attrs(e).get('sign','').lower()
  if sign not in ['negative','-','-1','positive','+','1']:raise ValueError('Explicit signed edges required')
  neg=sign in ['negative','-','-1'];G.add_edge(a,b,negative=neg);color(e,sg[neg])
 coords=np.array([[float(t['x']),float(t['y'])] for (panel,_),t in template.items() if panel==c] if args.ags else list(pos.values()))
 if not np.isfinite(coords).all() or len(set(map(tuple,coords)))<2:raise ValueError('Check node coordinates')
 mid=(coords.min(0)+coords.max(0))/2;scale=np.ptp(coords,axis=0).max()/2
 rna=all(G.nodes[x]['cat']=='marker_RNA' for x in G)
 bc=nx.betweenness_centrality(G);bmax=max(bc.values()) or 1
 boxes=[]
 pos={x:(pos[x]-mid)/scale for x in G}
 ax.set(aspect='equal',xlim=(-1.19,1.19),ylim=(-1.16,1.16));ax.axis('off')
 for i,col in enumerate(sg):
  lines=[[pos[x],pos[y]] for x,y,d in G.edges(data=True) if d['negative']==i]
  ax.add_collection(LineCollection(lines,linewidths=.55,colors=col,alpha=.72))
 for cat in classes:
  ix=sorted([x for x in G if G.nodes[x]['cat']==cat],key=bc.get)
  if not ix:continue
  points=np.array([pos[x] for x in ix]);sizes=[(65 if rna else 20)+(235 if rna else 165)*(bc[x]/bmax)**.55 for x in ix]
  ax.scatter(*points.T,s=sizes,marker=sh[cat],c=[G.nodes[x]['col'] for x in ix],edgecolor=['#ff10f0' if G.nodes[x]['mag'] else '#344650' for x in ix],linewidth=[1.6 if G.nodes[x]['mag'] else .43 for x in ix],zorder=3)
  for a,sz in zip(ix,sizes):
   x=G.nodes[a]['xml'];color(x,G.nodes[a]['col'])
   visual(x,'size',value=str(round(np.sqrt(sz)*2.1,3)))
   visual(x,'position',x=str(pos[a][0]*1000),y=str(pos[a][1]*1000),z='0')
   audit.append([c,keys[a],cat,bc[a],*pos[a],G.nodes[a]['col'],int(G.nodes[a]['mag'])])
  for a in ix[::-1][:args.top]:
   u,v=pos[a];label=G.nodes[a]['label'].split(' (')[0] if cat!='virus' else keys[a].split('|')[1] if '|' in keys[a] else G.nodes[a]['label']
   if len(label)>22:label=label[:21]+'…'
   uu=np.clip(u,-.91,.91)
   for off in [.069,-.069,.129,-.129,.189,-.189,.249,-.249,.31,-.31]:
    if abs(v+off)<1.07 and all(abs(v+off-y)>.062 or abs(uu-w)>.024*(len(label)+l)/2+.035 for w,y,l in boxes):break
   boxes.append((uu,v+off,len(label)))
   ax.annotate(label,(u,v),(uu,v+off),ha='center',va='center',fontsize=8.3,weight='bold',path_effects=[pe.withStroke(linewidth=2.3,foreground='white')],arrowprops=dict(arrowstyle='-',lw=.45,color='#354554'),zorder=5)
 dest=out/(str(index+1)+'_'+f.stem+'.gexf')
 root.write(dest,encoding='utf-8',xml_declaration=True)
 check=ET.parse(dest)
 for tag in ['node','edge']:
  def data(r):return [(x.attrib,attrs(x)) for x in r.findall('.//{*}'+tag)]
  assert data(check)==data(ET.parse(f))
 assert len(check.findall('.//{*}position'))==len(G)
 ax.set_title(f'{c}     /     {len(G)} nodes, {G.size():,} edges',fontsize=13,pad=8,weight='bold')
 print(c,len(G),G.size(),sum(G.nodes[x]['mag'] for x in G))
 return set(G.nodes[x]['cat'] for x in G)
n=len(args.files)
fig=plt.figure(figsize=(8 if n==1 else 15,9.3))
fig.text(.038,.935,args.title,fontsize=17,weight='bold')
cats=set()
for j,(c,f) in enumerate(zip(args.panels,args.files)):cats.update(draw(fig.add_axes([.01+j*.98/n,.14,.98/n,.695]),c,f,j))
handles=[mpl.lines.Line2D([],[],marker=sh[x],ms=9,mfc=pal[x],mec='#243443',mew=.45,ls='',label=y) for x,y in classes.items() if x in cats and x!='bacteria']
ph=[mpl.lines.Line2D([],[],marker='o',ms=8,mfc=co,mec='#243443',mew=.35,ls='',label=nm) for nm,co in phy.items() if co in seen]
if ph:fig.legend(handles=ph,ncol=len(ph),loc='lower center',bbox_to_anchor=(.5,.105),frameon=False,fontsize=8 if n==1 else 10,columnspacing=1.1)
handles+=[mpl.lines.Line2D([],[],color=color,lw=2,label=l) for l,color in zip(['Positive','Negative'],sg)]
fig.legend(handles=handles,ncol=len(handles),loc='lower center',bbox_to_anchor=(.5,.069),frameon=False,fontsize=8 if n==1 else 11,columnspacing=1.1)
fig.text(.5,.046,'Size reflects betweenness within each graph.'+(' Magenta outlines mark bacterial MAG matches.' if any(r[-1] for r in audit) else ''),ha='center',fontsize=9)
fig.text(.5,.025,args.note,ha='center',fontsize=9)
for ext in ('svg','pdf','png'):fig.savefig(out/('network.'+ext),dpi=300)
with open(out/'nodes.tsv','w') as stream:
 w=csv.writer(stream,delimiter='\t');w.writerow(['panel','feature_id','class','betweenness','x','y','colour','mag_match']);w.writerows(audit)
