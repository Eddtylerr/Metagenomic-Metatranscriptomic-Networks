from pathlib import Path
import csv,math,re
from collections import Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from Bio import Phylo
from math import pi,cos,sin
for f in Path('/System/Library/Fonts/Supplemental').glob('Arial*.ttf'):fontManager.addfont(f)
Path('build/figures').mkdir(parents=True,exist_ok=True)
from matplotlib import font_manager as fm
try: fm.findfont('Arial',fallback_to_default=False); font='Arial'
except ValueError: font='DejaVu Sans'
plt.rcParams.update({'font.family':font,'svg.fonttype':'none','pdf.fonttype':42,'lines.solid_capstyle':'round','text.color':'#111827'})
v=Path('data/trees')
def data(f):return list(csv.DictReader(f.open(),delimiter='\t'))
m={r['vOTU_ID']:r for r in data(v/'vmag_tree_metadata.tsv')}
refs={r['tree_label']:r for r in data(v/'vmag_reference_genomes.tsv')}
net=[]
for side,n,e in [('influent',268,13481),('effluent',328,17965)]:
 folder=Path('data/consensus')/side
 nodes={r['feature_id'] for r in data(folder/'nodes.tsv')}
 edges=data(folder/'edges.tsv')
 assert len(nodes)==n and len(edges)==e and nodes=={r[x] for r in edges for x in ('source','target')}
 net.append({x[6:] for x in nodes if x.startswith('vmag__')})
assert len(set.union(*net))==28 and set.union(*net)<={r['original_vMAG_ID'] for r in m.values()}
print([len(x) for x in net])
colors=dict(zip('Caudoviricetes Microviridae Unclassified Autographiviridae Crassvirales Fredfastierviridae Megaviricetes Schitoviridae Cressdnaviricota Inoviridae Nanoviridae Rountreeviridae Stanwilliamsviridae Zobellviridae'.split(),('#'+x for x in '4C78A8 111111 BDBDBD E45756 8E44AD 8F6BB2 F2CF5B 54A24B 72B7B2 FF9DA6 9D755D B279A2 C49A00 59A14F'.split())))
pink='#ff10f0';grey='#657080';orig=['#176b3a','#9bd77b','#f28e2b']
def origin(r):
 s={x.split('|')[0] for x in r['vOTU_members'].split(',')}
 return 2 if len(s)>1 else int('Effluent' in s)
def status(r):return [r['original_vMAG_ID'] in x for x in net]
files=[next(v.glob('*AA5*unrooted.nwk'))]+[next(v.glob(x+'*.nwk')) for x in ('caud','micro','crass')]
names=['A_overview','B_Caudoviricetes','C_Microviridae','D_Crassvirales']
titles=['Whole-proteome similarity','Caudoviricetes','Microviridae','Crassvirales']
sub=['BIONJ topology · amino-acid 5-mers','Terminase large subunit (TerL)','Major capsid protein F','Capsid protein']
audit=[]
def draw(ax,j):
 tree=Phylo.read(files[j],'newick')
 tips=tree.get_terminals();n=len(tips)
 for t in tips:t.name=re.sub(r'(?<!_)_provirus','__provirus',t.name)
 study=[t.name for t in tips if t.name in m];hits=sum(any(status(m[x])) for x in study)
 assert len(study)==[88,32,4,2][j] and n==[88,68,20,18][j]
 tax=Counter(m[k]['terminal_taxon'] for k in study)
 ax.axis('off');ax.set_aspect('equal');ax.set_xlim(-400,400);ax.set_ylim(-466,434)
 def txt(x,y,s,fs=10,**kw):ax.text(x,y,s,fontsize=fs,va='center',**kw)
 def line(x,y,c='#555',w=.76,**kw):ax.plot(x,y,color=c,lw=w,**kw)
 def dot(x,y,c,edge='none',s=8,mark='o'):ax.plot(x,y,marker=mark,mfc=c,mec=edge,mew=1.8,ms=s,ls='none',zorder=5)
 def arc(a,b,r,c,w):
  ang=[a+(b-a)*i/100 for i in range(101)]
  line([r*cos(x) for x in ang],[r*sin(x) for x in ang],c,w)
 txt(-380,408,'abcd'[j],22,weight='bold')
 txt(-349,408,titles[j],18,weight='bold')
 txt(-349,386,sub[j]+'   /   '+str(len(study))+' vOTUs'+(f'   /   {n-len(study)} RefSeq' if j else '')+f'   /   {hits} in networks',11,color='#45515d')
 R=[214,214,224,224][j]
 delta=2*pi/n
 angle={t:pi/2-(i+.5)*delta for i,t in enumerate(tips)}
 for c in tree.get_nonterminals(order='postorder'):angle[c]=(angle[c.clades[0]]+angle[c.clades[-1]])/2
 depth=tree.depths()
 scale=(R-7)/max(depth.values())
 if j:rad={c:z*scale for c,z in depth.items()}
 else:
  height={}
  for c in tree.find_clades(order='postorder'):height[c]=0 if not c.clades else max(height[k] for k in c.clades)+1
  rad={c:(R-5)*(1-h/height[tree.root]) for c,h in height.items()}
 for c in tree.get_nonterminals():
  a=angle[c];r=rad[c]
  arc(angle[c.clades[-1]],angle[c.clades[0]],r,'#555',.82)
  for k in c.clades:
   b=angle[k];line([r*cos(b),rad[k]*cos(b)],[r*sin(b),rad[k]*sin(b)])
  if j and c.name and '/' in c.name and float(c.name.split('/')[-1])>=95:dot(r*cos(a),r*sin(a),'#20252a',s=4)
 for i,t in enumerate(tips):
  k=t.name;a=angle[t];u,w=cos(a),sin(a);x,y=R*u,R*w
  if j:line([rad[t]*u,x],[rad[t]*w,y],'#bfc5ca',.52,ls=(0,(2,3)))
  if k in m:
   r=m[k];h=any(status(r));taxon=r['terminal_taxon']
   dot(x,y,orig[origin(r)],pink if h else 'none',9 if h else 8)
   gap=.012
   arc(a-delta/2+gap,a+delta/2-gap,R+10,colors[taxon],5)
   label=taxon+' | '+r['original_vMAG_ID'].split('|')[1]+('†' if 'provirus' in k else '')
   col='#111';sty='normal'
  else:
   assert k in refs
   dot(x,y,grey,s=6,mark='^');label=refs[k]['genome_accession'];col=grey;sty='italic'
  fs=min([9.1,9.7,11,11][j],(348-R-21)/ax.figure.canvas.get_renderer().get_text_width_height_descent(label,matplotlib.font_manager.FontProperties(family="Arial",size=10),False)[0]*10*ax.figure.dpi/72)
  txt((R+21)*u,(R+21)*w,label,fs,rotation=math.degrees(a)+(180 if u<0 else 0),rotation_mode='anchor',ha='right' if u<0 else 'left',color=col,style=sty)
  if len(audit)<194:audit.append([names[j],k,label,m[k]['original_vMAG_ID'] if k in m else refs[k]['reference_name'],*([['Influent','Effluent','Both'][origin(m[k])],*status(m[k])] if k in m else ['Reference','NA','NA'])])
 for i,key in enumerate(x for x in colors if x in tax):
  x=-376+181*(i//5);y=-370-(i%5)*18
  line([x,x+18],[y,y],colors[key],4);txt(x+24,y,f'{key} (n={tax[key]})',9.4)
 for i,l in enumerate(['Effluent co-assembly only','Influent co-assembly only','Both co-assemblies','In either consensus network']):
  y=-370-18*i;dot(178,y,[orig[1],orig[0],orig[2],'white'][i],pink if i==3 else 'none');txt(190,y,l,10)
 if j:
  dot(-150,-370,grey,s=6,mark='^');txt(-139,-370,'Viral RefSeq',10)
  dot(-150,-388,'#20252a',s=4);txt(-139,-388,'Ultrafast bootstrap ≥95%',10)
  bar=.2 if scale>100 else .5
  line([-151,-151+bar*scale],[-410]*2,'#333',1.4);txt(-151,-428,f'{bar} substitutions per site',10)
 if j<2:txt(174,-444,'†  Proviral region',9.4)
 print(j,hits,tax)
def save(fig,name,dpi):
 for ext in ['svg','pdf','png']:fig.savefig('build/figures/'+name+'.'+ext,dpi=dpi,facecolor='white')
 plt.close(fig)
for j in range(4):
 fig=plt.figure(figsize=(800/72,900/72));draw(fig.add_axes([0,0,1,1]),j);save(fig,'Fig7'+names[j],400)
with open('build/figures/Figure7_tip_key.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['Panel','Tree_ID','Label','Original_ID_or_RefSeq_name','Coassembly','Influent_network','Effluent_network']);w.writerows(audit)
fig=plt.figure(figsize=(1600/72,1800/72))
for j in range(4):draw(fig.add_axes([.5*(j%2),.5*(1-j//2),.5,.5]),j)
save(fig,'Figure7_circular',300)
