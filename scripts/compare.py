from pathlib import Path
import csv,math,collections,xml.etree.ElementTree as ET,sys
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/"build/analysis"
G=D.parent/'Gephi'
G.mkdir(parents=True,exist_ok=True)
def read(f):return list(csv.DictReader(open(f),delimiter='\t'))
def load(f,field='rho'):
 a=read(f);z={tuple(sorted((r['source'],r['target']))):float(r[field]) for r in a};assert len(z)==len(a) and all(math.isfinite(x) for x in z.values());return z
def write(name,rows):
 with open(D/name,'w') as f:
  w=csv.writer(f,delimiter='\t');w.writerows(rows)
def rna(x):return x.startswith('marker_RNA__')
def layer(k):return ['DNA','DNA-RNA','RNA'][sum(map(rna,k))]
def sub(z,g):return {k:x for k,x in z.items() if layer(k)==g}
def sign(x):return int(x>0)-int(x<0)
res=[['Condition','Comparison','Scope','First','Second','Shared','Same sign','Unsigned Jaccard','Signed Jaccard']]
key=[['Condition','Feature A','Feature B','Class','Joint rho','Separate rho','MB beta','MB match','MB sign agreement']]
def compare(a,b,name,scope):
 both=a.keys()&b.keys();n=len(both);same=sum(a[i]*b[i]>0 for i in both)
 row=[c,name,scope,len(a),len(b),n,same,round(n/len(a.keys()|b.keys()),5) if a or b else None,round(same/(len(a)+len(b)-same),5) if a or b else None]
 print(*row);res.append(row)
for c in ['Influent','Effluent']:
 src=ROOT/"data/consensus"/c.lower()
 ns=read(src/'nodes.tsv');ids=[r['feature_id'] for r in ns]
 j=load(src/'edges.tsv');dp=D/'MB'/c.lower()
 mb=load(dp/'aristas_StARS.tsv','beta_simetrizado')
 sep={};fixed={}
 for g in ['DNA','RNA']:
  sep.update(load(D/(c+'_'+g+'.tsv')));fixed.update(load(D/(c+'_'+g+'fixed.tsv')))
 fj=load(D/(c+'_JointFixed.tsv'))
 assert set(sum((list(k) for k in list(j)[:3]),[]))<=set(ids)
 compare(j,mb,'Joint vs MB','All')
 compare({k:v for k,v in j.items() if layer(k)!='DNA-RNA'},sep,'Joint vs separate','Within')
 compare(sep,{k:v for k,v in mb.items() if layer(k)!='DNA-RNA'},'Separate vs MB','Within')
 def selfpairs(z):return {k:x for k,x in z.items() if k[0].startswith('marker_DNA__') and k[1]=='marker_RNA__'+k[0].split('__')[1]}
 compare(selfpairs(j),selfpairs(mb),'Joint vs MB','Same marker')
 compare(j,load(dp/'aristas_penalizacion_fija.tsv','beta_simetrizado'),'Joint vs MB fixed penalty','All')
 for g in ['DNA','RNA','DNA-RNA']:
  a=sub(j,g);b=sub(mb,g);e=sub(sep,g)
  compare(a,b,'Joint vs MB',g)
  if g!='DNA-RNA':
   compare(a,e,'Joint vs separate',g);compare(e,b,'Separate vs MB',g)
   compare(sub(fj,g),sub(fixed,g),'Joint vs separate fixed inputs',g)
   compare(a,sub(fixed,g),'Joint vs fixed separate',g)
 m={r['feature_id'].split('__',1)[1]:r['ko'] for r in ns if rna(r['feature_id'])}
 m={r['feature_id'].split('__',1)[1] for r in ns if r['feature_id'].startswith('marker_DNA__') and m.get(r['feature_id'].split('__',1)[1])==r['ko']}
 def match(g):
  return {tuple(x.split('__',1)[1] for x in k):v for k,v in sep.items() if all(x.startswith('marker_'+g+'__') and x.split('__',1)[1] in m for x in k)}
 compare(match('DNA'),match('RNA'),'DNA vs RNA markers',str(len(m)))
 def viral(z):return {k:x for k,x in z.items() if sum(t.startswith('vmag__') for t in k)==1}
 compare(viral(j),viral(mb),'Joint vs MB','Virus-other')
 for k,x in j.items():key.append([c,*k,layer(k),x,sep.get(k,''),mb.get(k,''),int(k in mb),int(x*mb[k]>0) if k in mb else ''])
 if 'export' not in sys.argv:continue
 uri='http://www.gexf.net/1.2draft';viz=uri+'/viz';ET.register_namespace('',uri);ET.register_namespace('viz',viz)
 def tag(a):return '{'+uri+'}'+a
 def elem(p,a,**kw):return ET.SubElement(p,tag(a),kw)
 old=ET.parse(src/'network.gexf').getroot().findall('.//'+tag('node'));assert len(old)==len(ids)
 for name,z in [('Joint_SparCC',j),('DNA_SparCC',sub(sep,'DNA')),('RNA_SparCC',sub(sep,'RNA')),('Multi_SPIEC_EASI_MB_StARS',mb)]:
  labels=[x for x in ids if name[0] not in 'DR' or rna(x)==name.startswith('RNA')]
  deg=collections.Counter(x for k in z for x in k);assert set(deg)<=set(labels)
  root=ET.Element(tag('gexf'),version='1.2');gr=elem(root,'graph',mode='static',defaultedgetype='undirected')
  def attrs(typ,attrs):
   a=elem(gr,'attributes',**{'class':typ})
   for k,v in attrs.items():elem(a,'attribute',id=k,title=k,type=v)
  attrs('node',dict(feature_id='string',node_class='string',assay='string',degree_observed='integer',lineage='string',ko='string',cycle='string',process='string'))
  field='beta_MB' if z is mb else 'rho_SparCC'
  attrs('edge',{field:'double','sign':'string','layer_pair':'string','joint':'string','separate':'string','MB':'string'})
  def values(n,kw):
   a=elem(n,'attvalues')
   for k,v in kw.items():elem(a,'attvalue',**{'for':k,'value':str(v)})
  nsout=elem(gr,'nodes')
  for i,r in enumerate(ns):
   x=ids[i]
   if x not in labels:continue
   nm=r['label'] if r['label'] not in ('NA','') else x
   if x.startswith('marker_'):nm=x.split('__')[1]+(' (RNA)' if rna(x) else ' (DNA)')
   a=elem(nsout,'node',id=x,label=nm)
   values(a,dict(feature_id=x,node_class=r['node_class'],assay='RNA' if rna(x) else 'DNA',degree_observed=deg[x],**{k:r[k] for k in ('lineage','ko','cycle','process')}))
   color=old[i].find('{'+viz+'}color')
   assert old[i].find(".//"+tag('attvalue')+"[@for='n_node_class']").get('value')==r['node_class']
   ET.SubElement(a,'{'+viz+'}color',color.attrib);ET.SubElement(a,'{'+viz+'}size',value=str(round(3+math.sqrt(deg[x]),3)))
  es=elem(gr,'edges')
  for idx,(k,x) in enumerate(z.items()):
   a=elem(es,'edge',id=str(idx),source=k[0],target=k[1],weight=str(abs(x)))
   def label(y):return ('same' if x*y[k]>0 else 'opposite' if x*y[k]<0 else 'zero') if k in y else 'absent'
   values(a,{field:x,'sign':'positive' if x>0 else 'negative' if x<0 else 'zero','layer_pair':layer(k),'joint':label(j),'separate':label(sep) if layer(k)!='DNA-RNA' else 'NA','MB':label(mb)})
  f=G/(c+'_'+name+'.gexf');ET.ElementTree(root).write(f,encoding='utf-8',xml_declaration=True)
  chk=ET.parse(f);assert len(chk.findall('.//'+tag('node')))==len(labels) and len(chk.findall('.//'+tag('edge')))==len(z)
write('overlap.tsv',res);write('edge_check.tsv',key)
