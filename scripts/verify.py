"""Audit the archived analysis using only Python's standard library."""
from collections import Counter
import csv
import gzip
from pathlib import Path
import math
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
REF = ROOT / 'reference'

def table(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8', newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')

def pair(a, b):
    assert a != b
    return tuple(sorted((a, b)))

def graph(path):
    root = ET.parse(path)
    nodes = {n.get('id') for n in root.findall('.//{*}node')}
    edges = {}
    for edge in root.findall('.//{*}edge'):
        k = pair(edge.get('source'), edge.get('target'))
        assert k not in edges and set(k) <= nodes
        attrs = {x.get('for'): x.get('value') for x in edge.findall('.//{*}attvalue')}
        score = float(attrs.get('rho_SparCC', attrs.get('beta_MB')))
        assert math.isfinite(score) and score != 0
        assert attrs['sign'] == ('positive' if score > 0 else 'negative')
        edges[k] = score > 0
    return nodes, edges

def main():
    if not __debug__:
        raise RuntimeError('Run without -O so validation checks remain active')
    pairs = list(table(DATA/'pairs.tsv'))
    assert len(pairs) == len({(r['condition'],r['replicate']) for r in pairs}) == 6
    for f in (DATA/'inputs').glob('*.tsv'):
        if not (f.name.endswith('_abundance.tsv') or f.name.endswith('_expression.tsv')):
            continue
        rows = list(table(f))
        sample = 'metatranscriptome_sample' if 'rna_expression' in f.name else 'metagenome_sample'
        assert len(rows)==6 and {x['sample_id'] for x in rows} == {x[sample] for x in pairs}
        for row in rows:
            values = [float(v) for k,v in row.items() if k != 'sample_id']
            assert min(values)>=0 and math.isclose(sum(values),1e6,rel_tol=1e-7)
    audit = list(table(DATA/'recruitment.tsv'))
    assert len(audit)==len({(r['sample_id'],r['vmag_id']) for r in audit})==528
    assert Counter((r['retained'],float(r['mapped_alignments'])>0) for r in audit)=={
        ('True',True):228,('False',True):199,('False',False):101}
    selected = {'influent':{}, 'effluent':{}}
    for r in table(DATA/'support.tsv.gz'):
        if int(r['configurations_present']) >= 5 and r['sign_consistent']=='TRUE':
            selected[r['network'].split('__')[0]][pair(r['source'],r['target'])]=int(r['positive_configurations'])>0
    graphs = {}
    for c, n, size, pos, viral, vp in [('Influent',268,13481,10585,1215,732),
                                      ('Effluent',328,17965,15091,1739,1469)]:
        base=DATA/'consensus'/c.lower()
        ids={r['feature_id'] for r in table(base/'nodes.tsv')}
        edges={pair(r['source'],r['target']):float(r['rho'])>0 for r in table(base/'edges.tsv')}
        assert (len(ids),len(edges),sum(edges.values()))==(n,size,pos)
        assert selected[c.lower()]==edges
        ve=[v for k,v in edges.items() if sum(x.startswith('vmag__') for x in k)==1]
        assert (len(ve),sum(ve))==(viral,vp)
        graphs[c]=(ids,edges)
        def get(s):
            return graph(DATA/'gephi'/f'{c}_{s}.gexf')
        assert get('Joint_SparCC')==(ids,edges)
        mbids,mb=get('Multi_SPIEC_EASI_MB_StARS')
        assert mbids==ids
        for scope,other in [('All',mb),('DNA',get('DNA_SparCC')[1]),('RNA',get('RNA_SparCC')[1])]:
            sub={k:v for k,v in edges.items() if scope=='All' or all(x.startswith('marker_RNA__')==(scope=='RNA') for x in k)}
            ref=next(r for r in table(REF/'overlap.tsv') if r['Condition']==c and r['Scope']==scope and r['Comparison']==('Joint vs MB' if scope=='All' else 'Joint vs separate'))
            common=sub.keys() & other.keys()
            same=sum(sub[k]==other[k] for k in common)
            assert [len(sub),len(other),len(common),same]==[int(ref[x]) for x in ['First','Second','Shared','Same sign']]
            assert round(len(common)/len(sub.keys() | other.keys()),5)==float(ref['Unsigned Jaccard'])
            assert round(same/(len(sub)+len(other)-same),5)==float(ref['Signed Jaccard'])
        nulls=[float(r['modularity']) for r in table(REF/'degree_sign_rewire_null_metrics.tsv') if r['network'].startswith(c.lower())]
        summary=next(r for r in table(REF/'degree_sign_rewire_null_summary.tsv') if r['metric']=='modularity' and r['network'].startswith(c.lower()))
        assert len(nulls)==999 and math.isclose(sum(nulls)/999,float(summary['null_mean']))
        assert max(nulls)<float(summary['observed'])
        print(c,n,size,'positive',pos,'virus-other',viral,'positive fraction',round(sum(ve)/viral,4))
    (i,a),(e,b)=graphs.values()
    assert (len(i&e),len(a.keys()&b.keys()),len(a.items()&b.items()))==(144,1538,1244)
    assert sum(x.startswith('vmag__') for x in i|e)==28
    print('Archived support, signs, overlap, null means and recruitment counts verified.')

if __name__=='__main__':
    main()
