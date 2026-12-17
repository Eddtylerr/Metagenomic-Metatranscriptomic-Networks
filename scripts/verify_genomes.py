"""Audit sample aliases and link alignments, genomes and trees to archive identifiers."""
import csv, gzip, hashlib, re
from verify import DATA,table
def fasta(path):
    opener = gzip.open if path.suffix=='.gz' else open
    records={}
    with opener(path,'rt') as f:
        for line in f:
            if line.startswith('>'):
                key=line[1:].split()[0]
                assert key not in records
                records[key]=[]
            else:
                records[key].append(line.strip())
    return {k:''.join(v) for k,v in records.items()}
def leaves(path):
    return set(re.findall(r'[(,]([^():,]+):',path.read_text()))
def main():
    if not __debug__: raise RuntimeError('Assertions required')
    rows=list(table(DATA/'run_identity.tsv'))
    assert len(rows)==len({r['Run'] for r in rows})==18
    for p in table(DATA/'accessions.tsv'):
        sub={r['role']:r for r in rows if (r['condition'],r['replicate'])==(p['condition'],p['replicate'])}
        for role in ['DNA','RNA']:
            assert p[role+'_run']==sub[role]['Run']
        for field in ['ReadHash','RunHash','LibraryName','spots','bases']:
            assert sub['RNA'][field] and sub['RNA'][field]==sub['RNA_historical'][field]
    t=DATA/'trees'
    b=t/'bacteria'
    a=fasta(b/'gtdbtk.bac120.user_msa.fasta.gz')
    assert len(a)==168 and len(set(map(len,a.values())))==1
    assert set(a)==leaves(b/'gtdbtk.bac120.midpoint_rooted.tree')
    assert set(a)|{'Influent_bin.78'}=={r['mag_id'] for r in table(b/'catalogue.tsv')}
    v=t/'viral'
    genomes=fasta(v/'representatives.fna')
    ids={r['vOTU_ID'] for r in table(t/'vmag_tree_metadata.tsv')}
    assert len(genomes)==88 and ids=={r['vOTU_ID'] for r in table(v/'representatives.tsv')}
    assert len(list(table(v/'representatives.tsv')))==88
    for r in table(v/'representatives.tsv'):
        seq=genomes[r['victor_id']]
        assert len(seq)==int(r['length_bp']) and hashlib.sha256(seq.encode()).hexdigest()==r['sha256']
    markers=set()
    for prefix,n in [('caud',68),('micro',20),('crass',18)]:
        names=leaves(next((t).glob(prefix+'*.nwk')))
        assert len(names)==n and names==leaves(next(v.glob(prefix+'*.treefile')))
        for stage in ['study_and_references','mafft','trimal']:
            a=fasta(next(v.glob(prefix+'*.'+stage+'.faa')))
            assert set(a)==names
            if stage!='study_and_references':
                assert len(set(map(len,a.values())))==1
        markers.update(names & ids)
    assert len(markers)==38
    print('Six RNA alias pairs, 168 bacterial tips, 88 sequence hashes and 38 marker placements verified.')
if __name__=='__main__':main()
