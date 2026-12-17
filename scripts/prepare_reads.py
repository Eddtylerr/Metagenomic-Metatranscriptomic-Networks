"""Write a six-pair manifest. Only download data with an explicit --fetch."""
from pathlib import Path
import argparse, csv, gzip, shutil, subprocess
from verify import DATA, ROOT, table
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--fetch',action='store_true',help='Use SRA Toolkit fasterq-dump to fetch and split all twelve runs')
args=ap.parse_args()
out=ROOT/'build'/'upstream'
meta=out/'metadata'
reads=out/'reads'
for p in (meta,reads,out/'resources',out/'logs'):
    p.mkdir(parents=True,exist_ok=True)
shutil.copyfile(DATA/'inputs/environmental_marker_ko_catalog.tsv',out/'resources/environmental_marker_ko_catalog.tsv')
shutil.copyfile(DATA/'pairs.tsv',meta/'ags_paired_conditions.tsv')
rows=[]
for r in table(DATA/'pairs.tsv'):
    acc=next(x for x in table(DATA/'accessions.tsv') if all(x[k]==r[k] for k in ('condition','replicate')))
    for assay,role in [('metagenome','DNA'),('metatranscriptome','RNA')]:
        run=acc[role+'_run']
        paths=[reads/f'{run}_{i}.fastq.gz' for i in [1,2]]
        rows.append([r[assay+'_sample'],assay,r['condition'],r['replicate'],'paired',*paths,'',run])
with (meta/'ags_samples.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['sample_id','assay','condition','replicate','layout','r1','r2','single','note'])
    w.writerows(rows)
print('Prepared',len(rows),'library entries in',meta)
if args.fetch:
    if not shutil.which('fasterq-dump'): raise SystemExit('Install SRA Toolkit before --fetch')
    for row in rows:
        run=row[-1]
        paths=row[5:7]
        if all(p.is_file() and p.stat().st_size for p in paths):continue
        if any(p.exists() for p in paths):raise SystemExit('Incomplete existing pair for '+run)
        subprocess.run(['fasterq-dump',run,'--split-files','--outdir',str(reads)],check=True,cwd=out)
        for dest in paths:
            src=dest.with_suffix('')
            if not src.stat().st_size:raise ValueError(run)
            tmp=dest.with_suffix('.gz.part')
            with src.open('rb') as a,gzip.open(tmp,'xb') as b:shutil.copyfileobj(a,b)
            tmp.rename(dest)
            src.unlink()
