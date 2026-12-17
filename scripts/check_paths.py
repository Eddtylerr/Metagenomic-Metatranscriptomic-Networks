"""Flag accidental workstation paths and broken relative Markdown links in a release."""
from pathlib import Path
import re
root=Path(__file__).resolve().parents[1]
for name in ['scripts','docs','figures','skills','data','reference','README.md','CITATION.cff']:
    base=root/name
    for f in base.rglob('*') if base.is_dir() else [base]:
        if not f.is_file() or f.suffix not in {'.py','.R','.md','.tsv','.nwk','.gexf','.svg','.cff','.sbatch','.sh'}:
            continue
        s=f.read_text(encoding='utf-8')
        if re.search(r'/(?:dss|Users|home|Volumes|scratch|lustre|private/tmp)/[^/\s]+/',s):
            raise ValueError(f'Local path in {f.name}')
        if f.suffix=='.md':
            for dest in re.findall(r'\]\(([^)]+)\)',s):
                if not dest.startswith(('https://','http://','#')) and not (f.parent/dest).exists():
                    raise ValueError((f,dest))
print('Checked relative links and common local path prefixes.')
