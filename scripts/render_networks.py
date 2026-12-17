"""Generate Gephi-ready copies and paired illustrations without replacing earlier runs."""
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parents[1]
src=root/'data/gephi'
dest=root/'build/networks'
i=1
while (dest/str(i)).exists():
    i+=1
dest=dest/str(i)
print('Writing',dest,flush=True)
for label,graph,title in [
    ('S11','DNA_SparCC','SparCC   /   DNA only'),
    ('S12','RNA_SparCC','SparCC   /   RNA only'),
    ('S13','Multi_SPIEC_EASI_MB_StARS','Multi-SPIEC-EASI   /   DNA and RNA'),
    ('Joint','Joint_SparCC','SparCC   /   Joint consensus')]:
    subprocess.run([sys.executable,root/'skills/ags-network-style/scripts/render.py',
                    src/f'Influent_{graph}.gexf',src/f'Effluent_{graph}.gexf',
                    '--ags','--panels','Influent','Effluent','--title',title,
                    '--out',dest/label],check=True)
