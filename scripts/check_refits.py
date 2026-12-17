"""Compare regenerated graphs with archived signed edges, allowing XML serialisation differences."""
from verify import graph, DATA, ROOT, REF, table
if not __debug__:
    raise RuntimeError('Assertions required')
for f in sorted((DATA/'gephi').glob('*.gexf')):
    rebuilt=ROOT/'build/Gephi'/f.name
    assert graph(f)==graph(rebuilt),f.name
    print(f.name,'matched')
for name in ['overlap.tsv','comparacion.tsv','MB_summary.tsv']:
    assert list(table(REF/name))==list(table(ROOT/'build/analysis'/name)),name
    print(name,'matched')
