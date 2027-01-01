"""Export the selected MiOyster primers with MiCucumber-style identifiers."""
from assemble import out, seq, read, write
import csv
import shutil

def fasta(stem, rows):
    (seq / (stem + '.fasta')).write_text(''.join(
        '>' + r['id'] + '\n' + r['sequence_5to3'] + '\n' for r in rows))

with (seq / 'oligos.csv').open() as handle:
    oligos = list(csv.DictReader(handle))
with (seq / 'primer_pairs.csv').open() as handle:
    pairs = list(csv.DictReader(handle))
fields = 'id gene assay direction supplement sequence_5to3 length degeneracy'.split()
for stem, prefix in [('all_testing_primers', ''), ('MiOyster_S-L', 'MiOyster-')]:
    rows = [{k: r.get(k, '') for k in fields} for r in oligos]
    for r in rows:
        r['id'] = prefix + r['id']
    write(seq / (stem + '.csv'), rows)
    fasta(stem, rows)
spans = []
for pair in pairs:
    key = pair['assay']
    gene, assay = key.split('-')
    rows = [r for r in oligos if r['id'].split('_')[0] == key]
    assert [r['direction'] for r in rows] == ['F', 'R']
    fasta(key, rows)
    spans.append(dict(gene=gene, window=assay[0], name=assay,
                      F=pair['F_5to3'], R=pair['R_5to3'], span_bp=pair['product_bp']))
write(seq / 'MiOyster_pairs_with_spans.csv', spans)
codes = {r['assay']:r['archive'] for r in read(seq / 'name_crosswalk.tsv')}
write(seq / 'identifier_history.tsv', [dict(id=r['id'], project_id='MiOyster-'+r['id'],
      previous_draft_id=('MiOyster-16S-A5_'+r['direction'] if r['assay']=='S' else 'MiOyster-v2-'+r['id']), search_pair=codes[r['id'].split('_')[0]])
      for r in oligos])
if seq != out / 'sequences':
    shutil.copytree(seq, out / 'sequences', dirs_exist_ok=True)
