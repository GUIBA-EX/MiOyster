"""Build the combined MiOyster catalogue from the marker-specific exports."""
from pathlib import Path
import base64
import csv
import json
from math import prod
from Bio import SeqIO
from Bio.Data.IUPACData import ambiguous_dna_values as bases

ROOT = Path(__file__).resolve().parents[1]
COI = ROOT / 'markers/COI'
SEQ = ROOT / 'sequences'


def load(path):
    with path.open(encoding='utf8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter=',' if path.suffix=='.csv' else '\t'))


def write(path, rows):
    with path.open('w', newline='', encoding='utf8') as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def same_panel(base):
    return {(r['accession'],r['label'],r['group'],r['sequence_sha256'])
            for r in load(base/'data/manifest.tsv')
            if r['layer']=='complete' and r['accession']==r['representative']}


def catalogue():
    assert same_panel(ROOT)==same_panel(COI) and len(same_panel(ROOT))==90
    oligos,sets,summary = [],[],[]
    for gene, base in [('16S',ROOT),('COI',COI)]:
        folder=base/'sequences'
        pairs={r['assay']:(r['bp'],r['insert_bp']) for r in load(folder/'primer_pairs.csv')}
        entries=load(folder/'oligos.csv')
        files=[folder/'primers.fasta']
        if base==COI:
            mix=load(folder/'pool_oligos.csv')
            entries.extend(mix)
            files.append(folder/'pool.fasta')
            sizes=[int(x['length']) for x in load(folder/'pool_pairs.tsv')]
            pairs[mix[0]['used_in']]=(f'{min(sizes)}-{max(sizes)}',str(int(pairs['MiOyster-COI-SD'][1])))
        ids={r['sequence_5to3']:r['oligo'] for r in entries}
        coverage={r['assay']:r for r in load(base/'results/coverage.tsv') if r.get('scope',r.get('group'))=='WP'}
        complete={(r['assay'],r['group']):r for r in load(base/'results/comparison.tsv') if r['layer']=='complete'}
        for f in files:
            for rec in SeqIO.parse(f,'fasta'):
                name,side=rec.id.split('_')
                seq=str(rec.seq)
                bp,insert=pairs[name]
                assert name.split('-')[1]==gene
                oligos.append(dict(id=rec.id,gene=gene,assay=name.split('-',2)[2],direction=side[0],
                    component=side[1:],sequence_5to3=seq,length=len(seq),degeneracy=prod(len(bases[b]) for b in seq),
                    product_bp=bp,insert_bp=insert,unique_oligo_id=ids[seq]))
        for name,(bp,insert) in pairs.items():
            def components(side):
                return '|'.join(x['id'] for x in oligos if x['id'].startswith(name+'_'+side))
            sets.append(dict(assay=name,product_bp=bp,insert_bp=insert,F_ids=components('F'),R_ids=components('R')))
            wp,core,bg=[complete[name,g] for g in ['WP','core','other_oysters']]
            assert [int(z['n']) for z in [wp,core,bg]]==[41,43,45]
            cov=coverage[name]
            summary.append(dict(assay=name,marker=gene,product_bp=bp,insert_bp=insert,
                WP_complete_exact=wp['exact'],WP_complete_WC2=wp['wc2'],WP_complete_n=wp['n'],
                core_complete_exact=core['exact'],core_complete_WC2=core['wc2'],core_complete_n=core['n'],
                other_oysters_complete_WC2=bg['wc2'],other_oysters_complete_n=bg['n'],
                WP_combined_exact=cov['exact'],WP_combined_WC2=cov['wc2'],
                WP_combined_evaluable=cov.get('evaluable_or_positive',cov['evaluable']),WP_combined_unknown=cov['unknown']))
    write(SEQ/'primer_sets.csv',sets)
    write(SEQ/'all_testing_primers.csv',oligos)
    write(SEQ/'unique_oligos.csv',[r for r in oligos if r['id']==r['unique_oligo_id']])
    write(SEQ/'id_map.csv',load(SEQ/'id_map_16S.csv')+load(COI/'sequences/id_map.csv'))
    (SEQ/'COI_SD-Mix_variants.csv').write_bytes((COI/'sequences/pool_unique.csv').read_bytes())
    (SEQ/'all_testing_primers.fasta').write_text(''.join('>'+r['id']+'\n'+r['sequence_5to3']+'\n' for r in oligos))
    write(ROOT/'results/marker_comparison.csv',summary)
    return summary


def overview(rows):
    svg=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1140 534" width="1140" height="534" role="img">
<title>MiOyster | Amplicon sizes and in silico matches on the same complete mitogenomes</title>
<rect width="1140" height="534" fill="#f4f8f8" rx="16"/>
<g font-family="Arial,Helvetica,sans-serif" fill="#14374c">
<text x="38" y="53" font-size="36" font-family="Georgia,serif">MiOyster</text>
<text x="210" y="51" font-size="18" fill="#466477">Cupped oysters  /  Mitochondrial eDNA</text>
<text x="1100" y="49" text-anchor="end" font-weight="bold" font-size="14" fill="#007969">IN SILICO  ·  16S + COI</text>
<path d="M38 76H1102" stroke="#b9d0d0"/>
<g font-size="16" font-weight="bold"><text x="38" y="110">Assay</text>
<text x="243" y="110">Product size (bp)</text>
<text x="694" y="110" text-anchor="middle">Indo-Pacific</text>
<text x="856" y="110" text-anchor="middle">Core</text>
<text x="1024" y="110" text-anchor="middle">Other oysters</text></g>
<g font-size="14" fill="#49667b" text-anchor="middle"><text x="694" y="135">Exact / 41</text>
<text x="856" y="135">Exact / 43</text><text x="1024" y="135">WC2 / 45</text></g>''']
    for n in [0,100,200,300]:
        x=244+n
        svg.append(f'<path d="M{x} 149V464" stroke="#dbe6e8"/><text font-size="13" text-anchor="middle" x="{x}" y="135">{n}</text>')
    for i,r in enumerate(sorted(rows,key=lambda z:(z['marker']!='16S',int(z['product_bp'].split('-')[0])))):
        y=173+i*43+(14 if i>=4 else 0)
        color='#007a70' if i<4 else '#3764a0'
        bp=r['product_bp'].replace('-','–')
        size=int(bp.split('–')[-1])
        svg.append(f'<text x="38" y="{y+6}" font-size="18" font-weight="bold" fill="{color}">{r["marker"]}  ·  {r["assay"].split("-",2)[2]}</text><rect x="244" y="{y-8}" width="{size}" height="16" rx="4" fill="{color}"/><text x="{254+size}" y="{y+6}" font-size="16">{bp}</text>')
        for x,k in [(694,'WP_complete_exact'),(856,'core_complete_exact'),(1024,'other_oysters_complete_WC2')]:
            svg.append(f'<text text-anchor="middle" x="{x}" y="{y+6}" font-size="19">{r[k]}</text>')
    svg.append('''<path d="M38 329H1102 M38 477H1102" stroke="#c3d5d9"/>
<text x="38" y="510" fill="#466477" font-size="15">Core includes two Atlantic records. WC2 allows up to two substitutions per primer with the final three bases compatible.</text></g></svg>''')
    return ''.join(svg)


def build():
    summary=catalogue()
    figure=overview(summary)
    (ROOT/'figures/MiOyster_overview.svg').write_text(figure)
    template=(ROOT/'docs/combined.html').read_text()
    payload={p.name:base64.b64encode(p.read_bytes()).decode('ascii') for p in
        [ROOT/'MiOyster.html',COI/'MiOyster_COI.html',SEQ/'all_testing_primers.csv',
         SEQ/'all_testing_primers.fasta',SEQ/'id_map.csv',ROOT/'results/marker_comparison.csv']}
    (ROOT/'report.html').write_text(template.replace('@@FIGURE@@',figure).replace('@@DATA@@',json.dumps(payload)))


if __name__=='__main__':
    build()
