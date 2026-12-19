"""Offline consistency checks using only Python's standard library."""
import base64
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree

ROOT=Path(__file__).resolve().parents[1]
COI=ROOT/'markers/COI'
S=ROOT/'sequences'


def rows(path, sep=','):
    with path.open(newline='',encoding='utf-8') as h:
        return list(csv.DictReader(h,delimiter=sep))


def fasta(path):
    entries={}
    for rec in path.read_text().split('>')[1:]:
        head,*seq=rec.splitlines()
        name=head.split()[0]
        assert name not in entries, name
        entries[name]=''.join(seq)
    return entries


def check():
    if not __debug__:
        raise RuntimeError('Run without -O')
    allseq=fasta(S/'all_testing_primers.fasta')
    records=rows(S/'all_testing_primers.csv')
    assert len(records)==len(allseq)==22
    assert allseq=={r['id']:r['sequence_5to3'] for r in records}
    assert allseq==fasta(S/'primers.fasta')|fasta(COI/'sequences/primers.fasta')|fasta(COI/'sequences/pool.fasta')
    unique={r['id']:r['sequence_5to3'] for r in rows(S/'unique_oligos.csv')}
    assert len(unique)==len(set(allseq.values()))==20
    assert all(unique[r['unique_oligo_id']]==r['sequence_5to3'] for r in records)
    assert len(rows(S/'COI_SD-Mix_variants.csv'))==27
    names={r['new_id'] for r in rows(S/'id_map.csv') if r['kind']=='assay'}
    assert names=={r['assay'] for r in rows(S/'primer_sets.csv')}=={r['assay'] for r in rows(ROOT/'results/marker_comparison.csv')}
    assert len(names)==7
    for base in (ROOT,COI):
        report=json.loads((base/'results/crosscheck.json').read_text())
        assert report['status']=='PASS'
        for path,sha in report['input_sha256'].items():
            assert hashlib.sha256((base/path).read_bytes()).hexdigest()==sha,path
    for name in names:
        base=COI if name.startswith('MiOyster-COI-') else ROOT
        path=base/'sequences'/(name+'_inserts.fasta')
        assert path.exists() and len(fasta(path))>0
        if '--lookup' in sys.argv:
            reply=subprocess.check_output([sys.executable,str(ROOT/'scripts/lookup.py'),name,str(path)],text=True)
            assert 'unassigned' not in reply and len(reply.splitlines())>1
    for p in [*ROOT.glob('*.md'), *ROOT.glob('docs/*.md'), *S.glob('*.md'), *COI.glob('*.md'), *COI.glob('docs/*.md')]:
        for link in re.findall(r'\]\(([^ )]+)\)',p.read_text()):
            if '://' not in link and not link.startswith(('#','mailto:')):
                assert (p.parent/link.split('#')[0]).exists(),(p,link)
    html=(ROOT/'report.html').read_text()
    payload=json.loads(html.split('const data=',1)[1].split(';\n',1)[0])
    for p in [ROOT/'MiOyster.html',COI/'MiOyster_COI.html',ROOT/'results/marker_comparison.csv',S/'all_testing_primers.csv',S/'all_testing_primers.fasta',S/'id_map.csv']:
        assert base64.b64decode(payload[p.name])==p.read_bytes(),p
    ElementTree.parse(ROOT/'figures/MiOyster_overview.svg')
    print('PASS: 7 assays, 22 primer IDs, 20 unique sequences, 27 Mix variants, both independent scans, offline report and local links')


if __name__=='__main__':
    check()
