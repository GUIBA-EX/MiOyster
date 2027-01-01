from mioyster_data import *
from docx import Document
import subprocess, re
from pypdf import PdfReader
seqs=list(csv.DictReader(open(seq/'oligos.csv')))
primers=list(csv.DictReader(open(seq/'primer_pairs.csv')))
aliases_rows=list(read(seq/'name_crosswalk.tsv'))
assert len(aliases_rows)==11
for stem,nt,figs,npg in [('MiOyster_v2',3,[3,4,5,7,8],10),('Supplementary',9,[5,8],8)]:
 d=Document(base/(stem+'.docx'));assert len(d.tables)==nt and len(d.inline_shapes)==len(figs)
 text=(base/(stem+'.md')).read_text()
 word='\n'.join(p.text for p in d.paragraphs)+'\n'+'\n'.join(c.text for t in d.tables for r in t.rows for c in r.cells)
 pdf=PdfReader(base/(stem+'.pdf'));assert len(pdf.pages)==npg
 pages=[subprocess.check_output(['pdftotext','-f',str(j),'-l',str(j),str(base/(stem+'.pdf')),'-'],text=True) for j in range(1,npg+1)]
 for j in figs:
  p=pdf.pages[j-1]
  assert any(x.get_object()['/Subtype']=='/Form' for x in p['/Resources']['/XObject'].values())
 for t in [text,word,'\n'.join(pages)]:
  for r in seqs:assert r['sequence_5to3'] in t,(stem,r['id'])
  assert not re.search('MiCucumber|Holothuroidea|sea cucumber|Working preprint|TODO',t,re.I)
 assert all(len(y.strip())>80 for y in pages)
 if nt==3:
  expected_rows=[]
  for z in primers:
   for direction in 'FR':
    pos='–'.join(format(int(z[direction+i]),',') for i in '53')
    values=[z[direction+'_id'],z[direction+'_5to3'],pos,z['degeneracy_'+direction],z['product_bp'],z['insert_bp']]
    expected_rows.append(values)
    assert all(v in pages[0] for v in values),values
  assert [[c.text for c in row.cells] for row in d.tables[0].rows[1:]]==expected_rows
  assert [r.cells[0].text for r in d.tables[1].rows[1:-1]]==[z['assay'] for z in primers]
  assert re.findall(r'[*][*]Table (\d+)\.',text)==['1','2','3']
  assert 'Table 4' not in text
  for file in [base/'MiOyster_v2.md',base.parents[1]/'README.md',base.parents[1]/'README.zh-CN.md']:
   rows=[line.strip('| ').split(' | ') for line in file.read_text().splitlines() if re.match(r'^\| (?:16S|COI)-[SL]D?_[FR] \|',line)]
   assert rows==expected_rows,file
 assert all((base/x).is_file() for x in re.findall(r'!\[.*?\]\((figures/.*?)\)',text))
 print(stem,npg,'pages,',nt,'tables,',len(figs),'vector plates, text and sequence checks passed')
assert len(list(read(out/'S16_COI_search.tsv')))==114
assert len(list(read(out/'S17_COI_unions.tsv')))==3185
assert len(list(read(out/'S18_shared_panel.tsv')))==1538
assert len(list(read(out/'S20_identity_panel.tsv')))==52
for r in read(out/'S13_binding_sites.tsv'):
 assert any(v['midori_id']==r['example'] and v['assay']==r['assay'] and v['F_template']==r['F_template'] and v['R_template']==r['R_template'] for v in read(out/'S12_products.tsv'))
print('All plotted binding-site examples have matching source records.')
title=(base/'MiOyster_v2.md').read_text().splitlines()[0][2:]
assert 'v2' not in title and title in (base/'Supplementary.md').read_text()
for stem in ['MiOyster_v2','Supplementary']:
 assert title in Document(base/(stem+'.docx')).core_properties.title
 assert title in PdfReader(base/(stem+'.pdf')).metadata.title
assert all('Fig. S2' in (base/f).read_text() for f in ['MiOyster_v2.md','Supplementary.md'])
data=list(read(out/'S21_mitogenomes.tsv'))
assert len(set(r['accession'] for r in data))==len(data)==43
assert len(set(r['label'] for r in data))==11
for k,x,y,n in [('16S-S',37,43,14),('16S-SD',43,43,14),('COI-SD',21,40,17),('COI-LD',14,36,20)]:
 c=Counter(r[k+'_state'] for r in data)
 assert set(c)<={'exact','WC1','WC2'} and c['exact']==x and c['exact']+c['WC1']==y
 seen=defaultdict(set)
 for r in data:seen[r[k+'_insert']].add(r['label'])
 assert len(seen)==n and all(len(s)==1 for s in seen.values())
pan=list(read(out/'S19_windows.tsv'))
for k,n,h,w in [('16S',274,35,201),('COI',1558,34,391)]:
 rows=[r for r in pan if r['marker']==k]
 assert len(rows)==n and sum(int(r['displayed']) for r in rows)==h and all(len(r['projection'])==w for r in rows)
for a,n in [('MiOyster_v2',5),('Supplementary',2)]:
 d=(base/(a+'.md')).read_text()
 figures=re.findall(r'!\[.*?\]\(figures/(Fig\w+).png\)',d)
 assert figures==(['FigS1','FigS2'] if n==2 else ['Fig1','Fig2','Fig3','Fig4','Fig5'])
print('Titles, window and insert panels and figure numbering passed.')

# Check MiCucumber-style IDs across the manuscript and both download formats.
expected = {r['id']:r['sequence_5to3'] for r in seqs}
assert list(expected) == [key+'_'+d for key in main.values() for d in 'FR']
def read_fasta(file):
    lines = file.read_text().splitlines()
    assert all(x.startswith('>') for x in lines[::2])
    return [(x[1:], y) for x,y in zip(lines[::2],lines[1::2],strict=True)]
for stem, prefix in [('all_testing_primers',''), ('MiOyster_S-L','MiOyster-')]:
    ids = [(prefix+k,v) for k,v in expected.items()]
    assert read_fasta(seq/(stem+'.fasta')) == ids
    with open(seq/(stem+'.csv')) as f:
        assert [(row['id'],row['sequence_5to3']) for row in csv.DictReader(f)] == ids
assert read_fasta(seq/'all_testing_primers.fasta') == list(expected.items())
assert sum((read_fasta(seq/(k+'.fasta')) for k in main.values()),[]) == list(expected.items())
table = Document(base/'MiOyster_v2.docx').tables[0]
assert [(r.cells[0].text,r.cells[1].text) for r in table.rows[1:]] == list(expected.items())
for k in main.values():
    labels = subprocess.check_output(['pdftotext',str(base/'figures'/(k+'.pdf')),'-'],text=True)
    assert all(k+'_'+d in labels for d in 'FR')
print('Primer IDs agree across Table 1, the catalogue exports and all four binding plates.')

assert all(r['16S-S_insert']==r['16S-SD_insert'] for r in data)
pairs16=list(read(out/'S22_16S_comparison.tsv'))
assert len(pairs16)==309 and sum(r['shared_insert']!='NA' for r in pairs16)==273
for d in ['16S-S','16S-SD','COI-SD','COI-LD']:
    assert any(r['assay']==d and r['group']=='target' for r in read(out/'S13_binding_sites.tsv'))
assert sum(r['16S-S_state']=='WC1' and r['16S-SD_state']=='exact' for r in pairs16)==77
print('Paired 16S states and insert checks passed.')
