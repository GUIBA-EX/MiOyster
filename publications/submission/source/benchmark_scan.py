"""Replay the MiOyster v1 scanner on the two original MIDORI2 libraries and 43 mitogenomes."""
from pathlib import Path
import csv, gzip, itertools, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from mioyster_data import out, read
csv.field_size_limit(5000000)
db,tmp=map(lambda s:Path(s).resolve(),sys.argv[1:3])
tmp.mkdir(exist_ok=True,parents=True)
tests=list(read(out/'S23_benchmark_primers.tsv'))
cpp=Path(__file__).with_name('scan.cpp').read_text()
for mode in ['main','diagnostic']:
    path=tmp/(mode+'.cpp')
    path.write_text(cpp if mode=='main' else cpp.replace('450','600'))
    subprocess.run(['c++','-std=c++17','-O3',path,'-o',tmp/mode],check=True)
def records(path):
    with gzip.open(path,'rb') as fh:
        buf=b'\n'
        while block:=fh.read(4194304):
            pieces=(buf+block).split(b'\n>')
            buf=pieces.pop()
            for piece in pieces:
                if piece:
                    h,s=piece.split(b'\n',1)
                    yield h,b''.join(s.split()).upper()
        h,s=buf.split(b'\n',1)
        yield h,b''.join(s.split()).upper()
def run(d,marker):
    for mode in ['main','diagnostic']:
        assays=[r for r in tests if r['panel']==mode and (marker=='complete' or marker==r['marker'])]
        if not assays: continue
        (d/'sequences').mkdir(exist_ok=True)
        with open(d/'sequences/assays.tsv','w') as f:
            print('assay\tF\tR',file=f)
            for r in assays: print(r['assay'],r['F_5to3'],r['R_5to3'],sep='\t',file=f)
        with open(d/(mode+'.tsv'),'wb') as f:
            subprocess.run([tmp/mode],cwd=d,stdout=f,check=True)
    print(marker,d.name,flush=True)
d=tmp/'complete'
(d/'data').mkdir(parents=True,exist_ok=True)
ids={r['accession'] for r in read(out/'S21_mitogenomes.tsv')}
with open(d/'data/panel.tsv','w') as f:
    print('id\tsequence\tcircular',file=f)
    for r in read(out/'reference_panel.tsv.gz'):
        if r['accession'] in ids:
            print(r['accession'],r['sequence'],r['circular'],sep='\t',file=f)
            ids.remove(r['accession'])
assert not ids
run(d,'complete')
with ThreadPoolExecutor(6) as pool:
    futures=[]
    for lib,marker,count in [('lrRNA','16S',475603),('CO1','COI',3240715)]:
        path=db/(lib+'.gz')
        wd=tmp/marker
        wd.mkdir(exist_ok=True)
        it=records(path)
        n=0
        with open(wd/'headers','wb') as hd:
            for j in itertools.count():
                chunk=list(itertools.islice(it,100000))
                if not chunk:break
                d=wd/f'{j:03d}'
                (d/'data').mkdir(parents=True,exist_ok=True)
                with open(d/'data/panel.tsv','wb') as f:
                    f.write(b'id\tsequence\tcircular\n')
                    for h,s in chunk:
                        n+=1
                        hd.write(h+b'\n')
                        f.write(str(n).encode()+b'\t'+s+b'\t0\n')
                futures.append(pool.submit(run,d,marker))
            if n != count:
                raise ValueError(f"{lib}: expected {count} records, found {n}")
    for f in futures:f.result()
print('Verified record totals for both libraries.')
