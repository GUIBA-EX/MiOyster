from pathlib import Path
import pymupdf as fitz
pub=Path(__file__).resolve().parents[1]
for d in ['figures','matching']:
    for f in (pub/d).glob('*.pdf'):
        pdf=fitz.open(f)
        pdf[0].get_pixmap(dpi=240 if d=='figures' else 150).save(str(f.with_suffix('.png')))
