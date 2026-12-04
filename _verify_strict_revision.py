import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_marker对齐版.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_Nature级修订.docx')
ns = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'


def load(path):
    z = zipfile.ZipFile(path)
    root = ET.fromstring(z.read('word/document.xml'))
    paras = list(root.iter(ns + 'p'))
    texts = [''.join(t.text or '' for t in p.iter(ns + 't')) for p in paras]
    pprs = [ET.tostring(p.find(ns + 'pPr'), encoding='unicode') if p.find(ns + 'pPr') is not None else '' for p in paras]
    sup = sum(1 for r in root.iter(ns + 'r') if any(v.get(ns + 'val') == 'superscript' for v in r.iter(ns + 'vertAlign')))
    return z, texts, pprs, sup

zs, ot, op, os_ = load(SRC)
zn, nt, np, ns_ = load(OUT)
changed_text = [i + 1 for i, (a, b) in enumerate(zip(ot, nt)) if a != b]
changed_parts = [name for name in sorted(set(zs.namelist()) | set(zn.namelist())) if zs.read(name) != zn.read(name)]
print('paragraphs:', len(ot), '->', len(nt))
print('changed text paragraphs:', changed_text)
print('paragraph properties identical:', op == np)
print('superscript runs:', os_, '->', ns_)
print('changed zip parts:', changed_parts)
print('zip test:', zn.testzip())
for i in [6, 10, 32]:
    print(f'\nP{i}:', nt[i - 1])
