import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_Nature级修订_v2.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_Nature级修订_v3.docx')
ns = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
REMOVED = {18, 22, 55}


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
kept_op = [v for i, v in enumerate(op, 1) if i not in REMOVED]
changed_parts = [name for name in sorted(set(zs.namelist()) | set(zn.namelist())) if zs.read(name) != zn.read(name)]
refs = [x for x in nt if re.match(r'^\[\d+\]', x)]
print('paragraphs:', len(ot), '->', len(nt), '(expected 55)')
print('kept paragraph properties identical:', kept_op == np)
print('superscript runs:', os_, '->', ns_)
print('changed zip parts:', changed_parts)
print('zip test:', zn.testzip())
print('section headings:', [x for x in nt if re.match(r'^\d+\. ', x)])
print('reference labels:', refs)
print('trajectory check:', '6. 细胞轨迹分析' in nt, 'Slingshot[20]' in '\n'.join(nt), '7. Slingshot 轨迹推断' not in '\n'.join(nt))
print('WGCNA check:', '传统 WGCNA' not in '\n'.join(nt), 'Langfelder' not in '\n'.join(nt), 'hdWGCNA 共表达网络与模块分析' in nt)
print('citation range:', sorted(set(int(n) for n in re.findall(r'\[(\d+)\]', '\n'.join(nt)))))
