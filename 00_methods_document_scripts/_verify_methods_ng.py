import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_参考NG方法修改.docx')
W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
ns = '{' + W + '}'


def load(path):
    z = zipfile.ZipFile(path)
    bad = z.testzip()
    xml = z.read('word/document.xml')
    root = ET.fromstring(xml)
    paras = list(root.iter(ns + 'p'))
    texts = [''.join(t.text or '' for t in p.iter(ns + 't')) for p in paras]
    sup = sum(1 for r in root.iter(ns + 'r') if any(v.get(ns + 'val') == 'superscript' for v in r.iter(ns + 'vertAlign')))
    pprs = [ET.tostring(p.find(ns + 'pPr'), encoding='unicode') if p.find(ns + 'pPr') is not None else '' for p in paras]
    return z, texts, sup, pprs, root

zs, otexts, osup, opprs, oroot = load(SRC)
zn, ntexts, nsup, npprs, nroot = load(OUT)

print('SRC size:', SRC.stat().st_size)
print('OUT size:', OUT.stat().st_size)
print('SRC zip test:', zs.testzip())
print('OUT zip test:', zn.testzip())
print('Paragraph count:', len(otexts), '->', len(ntexts))
print('Superscript runs:', osup, '->', nsup)
print('Paragraph properties identical:', opprs == npprs)

src_names = set(zs.namelist())
out_names = set(zn.namelist())
print('Zip parts identical set:', src_names == out_names)
changed = [name for name in sorted(src_names) if zs.read(name) != zn.read(name)]
print('Changed zip parts:', changed)

joined = '\n'.join(ntexts)
print('CD3E fixed:', 'CD3D、CD2、CD3E' in joined and 'CD3D、CD2、CD3D' not in joined)
print('Old meta wording removed:', 'meta数据' not in joined)
print('Section count:', len(re.findall(r'^\d+\. ', '\n'.join(ntexts), flags=re.M)))
print('\n--- revised key paragraphs ---')
for i in [2, 3, 5, 6, 9, 24, 27, 32]:
    print(f'P{i}: {ntexts[i-1]}')
