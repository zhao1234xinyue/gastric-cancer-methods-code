import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_参考NG方法修改.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_marker对齐版.docx')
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
p9 = nt[8]
checks = {
    'GMC_MUC6_LIPF': '颈黏液细胞（MUC6、LIPF）' in p9,
    'no_TFF2_in_GMC': 'MUC6、TFF2' not in p9,
    'Fibro_trimmed': '成纤维细胞（LUM、DCN、COL1A2、COL1A1、COL3A1）' in p9,
    'SMC_trimmed': '平滑肌细胞（MYL9、CALD1、ACTA2、TPM2、TAGLN）' in p9,
    'Endo_trimmed': '内皮细胞（CLDN5、EMCN、VWF、RAMP2、PLVAP）' in p9,
    'T_CD3E': 'T 细胞（CD3D、CD2、CD3E）' in p9,
}
print('marker checks:', checks)
