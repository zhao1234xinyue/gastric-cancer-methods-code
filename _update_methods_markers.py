import copy
import re
import shutil
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_参考NG方法修改.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_marker对齐版.docx')
WORK = Path(r'C:\Users\赵玉森\WorkBuddy\2026-11-25-09-12-19\胃癌多组学_Methods_中文版_marker对齐版.docx')

W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
XML = 'http://www.w3.org/XML/1998/namespace'
ns = '{' + W + '}'
TARGET_PARA = 9

NEW_TEXT = (
    '细胞类型依据经典标志基因进行人工注释。基于对数归一化矩阵，计算 14 类主要细胞群标志基因的逐基因 z-score；'
    '将各细胞类型内的得分取平均后，把每个细胞簇归入平均得分最高的类型。标志基因组合如下：'
    '颈黏液细胞（MUC6、LIPF）、表面黏液细胞（GKN1、TFF1、MUC5AC）、肠内分泌细胞（CHGA、CHGB、SCG2、SCG5）、'
    '增殖细胞（MKI67、STMN1、TOP2A）、癌细胞（KRT17、OLFM4、CEACAM5）、T 细胞（CD3D、CD2、CD3E）、'
    'B 细胞（MS4A1、CD79A、CD74、HLA-DRA）、浆细胞（JCHAIN、MZB1、SDC1）、NK 细胞（GNLY、NKG7、KLRD1、GZMB）、'
    '巨噬细胞（CD68、CD163、MRC1、CSF1R、C1QA、C1QB、C1QC、APOE）、成纤维细胞（LUM、DCN、COL1A2、COL1A1、COL3A1）、'
    '平滑肌细胞（MYL9、CALD1、ACTA2、TPM2、TAGLN）、内皮细胞（CLDN5、EMCN、VWF、RAMP2、PLVAP）'
    '和肥大细胞（TPSAB1、CPA3、MS4A2、GATA2）。'
)


def make_run(text, template):
    r = ET.Element(ns + 'r')
    rpr = template.find(ns + 'rPr')
    if rpr is not None:
        r.append(copy.deepcopy(rpr))
    t = ET.SubElement(r, ns + 't')
    if text[:1].isspace() or text[-1:].isspace():
        t.set('{' + XML + '}space', 'preserve')
    t.text = text
    return r


xml_bytes = zipfile.ZipFile(SRC).read('word/document.xml')
xml_text = xml_bytes.decode('utf-8')
head = xml_text[:xml_text.find('>') + 1]
for prefix, uri in re.findall(r'xmlns:([A-Za-z0-9_.-]+)="([^"]+)"', head):
    ET.register_namespace(prefix, uri)
m = re.search(r'xmlns="([^"]+)"', head)
if m:
    ET.register_namespace('', m.group(1))

root = ET.fromstring(xml_bytes)
paras = list(root.iter(ns + 'p'))
p = paras[TARGET_PARA - 1]
runs = p.findall(ns + 'r')
normal_template = next(r for r in runs if not any(v.get(ns + 'val') == 'superscript' for v in r.iter(ns + 'vertAlign')))
for r in runs:
    p.remove(r)
ppr = p.find(ns + 'pPr')
insert_idx = list(p).index(ppr) + 1 if ppr is not None else 0
p.insert(insert_idx, make_run(NEW_TEXT, normal_template))

new_xml = b'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n' + ET.tostring(root, encoding='utf-8')
with zipfile.ZipFile(SRC, 'r') as zin, zipfile.ZipFile(OUT, 'w') as zout:
    for item in zin.infolist():
        data = new_xml if item.filename == 'word/document.xml' else zin.read(item.filename)
        zout.writestr(item, data)
shutil.copy2(OUT, WORK)
print(f'WROTE: {OUT}')
