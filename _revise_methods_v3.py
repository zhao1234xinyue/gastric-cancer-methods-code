import copy
import re
import shutil
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_Nature级修订_v2.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_Nature级修订_v3.docx')
WORK = Path(r'C:\Users\赵玉森\WorkBuddy\2026-11-25-09-12-19\胃癌多组学_Methods_中文版_Nature级修订_v3.docx')

W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
XML = 'http://www.w3.org/XML/1998/namespace'
ns = '{' + W + '}'


def para_text(p):
    return ''.join(t.text or '' for t in p.iter(ns + 't'))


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


def set_heading(p, text):
    runs = p.findall(ns + 'r')
    normal = next(r for r in runs if not any(v.get(ns + 'val') == 'superscript' for v in r.iter(ns + 'vertAlign')))
    for r in runs:
        p.remove(r)
    ppr = p.find(ns + 'pPr')
    insert_idx = list(p).index(ppr) + 1 if ppr is not None else 0
    p.insert(insert_idx, make_run(text, normal))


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

assert 'Monocle2 轨迹重建' in para_text(paras[14]), para_text(paras[14])
assert 'Slingshot 轨迹推断' in para_text(paras[17]), para_text(paras[17])
assert '传统 WGCNA' in para_text(paras[21]), para_text(paras[21])
assert 'hdWGCNA 共表达网络' in para_text(paras[19]), para_text(paras[19])
assert para_text(paras[54]).startswith('[22]'), para_text(paras[54])

set_heading(paras[14], '6. 细胞轨迹分析')
set_heading(paras[19], '7. hdWGCNA 共表达网络与模块分析')
set_heading(paras[22], '8. CellChat 与 NicheNet 细胞通讯分析')
set_heading(paras[26], '9. 配体–受体–转录因子–靶基因调控网络的构建')
set_heading(paras[30], '10. 统计学与可重复性')

parent_map = {child: parent for parent in root.iter() for child in list(parent)}
for idx in [18, 22, 55]:
    p = paras[idx - 1]
    parent_map[p].remove(p)

for t in root.iter(ns + 't'):
    if t.text:
        t.text = re.sub(r'\[(23|24|25)\]', lambda m: f'[{int(m.group(1)) - 1}]', t.text)

new_xml = b'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n' + ET.tostring(root, encoding='utf-8')
with zipfile.ZipFile(SRC, 'r') as zin, zipfile.ZipFile(OUT, 'w') as zout:
    for item in zin.infolist():
        data = new_xml if item.filename == 'word/document.xml' else zin.read(item.filename)
        zout.writestr(item, data)
shutil.copy2(OUT, WORK)
print(f'WROTE: {OUT}')
