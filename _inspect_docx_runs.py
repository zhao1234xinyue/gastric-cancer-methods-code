import zipfile
import xml.etree.ElementTree as ET

path = r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版.docx'
ns = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
root = ET.fromstring(zipfile.ZipFile(path).read('word/document.xml'))
paras = list(root.iter(ns + 'p'))
for idx in [2, 4, 5, 7, 8, 9, 11, 13, 15, 16, 18, 20, 21, 23, 24, 25, 27, 28, 29, 31]:
    p = paras[idx]
    print(f'\n--- P{idx+1} ---')
    for j, r in enumerate(p.findall(ns + 'r')):
        txt = ''.join(t.text or '' for t in r.iter(ns + 't'))
        sup = any(v.get(ns + 'val') == 'superscript' for v in r.iter(ns + 'vertAlign'))
        print(j, 'SUP' if sup else 'TXT', repr(txt))
