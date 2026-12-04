"""Convert a Methods markdown (headings + paragraphs + inline code) into the
Nature-style HTML layout used by the workbuddy-docx html-to-doc pipeline.
"""
import html
import re
import sys
import pathlib


def inline(text: str) -> str:
    # `code` spans -> <code>; <sup>...</sup> -> real superscript; else escaped.
    out = []
    for seg in re.split(r'(<sup>.*?</sup>)', text):
        if seg.startswith("<sup>") and seg.endswith("</sup>"):
            out.append(seg)  # keep as-is for superscript citation markers
            continue
        parts = seg.split("`")
        for k, p in enumerate(parts):
            esc = html.escape(p, quote=False)
            if k % 2 == 1:
                out.append("<code>" + esc + "</code>")
            else:
                out.append(esc)
    return "".join(out)


def md_to_body(md_text: str):
    lines = md_text.split("\n")
    out = []
    h2_titles = []
    for ln in lines:
        ln = ln.rstrip()
        if not ln.strip():
            continue
        if ln.startswith("# "):
            out.append("<h1>" + inline(ln[2:].strip()) + "</h1>")
        elif ln.startswith("## "):
            t = ln[3:].strip()
            h2_titles.append(t)
            out.append("<h2>" + inline(t) + "</h2>")
        elif ln.startswith("### "):
            out.append("<h3>" + inline(ln[4:].strip()) + "</h3>")
        else:
            out.append("<p>" + inline(ln.strip()) + "</p>")
    return "\n  ".join(out), h2_titles


def build(md_path: str, html_path: str, template_path: str, title: str, cover_subtitle: str):
    md = pathlib.Path(md_path).read_text(encoding="utf-8")
    tpl = pathlib.Path(template_path).read_text(encoding="utf-8")
    style = re.search(r"<style>.*?</style>", tpl, re.S).group(0)
    # Nature-style superscript citations: raised, slightly smaller.
    style = style.replace("</style>", "sup { font-size: 0.75em; vertical-align: super; line-height: 0; }\n</style>")
    body, h2s = md_to_body(md)

    toc_items = "".join(
        '    <li><a href="#sec-%d">%s</a></li>\n' % (i, inline(t))
        for i, t in enumerate(h2s, 1)
    )
    doc = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="docx-page-size" content="A4">
<title>{html.escape(title, quote=True)}</title>
{style}
</head>
<body>

<section role="cover">
  <p style="font-family:var(--ff-heading);font-size:var(--fs-cover-title);font-weight:var(--fw-bold);color:var(--color-primary);text-align:center;text-indent:0;margin-top:5cm">{html.escape(title)}</p>
  <p style="font-family:var(--ff-body);font-size:var(--fs-cover-subtitle);color:var(--color-muted);text-align:center;text-indent:0">{html.escape(cover_subtitle)}</p>
</section>

<section role="cover">
<nav class="doc-toc" aria-label="Table of contents">
  <p class="toc-title">Contents</p>
  <ol class="toc-list">
{toc_items}  </ol>
</nav>
</section>

<section role="body" data-page-restart="1">
  {body}
</section>

</body>
</html>
'''
    pathlib.Path(html_path).write_text(doc, encoding="utf-8")
    print("written", html_path, "chars", len(doc), "h2", len(h2s))


if __name__ == "__main__":
    build(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
