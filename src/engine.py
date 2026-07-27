"""Static site engine for NGS Tutorial by Ankur."""
import html
import os
import re

try:
    from flowdetails import D as FLOW_DETAILS
except Exception:
    FLOW_DETAILS = {}

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

NAV = [
    ("Getting started", [
        ("index.html", "Home &amp; roadmap"),
        ("basics.html", "1. Sequencing basics"),
        ("platforms.html", "2. Platforms &amp; chemistries"),
        ("formats.html", "3. File formats"),
        ("linux.html", "4. Linux &amp; setup"),
    ]),
    ("Core workflows", [
        ("qc.html", "5. QC &amp; trimming"),
        ("alignment.html", "6. Alignment"),
        ("variants.html", "7. DNA variant calling"),
        ("sv-cnv.html", "8. SV &amp; CNV"),
        ("rnaseq.html", "9. Bulk RNA-seq"),
        ("scrnaseq.html", "10. Single-cell RNA-seq"),
        ("epigenomics.html", "11. ChIP / ATAC / CUT&amp;RUN"),
        ("methylation.html", "12. Methylation"),
        ("metagenomics.html", "13. Metagenomics"),
        ("longread.html", "14. Long reads"),
        ("assembly.html", "15. De novo assembly"),
    ]),
    ("Level up", [
        ("plants.html", "16. Plant &amp; crop genomics"),
        ("stats.html", "17. Statistics"),
        ("pipelines.html", "18. Nextflow &amp; Snakemake"),
        ("projects.html", "19. Practice projects"),
        ("cheatsheet.html", "Command cheat sheet"),
        ("glossary.html", "Glossary"),
        ("resources.html", "Free resources"),
    ]),
]

PAGE_ORDER = [p for _, items in NAV for p, _ in items]
PAGE_TITLES = {p: re.sub("<[^>]+>", "", t) for _, items in NAV for p, t in items}

TEMPLATE = """<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title} &middot; NGS Tutorial by Ankur</title>
<meta name="description" content="{desc}">
<link rel="preload" href="assets/fonts/source-serif-4-700.woff2" as="font" type="font/woff2" crossorigin>
<link rel="preload" href="assets/fonts/inter-400.woff2" as="font" type="font/woff2" crossorigin>
<link rel="stylesheet" href="assets/fonts.css">
<link rel="stylesheet" href="assets/style.css">
<link rel="icon" href="data:image/svg+xml,<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 100 100'><text y='.9em' font-size='90'>&#129516;</text></svg>">
</head>
<body>
<a class="skip" href="#main">Skip to content</a>
<header class="topbar">
  <button id="navToggle" aria-label="Toggle navigation">&#9776;</button>
  <a class="brand" href="index.html"><span class="bmark">NGS</span><b>Tutorial</b><span class="byline">by Ankur</span></a>
  <div class="search-wrap"><input id="search" type="search" placeholder="Filter chapters&hellip;" autocomplete="off"></div>
  <button id="themeToggle" aria-label="Toggle theme" title="Toggle light/dark">&#9789;</button>
</header>
<div class="layout">
  <nav id="sidebar" class="sidebar">{nav}</nav>
  <main id="main" class="content">
    <div class="crumbs">Home / {title}</div>
    {body}
    <nav class="pager">{pager}</nav>
    <footer class="foot">
      <p><strong>NGS Tutorial by Ankur</strong> &mdash; a free, open, offline-capable course in next-generation sequencing analysis.</p>
      <p class="muted">All commands are illustrative teaching examples. Always check the current documentation of each tool
      and validate parameters against your own data, reference build and experimental design.</p>
    </footer>
  </main>
  <aside class="toc"><div class="toc-title">On this page</div><ul id="tocList"></ul></aside>
</div>
<script src="assets/app.js"></script>
</body>
</html>
"""


def build_nav(current):
    out = []
    for section, items in NAV:
        out.append(f'<div class="nav-sec">{section}</div><ul>')
        for href, label in items:
            cls = ' class="active"' if href == current else ""
            out.append(f'<li><a href="{href}"{cls} data-nav>{label}</a></li>')
        out.append("</ul>")
    return "\n".join(out)


def build_pager(current):
    if current not in PAGE_ORDER:
        return ""
    i = PAGE_ORDER.index(current)
    prev_l = nxt_l = ""
    if i > 0:
        p = PAGE_ORDER[i - 1]
        prev_l = f'<a class="pg prev" href="{p}"><span>&larr; Previous</span><b>{PAGE_TITLES[p]}</b></a>'
    if i < len(PAGE_ORDER) - 1:
        n = PAGE_ORDER[i + 1]
        nxt_l = f'<a class="pg next" href="{n}"><span>Next &rarr;</span><b>{PAGE_TITLES[n]}</b></a>'
    return prev_l + nxt_l


def write_page(filename, title, body, desc="Learn next-generation sequencing analysis for free."):
    htmlstr = TEMPLATE.format(title=title, desc=desc, nav=build_nav(filename),
                              body=body, pager=build_pager(filename))
    with open(os.path.join(OUT, filename), "w", encoding="utf-8") as fh:
        fh.write(htmlstr)
    return filename


# ---------- content helpers ----------

def h1(text, sub=""):
    reset_figures()
    s = f'<p class="lede">{sub}</p>' if sub else ""
    return f'<h1>{text}</h1>{s}'


def slug(text):
    return re.sub(r"[^a-z0-9]+", "-", re.sub("<[^>]+>", "", text).lower()).strip("-")


def h2(text):
    return f'<h2 id="{slug(text)}">{text}</h2>'


def h3(text):
    return f'<h3 id="{slug(text)}">{text}</h3>'


def p(text):
    return f"<p>{text}</p>"


def ul(items):
    return "<ul class=\"bullets\">" + "".join(f"<li>{i}</li>" for i in items) + "</ul>"


def ol(items):
    return "<ol class=\"steps\">" + "".join(f"<li>{i}</li>" for i in items) + "</ol>"


def code(text, lang="bash", label=None):
    label = label or lang
    esc = html.escape(text.strip("\n"), quote=False)
    return (f'<div class="codeblock"><div class="cb-head"><span class="cb-lang">{label}</span>'
            f'<button class="copy" type="button">Copy</button></div>'
            f'<pre><code class="lang-{lang}">{esc}</code></pre></div>')


def out(text, label="terminal output"):
    esc = html.escape(text.strip("\n"), quote=False)
    return (f'<div class="codeblock output"><div class="cb-head"><span class="cb-lang">{label}</span>'
            f'<button class="copy" type="button">Copy</button></div><pre><code>{esc}</code></pre></div>')


def note(text, kind="note", title=None):
    titles = {"note": "Note", "tip": "Pro tip", "warn": "Watch out", "key": "Key idea"}
    t = title or titles.get(kind, "Note")
    return f'<div class="callout {kind}"><div class="c-title">{t}</div><div>{text}</div></div>'


def table(headers, rows, cls=""):
    th = "".join(f"<th>{h}</th>" for h in headers)
    tr = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return f'<div class="tablewrap"><table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table></div>'


def flow(title, steps, tag="Workflow"):
    """Interactive step-through flowchart.

    steps: list of (label, meta) or (label, meta, detail_html).
    Each node is a button that expands an explanatory panel.
    """
    nodes = []
    for i, st in enumerate(steps):
        label, meta = st[0], st[1]
        detail = st[2] if len(st) > 2 else FLOW_DETAILS.get((title, i), "")
        nid = f"{slug(title)}-{i}"
        det_html = ""
        if detail:
            det_html = (f'<div class="fdetail" id="{nid}-d"><div class="fdetail-in">{detail}</div></div>')
        nodes.append(
            f'<button class="fnode" type="button" aria-expanded="false" '
            f'aria-controls="{nid}-d" data-step="{i}">'
            f'<span class="fnum"><span>{i+1}</span></span>'
            f'<span class="fbody"><b>{label}</b><span class="fmeta">{meta}</span></span>'
            f'<span class="fchev">&#9654;</span></button>{det_html}')
        if i < len(steps) - 1:
            nodes.append('<div class="farrow">&#9660;</div>')
    n = len(steps)
    return (f'<figure class="flow" data-flow data-total="{n}">'
            f'<figcaption><span class="fig-tag">{tag}</span>{title}'
            f'<span class="fig-hint">Click any step for details</span></figcaption>'
            f'<div class="flow-body">{"".join(nodes)}</div>'
            f'<div class="flow-foot">'
            f'<button type="button" data-fprev disabled>&larr; Prev</button>'
            f'<button type="button" data-fnext>Next step &rarr;</button>'
            f'<span class="flow-prog"><i></i></span>'
            f'<span class="flow-count">0 / {n}</span>'
            f'<button type="button" data-freset>Reset</button>'
            f'</div></figure>')


SIM = "Simulated from realistic distributions to illustrate what real output looks like."

_FIGN = {"n": 0}


def figure(src, caption, alt=None, note_=None, width=None):
    """Numbered scientific figure with caption.

    src: filename inside assets/fig/  |  caption: sentence describing it
    note_: optional smaller line (e.g. 'Simulated for illustration')
    """
    _FIGN["n"] += 1
    num = _FIGN["n"]
    alt = alt or re.sub("<[^>]+>", "", caption)
    w = f' style="max-width:{width}px"' if width else ""
    sub = f'<span class="fig-note">{note_}</span>' if note_ else ""
    return (f'<figure class="sfig"{w}>'
            f'<div class="sfig-img"><img src="assets/fig/{src}" alt="{alt}" loading="lazy"></div>'
            f'<figcaption><b>Figure {num}.</b> {caption}{sub}</figcaption></figure>')


def reset_figures():
    _FIGN["n"] = 0


def cards(items):
    """items: list of (emoji, title, text, href|None)"""
    out_ = []
    for emo, t, txt, href in items:
        inner = f'<div class="card-ico">{emo}</div><h4>{t}</h4><p>{txt}</p>'
        if href:
            out_.append(f'<a class="card" href="{href}">{inner}<span class="go">Open &rarr;</span></a>')
        else:
            out_.append(f'<div class="card">{inner}</div>')
    return f'<div class="cards">{"".join(out_)}</div>'


def kv(pairs):
    return '<dl class="kv">' + "".join(f"<dt>{k}</dt><dd>{v}</dd>" for k, v in pairs) + "</dl>"


def details(summary, body):
    return f'<details class="acc"><summary>{summary}</summary><div class="acc-body">{body}</div></details>'
