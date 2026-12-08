"""Render the authoritative Markdown reports as self-contained HTML and PDF.

Run from any directory:
    python atorvastatin/build_report.py
    python atorvastatin/build_report.py --pdf

HTML requires markdown-it-py and lxml. PDF additionally requires WeasyPrint
or Playwright with Chromium. No model weights, credentials, or GPU are used.
"""
from __future__ import annotations

import argparse
import base64
import html
import importlib.util
import logging
import mimetypes
import re
import shutil
from pathlib import Path
from urllib.parse import urlparse

from lxml import etree
from lxml import html as lhtml
from markdown_it import MarkdownIt

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "atorvastatin"
HERE = Path(__file__).resolve().parent
REPO = "https://github.com/micababu/cellgemma-atorvastatin-smiles"

CSS = r"""
:root{--ink:#172925;--green:#006756;--muted:#52665e;--line:#c8d6cf;
      --paper:#fff;--wash:#f2f6f3;--amber:#9a5c14;--soft:#e6eeea}
*{box-sizing:border-box}html{scroll-behavior:smooth;scroll-padding-top:5rem}
body{margin:0;background:var(--paper);color:var(--ink);font:17px/1.65 Arial,Helvetica,sans-serif}
a{color:var(--green);text-decoration-thickness:1px;text-underline-offset:3px;overflow-wrap:anywhere}
a:hover{color:#003d33}a:focus-visible{outline:3px solid #bc8c44;outline-offset:4px}
.topline{border-top:8px solid var(--green);border-bottom:1px solid var(--line);background:#fff}
.topline-inner{max-width:1120px;margin:auto;padding:17px 30px;display:flex;justify-content:space-between;gap:20px;
align-items:center;font-size:12px;letter-spacing:.11em;text-transform:uppercase;font-weight:700}
.brand{font-size:17px;letter-spacing:.2em;color:var(--green)}
.header{max-width:1050px;margin:0 auto;padding:56px 32px 38px}
.eyebrow{font-size:12px;font-weight:700;letter-spacing:.12em;text-transform:uppercase;color:var(--green);margin:0 0 15px}
h1{font-size:clamp(34px,4.7vw,56px);line-height:1.07;letter-spacing:-.035em;margin:0 0 22px;max-width:970px;font-weight:700}
.byline{font-size:14px;color:var(--muted);margin:0 0 22px}
.subtitle{font-size:21px;line-height:1.35;color:var(--muted);margin:0 0 16px}
.actions{display:flex;flex-wrap:wrap;gap:10px;font-size:13px;font-weight:700}
.actions a{display:inline-block;border:1px solid var(--line);border-radius:3px;padding:8px 13px;text-decoration:none}
.actions a:first-child{background:var(--green);border-color:var(--green);color:white}
.layout{max-width:1120px;margin:0 auto;display:grid;grid-template-columns:190px minmax(0,1fr);gap:42px;padding:0 30px 70px}
.toc{font-size:12px;line-height:1.5;align-self:start;position:sticky;top:24px;padding-top:5px;border-top:2px solid var(--green)}
.toc h2{font-size:11px;letter-spacing:.1em;text-transform:uppercase;margin:12px 0;color:var(--muted)}
.toc a{display:block;color:var(--muted);padding:6px 0;text-decoration:none}.toc a:hover{color:var(--green)}
main{min-width:0}main>:first-child{margin-top:0}
h2{font-size:26px;line-height:1.2;letter-spacing:-.025em;margin:45px 0 17px;border-top:1px solid var(--line);padding-top:22px;color:var(--green)}
h3{font-size:19px;line-height:1.3;margin:29px 0 12px;color:var(--ink)}
h4{font-size:17px;line-height:1.3;margin:22px 0 10px}
p{margin:0 0 17px}li{margin:5px 0}ul,ol{padding-left:24px;margin:0 0 20px}
strong{font-weight:700}em{font-style:italic}
blockquote{margin:25px 0;padding:18px 22px;border-left:4px solid var(--green);background:var(--wash);font-size:18px;line-height:1.55}
blockquote p:last-child{margin-bottom:0}
.table-scroll{overflow:auto;width:100%;margin:22px 0 27px}
table{width:100%;border-collapse:collapse;font-size:13px;line-height:1.45;font-variant-numeric:tabular-nums}
th,td{text-align:left;vertical-align:top;padding:10px 11px;border-bottom:1px solid var(--line)}
thead th{color:var(--green);font-size:12px;border-top:2px solid var(--green);font-weight:700;background:var(--wash)}
tbody tr:nth-child(even){background:#f8faf8}td:first-child{font-weight:500}
figure{margin:27px 0 30px;border:1px solid var(--line);padding:12px;background:white}
figure img{display:block;width:100%;height:auto;max-height:700px;object-fit:contain}
figcaption{font-size:12px;line-height:1.5;color:var(--muted);padding:8px 5px 0}
p>img{max-width:100%;height:auto}img{max-width:100%}
code{font:12px/1.55 "DejaVu Sans Mono",Consolas,monospace;background:var(--wash);padding:2px 4px;overflow-wrap:anywhere;word-break:break-word}
pre{white-space:pre-wrap;overflow-wrap:anywhere;background:var(--wash);padding:15px 18px;font-size:12px;border-left:2px solid var(--line)}
pre code{padding:0;background:none}hr{border:0;border-top:1px solid var(--line);margin:30px 0}
.references{font-size:13px;line-height:1.5}.references li{margin:9px 0}
footer{border-top:1px solid var(--line);background:var(--wash);padding:24px 30px;color:var(--muted);font-size:12px}
footer>div{max-width:1060px;margin:auto;display:flex;justify-content:space-between;gap:25px;flex-wrap:wrap}
@media(max-width:850px){.layout{grid-template-columns:1fr;gap:24px;padding:0 22px 45px}.toc{position:static;display:flex;flex-wrap:wrap;gap:0 16px;font-size:11px}.toc h2{width:100%;margin-bottom:0}.toc a{padding:4px 0}.header{padding:35px 22px 27px}body{font-size:16px}.topline-inner{padding:14px 22px}figure{padding:5px}h2{font-size:24px}th,td{padding:8px}table{font-size:12px}}
@media(prefers-reduced-motion:reduce){html{scroll-behavior:auto}}
@page{size:A4;margin:16mm 17mm 18mm}
@media print{
  body{font-size:10pt;line-height:1.42;background:white;-webkit-print-color-adjust:exact;print-color-adjust:exact}
  .topline{border-top:3px solid var(--green)}.topline-inner{padding:0 0 8px;font-size:8pt;max-width:none}.brand{font-size:12pt}
  .header{max-width:none;padding:17px 0 15px}.eyebrow{font-size:8pt;margin-bottom:10px}
  h1{font-size:29pt;line-height:1.08;letter-spacing:-.025em;margin-bottom:12px}
  .byline{font-size:8.5pt;margin:0}.subtitle{font-size:12pt;margin:0 0 10px}.actions,.toc{display:none!important}
  .layout{display:block;max-width:none;margin:0;padding:0}
  h2{font-size:17pt;line-height:1.18;margin:24px 0 10px;padding-top:12px;break-after:avoid}
  h3{font-size:12pt;margin:17px 0 8px;break-after:avoid}h4{font-size:10.5pt;break-after:avoid}
  p{margin-bottom:10px;orphans:3;widows:3}li{margin:3px 0}ul,ol{margin-bottom:12px;padding-left:18px}
  blockquote{margin:15px 0;padding:11px 14px;font-size:11pt;break-inside:avoid}
  .table-scroll{overflow:visible;margin:13px 0 16px;break-inside:avoid}table{font-size:8pt;line-height:1.32;width:100%;table-layout:auto}
  th,td{padding:6px 6px}thead th{font-size:7.8pt}thead{display:table-header-group}tr{break-inside:avoid}
  figure{margin:16px 0 18px;padding:6px;break-inside:avoid}figure img{max-height:none;width:100%;object-fit:contain}
  figcaption{font-size:8pt;line-height:1.35;padding:5px 3px 0}
  code{font-size:7.3pt}pre{font-size:8pt;padding:10px;break-inside:avoid}
  .references{font-size:8pt;line-height:1.35}.references li{margin:6px 0;break-inside:avoid}
  footer{margin-top:20px;background:none;padding:12px 0 0;font-size:7.5pt}
  a{text-decoration:none;color:var(--green)}
}
"""

# Each section is one reading unit. Print layout puts the main lessons before
# the supporting figures while the HTML remains a continuous accessible page.
CSS += r"""
.report-section{margin-bottom:35px}
.report-section:first-child h3{color:var(--green)}
.report-section:first-child blockquote{margin-top:24px}
.supporting h2{font-size:25px}
.report-section figure[data-asset="baseline_components"]{border:0;padding:0}
.report-section figure[data-asset="compute_efficiency"]{border:0;padding:0}
.report-section figure[data-asset="marker_panel"] img{max-height:430px}
@page{size:A4;margin:15mm 17mm 17mm}
@media print{
  body{font-size:10.1pt;line-height:1.43}
  .topline-inner{font-size:7.5pt;letter-spacing:.08em}
  .brand{font-size:10.5pt;letter-spacing:.13em}
  .header{padding:18px 0 21px}
  h1{font-size:30pt;line-height:1.07;max-width:560px;margin:0 0 10px}
  .eyebrow{font-size:7.5pt;letter-spacing:.1em;margin-bottom:12px}
  .subtitle{font-size:14pt;color:var(--green);margin-bottom:10px}
  .byline{font-size:9pt}
  .report-section{break-before:page;margin:0}
  .report-section:first-child{break-before:auto}
  .report-section h2{font-size:19pt;line-height:1.15;letter-spacing:-.02em;border:0;padding:0;margin:0 0 14px}
  .report-section:first-child h2{font-size:16pt;margin:0 0 12px}
  .report-section h3{font-size:12pt;margin:17px 0 7px;line-height:1.25}
  .report-section:first-child h3{border-left:3px solid var(--green);padding-left:9px;font-size:11.5pt;margin-top:17px}
  p{margin:0 0 10px;orphans:3;widows:3}
  figure{margin:13px 0 15px;padding:5px;border:1px solid var(--line);break-inside:avoid}
  figcaption{font-size:8.1pt;line-height:1.35;padding:6px 3px 0}
  blockquote{font-size:9.5pt;line-height:1.45;padding:11px 14px;margin:15px 0}
  blockquote p{margin:0}
  .report-section figure[data-asset="marker_panel"] img{height:82mm;width:100%;object-fit:contain}
  .supporting{font-size:9.5pt;line-height:1.4}
  .supporting h2{font-size:17pt;margin-bottom:12px}
  .supporting figure{margin:10px 0 12px}
  .supporting figure img{max-height:93mm;object-fit:contain}
  .supporting figure[data-asset="residual_matrix"] img{max-height:none}
  .supporting figure[data-asset="distances"] img{max-height:67mm}
  .supporting figcaption{font-size:7.9pt;line-height:1.33}
  .methods{font-size:9pt;line-height:1.4}
  .methods h2{font-size:18pt}
  .methods h3{font-size:11pt;margin-top:14px}
  .methods table{font-size:8pt}
  .methods .references{font-size:7.9pt;line-height:1.35}
  .methods .references li{margin:5px 0}
  footer{display:none}
}
"""


def slug(text: str) -> str:
    return re.sub(r"[^\w-]+", "-", text.lower(), flags=re.UNICODE).strip("-")


def render_document(source: Path, destination: Path) -> None:
    text = source.read_text(encoding="utf-8")
    fragment = MarkdownIt("commonmark", {"html": True}).enable("table").render(text)
    tree = lhtml.fragment_fromstring(fragment, create_parent="main")
    first_h1 = tree.find("h1")
    if first_h1 is None:
        raise ValueError(f"Missing document title: {source}")
    title = first_h1.text_content()
    tree.remove(first_h1)
    subtitle = ""
    # Keep one editorial header while retaining complete standalone Markdown.
    if len(tree) and tree[0].tag == "h2" and tree[0].text_content() not in ("Abstract",):
        subtitle = tree[0].text_content()
        tree.remove(tree[0])
        while len(tree) and tree[0].tag != "h2":
            tree.remove(tree[0])
    headings = []
    used_ids: set[str] = set()
    for heading in tree.xpath(".//h2"):
        name = heading.text_content()
        ident = slug(name)
        while ident in used_ids:
            ident += "-section"
        used_ids.add(ident)
        heading.set("id", ident)
        headings.append((ident, name))
    for image in tree.xpath(".//img"):
        uri = image.get("src", "")
        if urlparse(uri).scheme or uri.startswith("#"):
            continue
        file = (source.parent / uri).resolve()
        if not file.is_file():
            raise FileNotFoundError(f"Report image not found: {file}")
        mime = mimetypes.guess_type(file.name)[0] or "application/octet-stream"
        image.set("src", f"data:{mime};base64," + base64.b64encode(file.read_bytes()).decode())
        image.set("loading", "eager")
        parent = image.getparent()
        if parent.tag == "p" and len(parent) == 1:
            parent.tag = "figure"
            parent.set("data-asset", file.stem)
            caption = parent.getnext()
            if caption is not None and caption.tag == "p" and caption.text_content().startswith(("Figure ",)):
                caption.tag = "figcaption"
                parent.append(caption)
    for table in tree.xpath(".//table"):
        parent = table.getparent()
        wrapper = etree.Element("div", {"class": "table-scroll", "tabindex": "0"})
        parent.replace(table, wrapper)
        wrapper.append(table)
    for anchor in tree.xpath(".//a[@href]"):
        href = anchor.get("href")
        if urlparse(href).scheme or href.startswith("#"):
            continue
        target = (source.parent / href.split("#")[0]).resolve()
        try:
            relative = target.relative_to(ROOT).as_posix()
        except ValueError:
            continue
        planned_outputs = {HERE / "CellGemma_Experiment.pdf"}
        if not target.exists() and target not in planned_outputs:
            raise FileNotFoundError(f"Broken document link in {source.name}: {href}")
        suffix = "#" + href.split("#", 1)[1] if "#" in href else ""
        anchor.set("href", f"{REPO}/blob/main/{relative}{suffix}")
    for heading in tree.xpath(".//h2 | .//h3"):
        if heading.text_content().lower() in ("sources", "references"):
            for sibling in heading.itersiblings():
                sibling.set("class", (sibling.get("class", "") + " references").strip())
    # Keep the Markdown plain and readable on GitHub; apply page grouping here.
    children = list(tree)
    section = None
    for child in children:
        if child.tag == "h2":
            classes = "report-section"
            if child.text_content().startswith("Supporting results:"):
                classes += " supporting"
            if child.text_content() == "Methods, data and sources":
                classes += " methods"
            section = etree.Element("section", {"class": classes,
                                                 "aria-labelledby": child.get("id")})
            tree.insert(tree.index(child), section)
        if section is not None:
            section.append(child)
    label = "An exploratory computational experiment"
    byline = "Michał Babula · 8 December 2026"
    toc_title = "In this report"
    foot = "One molecule · four equivalent SMILES · open data and methods"
    toc = "".join(f'<a href="#{html.escape(i)}">{html.escape(n)}</a>' for i, n in headings)
    actions = (f'<a href="{REPO}/raw/refs/heads/main/atorvastatin/CellGemma_Experiment.pdf">Download PDF</a>'
               f'<a href="{REPO}">Experiment repository</a>')
    body = etree.tostring(tree, encoding="unicode", method="html")
    output = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="author" content="Michał Babula">
<meta name="description" content="Three practical lessons from an exploratory CellGemma experiment: molecular inputs, computation per usable output and baseline-aware interpretation.">
<title>{html.escape(title)} — Michał Babula</title><style>{CSS}</style></head>
<body class="report">
<div class="topline"><div class="topline-inner"><span class="brand">EXPERIMENT</span><span>CellGemma · Atorvastatin · A549</span></div></div>
<header class="header"><p class="eyebrow">{label}</p><h1>{html.escape(title)}</h1>
{('<p class="subtitle">' + html.escape(subtitle) + '</p>') if subtitle else ''}
<p class="byline">{byline}</p><div class="actions">{actions}</div></header>
<div class="layout"><nav class="toc" aria-label="{toc_title}"><h2>{toc_title}</h2>{toc}</nav>{body}</div>
<footer><div><span>{foot}</span><a href="{REPO}">github.com/micababu/cellgemma-atorvastatin-smiles</a></div></footer>
</body></html>'''
    destination.write_text(output, encoding="utf-8")
    print(f"HTML {destination.relative_to(ROOT)} ({destination.stat().st_size:,} bytes)")


def render_pdfs(reports: list[tuple[Path, Path]], backend: str = "auto") -> None:
    if backend == "weasyprint" or (backend == "auto" and importlib.util.find_spec("weasyprint")):
        from weasyprint import CSS as PrintCSS, HTML
        logging.getLogger("weasyprint").setLevel(logging.ERROR)
        footer = PrintCSS(string='''@page{
            @bottom-left{content:"CellGemma SMILES experiment";font:8px Arial;color:#52665e}
            @bottom-right{content:counter(page) " / " counter(pages);font:8px Arial;color:#52665e}
        }''')
        for source, target in reports:
            HTML(filename=str(source)).write_pdf(str(target), stylesheets=[footer])
            print(f"PDF {target.relative_to(ROOT)} ({target.stat().st_size:,} bytes)")
        return
    from playwright.sync_api import sync_playwright
    executable = shutil.which("chromium") or shutil.which("chromium-browser") or shutil.which("google-chrome")
    with sync_playwright() as driver:
        options = {"headless": True, "args": ["--no-sandbox"]}
        if executable and not Path(driver.chromium.executable_path).exists():
            options["executable_path"] = executable
        browser = driver.chromium.launch(**options)
        page = browser.new_page(viewport={"width": 1280, "height": 900})
        for source, target in reports:
            page.goto(source.as_uri(), wait_until="load")
            page.evaluate("document.fonts.ready")
            page.pdf(
                path=str(target), format="A4", print_background=True,
                prefer_css_page_size=True, display_header_footer=True,
                header_template="<span></span>",
                footer_template='<div style="font:8px Arial;width:100%;margin:0 17mm;color:#52665e;display:flex;justify-content:space-between"><span>CellGemma SMILES experiment</span><span><span class="pageNumber"></span> / <span class="totalPages"></span></span></div>',
            )
            print(f"PDF {target.relative_to(ROOT)} ({target.stat().st_size:,} bytes)")
        browser.close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", action="store_true", help="Also generate the full English experiment PDF.")
    parser.add_argument("--pdf-backend", choices=("auto", "weasyprint", "chromium"), default="auto")
    args = parser.parse_args()
    render_document(STUDY / "RESULTS.md", STUDY / "RESULTS.html")
    if args.pdf:
        render_pdfs([(STUDY / "RESULTS.html", STUDY / "CellGemma_Experiment.pdf")], args.pdf_backend)


if __name__ == "__main__":
    main()
