"""Compile BCL2_Translational_Pharmacology_Preprint.md into a typeset 300-DPI preprint PDF via Headless Chrome."""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "BCL2_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "BCL2_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def replace_markdown_figures(html: str) -> str:
    """Convert inline figure placeholders with explicit captions into styled <figure class='pub-fig'> blocks."""
    max_heights = {
        "figures/Figure1_BCL2_DepMap_and_GEO_Audit.png": 3.55,
        "figures/Figure2_BCL2_Stratified_FAERS_Forest_Plot.png": 3.65,
        "figures/Figure3_BCL2_3D_Lysine_Desert_and_PROTAC_Space.png": 3.50,
        "figures/Figure4_BCL2_PROTAC_2D_Structures.png": 4.65,
    }

    pattern = re.compile(
        r'<p><img alt="([^"]*)" src="(figures/Figure\d+[^"]+\.png)"\s*/?></p>\s*<p><em>(<strong>Figure \d+\..*?)</em></p>',
        flags=re.DOTALL,
    )

    def _sub(m: re.Match) -> str:
        alt_txt, rel_path, cap_html = m.group(1), m.group(2), m.group(3)
        max_h = max_heights.get(rel_path, 3.60)
        return (
            f'<figure class="pub-fig">\n'
            f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h}in;" alt="{alt_txt}" />\n'
            f'  <figcaption>{cap_html}</figcaption>\n'
            f'</figure>'
        )

    out, count = pattern.subn(_sub, html)
    assert count == 4, f"Expected 4 figures in manuscript markdown, replaced {count}"
    return out


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+[A-Z]?\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*|\u2020|Note:)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Keep numeric CIs, p/q-values, and scientific notation unbroken inside all tables
    def protect_table_tokens(m: re.Match) -> str:
        block = m.group(0)
        block = re.sub(
            r"\((\d+\.\d+\u2013\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            block,
        )
        block = re.sub(
            r"(\d+\.\d+\s*\u00d7\s*10(?:<sup>[^<]+</sup>|[\u207b\u2070-\u2079\u00b9\u00b2\u00b3]+))",
            r'<span class="ci-nowrap">\1</span>',
            block,
        )
        return block

    html = re.sub(r'<table class="tbl tbl-\d+">.*?</table>', protect_table_tokens, html, flags=re.DOTALL)

    # Non-breaking unit / metric spaces and protected compound identifiers (prevent BCL2-PROTAC- / 3 wrap)
    html = re.sub(r"(\d)\s+(\u00c5\u00b2|\u00c5|Da|nM|\u00b5M|mg)", r"\1&nbsp;\2", html)
    html = re.sub(r"\b(ROR|OR)\s+(<strong>)?(\d)", r"\1&nbsp;\2\3", html)
    html = re.sub(r"\b(BCL2-PROTAC-\d+(?:[\u2013-]\d+)?)\b", r'<span class="ci-nowrap">\1</span>', html)
    html = html.replace("BasN = 1", "BasN&nbsp;=&nbsp;1").replace("BasN = 2", "BasN&nbsp;=&nbsp;2")

    # Prevent awkward mid-token wraps on short inline <code> pills
    def wrap_short_code(m: re.Match) -> str:
        inner = m.group(1)
        if len(inner) <= 24 and (
            " " not in inner.replace("\u00a0", "").replace("&nbsp;", "")
            or re.match(
                r"^(p\s*=|q\s*=|r\s*=|N\s*=|n\s*=|OR[\s&]|ROR[\s&]|IC025|PMID:|MW\s|cLogP|TPSA|BasN|HBD|HBA|Rot|medDur)",
                inner,
            )
        ):
            return f'<code class="nowrap">{inner}</code>'
        if ", " in inner and len(inner) <= 90:
            parts = [f'<span class="ci-nowrap">{p.strip()}</span>' for p in inner.split(",")]
            return "<code>" + ", ".join(parts) + "</code>"
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.54in 0.54in 0.60in 0.54in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.8pt;
  line-height: 1.40;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 13.0pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.6pt;
  color: #0f172a;
  margin: 10pt 0 4.5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.3pt;
  color: #1e3a8a;
  margin: 8pt 0 3.5pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5.5pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.44; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 7.5pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 7.2pt; line-height: 1.30; color: #334155; text-align: left; hyphens: none; margin: -5pt 0 8pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 7.5pt 0; }
ul, ol { margin: 3pt 0 6pt 0; padding-left: 16pt; }
li { margin-bottom: 2.6pt; text-align: left; }
ol.refs-list { font-size: 7.2pt; line-height: 1.22; margin-top: 2pt; }
ol.refs-list li { margin-bottom: 1.1pt; }
ol.refs-list code { font-size: 6.3pt; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.1pt;
  background: #f1f5f9;
  padding: 0.4pt 1.8pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
  -webkit-hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
  word-spacing: normal;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 4pt 0 8.5pt 0;
  font-size: 6.75pt;
  line-height: 1.25;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.0pt 3.2pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.7pt 3.2pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: Broad DepMap Lineage & Co-Dependency Table (8 cols) */
table.tbl-1 { font-size: 6.5pt; }
table.tbl-1 th:nth-child(1) { width: 10.5%; }
table.tbl-1 th:nth-child(2) { width: 22.5%; }
table.tbl-1 th:nth-child(n+3) { width: 11.16%; text-align: right; }
table.tbl-1 td:nth-child(n+3) { text-align: right; white-space: nowrap; }

/* Table 2: GEO 11-Contrast Audit Table (8 cols) */
table.tbl-2 { font-size: 6.4pt; }
table.tbl-2 th:nth-child(1) { width: 18.0%; }
table.tbl-2 th:nth-child(n+2) { width: 11.7%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; white-space: nowrap; }

/* Table 3: Stratified FAERS Disproportionality Table (7 cols) */
table.tbl-3 { font-size: 6.35pt; }
table.tbl-3 th:nth-child(1) { width: 16.0%; }
table.tbl-3 th:nth-child(n+2) { width: 14.0%; }

/* Table 4: Disjoint Stratified Fisher DDI & Case-Audit Table (6 cols) */
table.tbl-4 { font-size: 6.45pt; }
table.tbl-4 th:nth-child(1) { width: 27.0%; }
table.tbl-4 th:nth-child(2) { width: 16.0%; }
table.tbl-4 th:nth-child(3) { width: 17.0%; text-align: right; }
table.tbl-4 th:nth-child(4) { width: 16.0%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 13.0%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 11.0%; text-align: right; }
table.tbl-4 td:nth-child(n+3) { text-align: right; white-space: nowrap; }

/* Table 5: 13-Crystal 3D Contact & SASA Summary (9 cols) */
table.tbl-5 { font-size: 6.05pt; line-height: 1.20; }
table.tbl-5 th, table.tbl-5 td { padding: 1.9pt 2.4pt; }
table.tbl-5 th:nth-child(1) { width: 9.6%; }
table.tbl-5 th:nth-child(2) { width: 11.8%; }
table.tbl-5 th:nth-child(3) { width: 13.5%; }
table.tbl-5 th:nth-child(4) { width: 5.5%; text-align: right; }
table.tbl-5 th:nth-child(5) { width: 9.0%; text-align: right; }
table.tbl-5 th:nth-child(6) { width: 6.0%; text-align: right; }
table.tbl-5 th:nth-child(7) { width: 6.8%; text-align: right; }
table.tbl-5 th:nth-child(8) { width: 18.0%; }
table.tbl-5 th:nth-child(9) { width: 19.8%; }
table.tbl-5 td:nth-child(1) { white-space: nowrap; }
table.tbl-5 td:nth-child(n+4):nth-child(-n+7) { text-align: right; white-space: nowrap; }
table.tbl-5 td:nth-child(8), table.tbl-5 td:nth-child(9) { white-space: normal; overflow-wrap: break-word; }

/* Table 6: RDKit PROTAC Table (10 cols, 100% CSV parity) */
table.tbl-6 { font-size: 6.05pt; line-height: 1.20; }
table.tbl-6 th, table.tbl-6 td { padding: 1.85pt 2.4pt; }
table.tbl-6 th:nth-child(1) { width: 16.5%; }
table.tbl-6 th:nth-child(2) { width: 14.3%; }
table.tbl-6 th:nth-child(3) { width: 8.4%; }
table.tbl-6 th:nth-child(4) { width: 7.4%; text-align: right; }
table.tbl-6 th:nth-child(5) { width: 5.8%; text-align: right; }
table.tbl-6 th:nth-child(6) { width: 6.6%; text-align: right; }
table.tbl-6 th:nth-child(7) { width: 4.9%; text-align: right; }
table.tbl-6 th:nth-child(8) { width: 4.3%; text-align: right; }
table.tbl-6 th:nth-child(9) { width: 6.6%; text-align: right; }
table.tbl-6 th:nth-child(10) { width: 25.2%; }
table.tbl-6 td:nth-child(n+3):nth-child(-n+9) { white-space: nowrap; }
table.tbl-6 td:nth-child(n+4):nth-child(-n+9) { text-align: right; }

/* Table 7 (Appendix A): Full Canonical Isomeric SMILES Table (3 cols) */
table.tbl-7 { font-size: 5.75pt; line-height: 1.20; }
table.tbl-7 th:nth-child(1) { width: 19.5%; }
table.tbl-7 th:nth-child(2) { width: 14.5%; }
table.tbl-7 th:nth-child(3) { width: 66.0%; }
table.tbl-7 td:nth-child(2) code { font-size: 5.45pt; white-space: nowrap; }
table.tbl-7 td:nth-child(3) code { font-size: 5.05pt; word-break: break-all; white-space: normal; }

figure.pub-fig {
  margin: 6pt 0 8pt 0;
  padding: 5pt 6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 4pt auto; }
figure.pub-fig figcaption { font-size: 7.2pt; line-height: 1.31; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = replace_markdown_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>BCL-2 Translational Pharmacology, Pharmacovigilance, and 3D PROTAC Preprint</title>"
        f"<style>{CSS}</style></head><body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    try:
        import pymupdf
        doc = pymupdf.open(PDF_PATH)
        doc.set_metadata({
            "title": "Indication-Stratified Real-World Pharmacovigilance, Multi-Cohort Transcriptomics, and 3D Exit-Vector PROTAC Design for BCL-2 (Venetoclax, Sonrotoclax, and Lisaftoclax)",
            "author": "Jacob M. Bailey",
            "subject": "BCL2 Multi-Cohort Transcriptomics, CLL/AML-Stratified OpenFDA FAERS, 3D Lysine Desert SASA & Platelet-Sparing PROTAC Blueprint",
            "keywords": "BCL2, venetoclax, sonrotoclax, BEQALZI, lisaftoclax, CLL, AML, G101V, OpenFDA FAERS, posaconazole, CYP3A4, VHL, PROTAC",
        })
        tmp_pdf = PDF_PATH.with_suffix(".meta.pdf")
        doc.save(tmp_pdf, deflate=True)
        doc.close()
        tmp_pdf.replace(PDF_PATH)
    except Exception:
        pass
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
