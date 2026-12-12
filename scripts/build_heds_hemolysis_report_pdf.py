#!/usr/bin/env python3
"""Portable V3 builder for hEDS_Hemolysis_Proteomics_Audit_Report.pdf."""
import argparse
import os
import re
import shutil
import subprocess
from pathlib import Path
import markdown

def _find_chrome() -> str:
    env = os.environ.get("CHROME_BIN")
    if env:
        return env
    for cand in ("chromium", "chromium-browser", "google-chrome", "chrome"):
        found = shutil.which(cand)
        if found:
            return found
    return "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

CHROME = _find_chrome()


def latex_to_html(text: str) -> str:
    def repl(m):
        s = m.group(1)
        s = re.sub(r"\\text\{([^}]+)\}", r"\1", s)
        s = s.replace(r"\times", "&times;").replace(r"\beta", "<i>&beta;</i>").replace(r"\tau", "<i>&tau;</i>")
        s = s.replace(r"\rho", "<i>&rho;</i>").replace(r"\pm", "&plusmn;").replace(r"\to", "&rarr;")
        s = s.replace(r"\ge", "&ge;").replace(r"\le", "&le;").replace(r"\;", " ")
        s = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", s)
        s = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", s)
        s = re.sub(r"\^([0-9\-]+)", r"<sup>\1</sup>", s)
        s = re.sub(r"_([a-zA-Z0-9]+)", r"<sub>\1</sub>", s)
        s = re.sub(r"(?<![A-Za-z0-9/<&;])([pqgrH])(?![A-Za-z0-9>])", r"<i>\1</i>", s)
        return s
    parts = re.split(r"(`[^`]+`)", text)
    for i in range(0, len(parts), 2):
        parts[i] = re.sub(r"\$([^$\n]+)\$", repl, parts[i])
    return "".join(parts)


def main():
    sd = Path(__file__).resolve().parent
    def_md = sd.parent / "docs" / "hEDS_Hemolysis_Proteomics_Audit_Report.md"
    def_pdf = sd.parent / "docs" / "hEDS_Hemolysis_Proteomics_Audit_Report.pdf"
    ap = argparse.ArgumentParser(description="Build V3 Hemolysis Technical Audit Report PDF")
    ap.add_argument("--md", type=Path, default=def_md)
    ap.add_argument("--out-pdf", type=Path, default=def_pdf)
    args = ap.parse_args()

    md = args.md.read_text(encoding="utf-8")
    md = latex_to_html(md)
    body = markdown.markdown(md, extensions=["tables", "fenced_code", "sane_lists", "smarty"])
    html = f"""<!DOCTYPE html><html><head><meta charset="utf-8"/>
<style>
@page {{ size: letter portrait; margin: 0.56in 0.60in 0.56in 0.60in; }}
body {{ font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; font-size: 9.0pt; line-height: 1.43; color: #0F172A; margin: 0; }}
h1 {{ font-size: 15.2pt; line-height: 1.20; font-weight: 800; color: #0F172A; margin: 0 0 8px 0; }}
h1 + p {{ font-size: 8.4pt; color: #475569; margin: 0 0 11px 0; padding-bottom: 8px; border-bottom: 2.2px solid #0F766E; }}
hr {{ border: none; border-top: 1px solid #E2E8F0; margin: 12px 0; }}
h2 {{ font-size: 11.6pt; font-weight: 750; color: #0F766E; margin: 13px 0 6px 0; padding-bottom: 3px; border-bottom: 1px solid #CBD5E1; page-break-after: avoid; }}
h3 {{ font-size: 10.0pt; font-weight: 700; color: #0F172A; margin: 10px 0 5px 0; page-break-after: avoid; }}
p {{ margin: 0 0 6.5px 0; text-align: justify; }}
ul, ol {{ margin: 4px 0 7.5px 0; padding-left: 19px; }}
li {{ margin-bottom: 4.5px; text-align: justify; }}
code {{ font-family: "SFMono-Regular", Menlo, monospace; font-size: 8.0pt; background: #F1F5F9; padding: 1px 3.5px; border-radius: 3px; color: #0F172A; }}
pre {{ background: #0F172A; color: #E2E8F0; padding: 8px 10px; border-radius: 5px; font-size: 7.6pt; line-height: 1.4; overflow-x: auto; page-break-inside: avoid; }}
pre code {{ background: transparent; color: #E2E8F0; padding: 0; }}
a {{ color: #0F766E; text-decoration: none; }}
img {{ width: 100%; max-width: 100%; height: auto; border: 0.75px solid #CBD5E1; border-radius: 4px; margin: 8px 0 10px 0; page-break-inside: avoid; }}
table {{ width: 100%; border-collapse: collapse; margin: 7px 0 9px 0; font-size: 7.9pt; line-height: 1.32; page-break-inside: avoid; }}
th {{ background: #0F172A; color: #FFF; padding: 5px 6px; text-align: left; border: 0.5px solid #334155; font-weight: 650; }}
th code {{ background: transparent; color: #FFF; padding: 0; }}
td {{ padding: 4.2px 6px; border: 0.5px solid #CBD5E1; vertical-align: top; }}
tbody tr:nth-child(even) {{ background: #F8FAFC; }}
blockquote {{ margin: 8px 0; padding: 7px 10px; background: #F0FDFA; border-left: 3px solid #0F766E; }}
blockquote p {{ margin: 0; }}
.footer {{ margin-top: 14px; padding-top: 6px; border-top: 1px solid #CBD5E1; font-size: 7.4pt; color: #64748B; text-align: center; }}
</style></head><body>{body}
<div class="footer">Exploratory Computational Research Only · Independent Re-Analysis &amp; Portable Scripts: https://github.com/barber5/heds</div>
</body></html>"""
    html_path = args.md.parent / (args.out_pdf.stem + ".tmp.html")
    html_path.write_text(html, encoding="utf-8")
    args.out_pdf.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-sandbox", "--no-pdf-header-footer",
                    f"--print-to-pdf={args.out_pdf.resolve()}", f"file://{html_path.resolve()}"], check=True)
    html_path.unlink(missing_ok=True)
    print("Built Technical Report PDF ->", args.out_pdf)


if __name__ == "__main__":
    main()
