#!/usr/bin/env python3
"""Render hEDS_Hemolysis_Proteomics_Audit_Report.pdf from focused V2 technical audit markdown."""
import os, re, shutil, subprocess, markdown

ARTIFACT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75"
MD_PATH = os.path.join(ARTIFACT_DIR, "heds_proteomics_hemolysis_audit_report.md")
HTML_PATH = os.path.join(ARTIFACT_DIR, "scratch/heds/heds_proteomics_hemolysis_audit_report.html")
PDF_WS = "/Users/rickbarber/Downloads/biofacts/hEDS_Hemolysis_Proteomics_Audit_Report.pdf"
PDF_ART = os.path.join(ARTIFACT_DIR, "hEDS_Hemolysis_Proteomics_Audit_Report.pdf")
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

def latex_to_html(text):
    def repl(m):
        s = m.group(1)
        s = re.sub(r"\\text\{([^}]+)\}", r"\1", s)
        s = s.replace(r"\times", "&times;").replace(r"\beta", "<i>&beta;</i>").replace(r"\tau", "<i>&tau;</i>")
        s = s.replace(r"\pm", "&plusmn;").replace(r"\to", "&rarr;").replace(r"\ge", "&ge;").replace(r"\le", "&le;")
        s = s.replace(r"\;", " ")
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
    md = open(MD_PATH, encoding="utf-8").read()
    md = latex_to_html(md)
    body = markdown.markdown(md, extensions=["tables", "fenced_code", "sane_lists", "smarty"])
    html = f"""<!DOCTYPE html><html><head><meta charset="utf-8"/>
<style>
@page {{ size: letter portrait; margin: 0.58in 0.62in 0.58in 0.62in; }}
body {{ font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; font-size: 9.1pt; line-height: 1.44; color: #0F172A; margin: 0; }}
h1 {{ font-size: 16pt; line-height: 1.20; font-weight: 800; color: #0F172A; margin: 0 0 8px 0; }}
h1 + p {{ font-size: 8.5pt; color: #475569; margin: 0 0 12px 0; padding-bottom: 8px; border-bottom: 2.2px solid #0284C7; }}
hr {{ border: none; border-top: 1px solid #E2E8F0; margin: 12px 0; }}
h2 {{ font-size: 11.8pt; font-weight: 750; color: #0369A1; margin: 14px 0 6px 0; padding-bottom: 3px; border-bottom: 1px solid #CBD5E1; page-break-after: avoid; }}
h3 {{ font-size: 10.1pt; font-weight: 700; color: #0F172A; margin: 11px 0 5px 0; page-break-after: avoid; }}
p {{ margin: 0 0 7px 0; text-align: justify; }}
ul, ol {{ margin: 4px 0 8px 0; padding-left: 19px; }}
li {{ margin-bottom: 4.5px; text-align: justify; }}
code {{ font-family: "SFMono-Regular", Menlo, monospace; font-size: 8.1pt; background: #F1F5F9; padding: 1px 3.5px; border-radius: 3px; color: #0F172A; }}
pre {{ background: #0F172A; color: #E2E8F0; padding: 9px 11px; border-radius: 5px; font-size: 7.7pt; line-height: 1.4; overflow-x: auto; page-break-inside: avoid; }}
pre code {{ background: transparent; color: #E2E8F0; padding: 0; }}
a {{ color: #0369A1; text-decoration: none; }}
img {{ width: 100%; max-width: 100%; height: auto; border: 0.75px solid #CBD5E1; border-radius: 4px; margin: 8px 0 10px 0; page-break-inside: avoid; }}
table {{ width: 100%; border-collapse: collapse; margin: 8px 0 10px 0; font-size: 8.0pt; line-height: 1.32; page-break-inside: avoid; }}
th {{ background: #0F172A; color: #FFF; padding: 5px 6px; text-align: left; border: 0.5px solid #334155; font-weight: 650; }}
th code {{ background: transparent; color: #FFF; padding: 0; }}
td {{ padding: 4.5px 6px; border: 0.5px solid #CBD5E1; vertical-align: top; }}
tbody tr:nth-child(even) {{ background: #F8FAFC; }}
.footer {{ margin-top: 14px; padding-top: 6px; border-top: 1px solid #CBD5E1; font-size: 7.5pt; color: #64748B; text-align: center; }}
</style></head><body>{body}
<div class="footer">Exploratory Computational Research Only · Independent Re-Analysis &amp; Code: https://github.com/barber5/heds</div>
</body></html>"""
    open(HTML_PATH, "w", encoding="utf-8").write(html)
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-sandbox", "--no-pdf-header-footer",
                    f"--print-to-pdf={PDF_WS}", f"file://{HTML_PATH}"], check=True)
    shutil.copy2(PDF_WS, PDF_ART)
    print("Built Technical Report PDF ->", PDF_WS)

if __name__ == "__main__":
    main()
