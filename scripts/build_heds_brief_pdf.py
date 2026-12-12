#!/usr/bin/env python3
"""Render hEDS_1Page_Executive_Brief.pdf engineered to fit cleanly on 1 single page."""
import os, re, shutil, subprocess, markdown

ARTIFACT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75"
MD_PATH = os.path.join(ARTIFACT_DIR, "heds_1page_executive_brief.md")
HTML_PATH = os.path.join(ARTIFACT_DIR, "scratch/heds/heds_1page_executive_brief.html")
PDF_WS = "/Users/rickbarber/Downloads/biofacts/hEDS_1Page_Executive_Brief.pdf"
PDF_ART = os.path.join(ARTIFACT_DIR, "hEDS_1Page_Executive_Brief.pdf")
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

def latex_to_html(text):
    def repl(m):
        s = m.group(1)
        s = re.sub(r"\\text\{([^}]+)\}", r"\1", s)
        s = s.replace(r"\times", "&times;").replace(r"\beta", "<i>&beta;</i>").replace(r"\tau", "<i>&tau;</i>")
        s = s.replace(r"\pm", "&plusmn;").replace(r"\to", "&rarr;").replace(r"\ge", "&ge;").replace(r"\le", "&le;")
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
    body = markdown.markdown(md, extensions=["tables", "sane_lists", "smarty"])
    html = f"""<!DOCTYPE html><html><head><meta charset="utf-8"/>
<style>
@page {{ size: letter portrait; margin: 0.42in 0.48in 0.40in 0.48in; }}
body {{ font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; font-size: 7.7pt; line-height: 1.33; color: #0F172A; margin: 0; }}
h1 {{ font-size: 12.2pt; line-height: 1.18; font-weight: 800; color: #0F172A; margin: 0 0 4px 0; }}
h1 + p {{ font-size: 7.4pt; color: #475569; margin: 0 0 6px 0; padding-bottom: 5px; border-bottom: 2px solid #0284C7; }}
hr {{ display: none; }}
h3 {{ font-size: 8.8pt; font-weight: 750; color: #0369A1; margin: 7px 0 3px 0; }}
p {{ margin: 0 0 4.5px 0; text-align: justify; }}
ol {{ margin: 2px 0 5px 0; padding-left: 16px; }}
li {{ margin-bottom: 4px; text-align: justify; }}
code {{ font-family: "SFMono-Regular", Menlo, monospace; font-size: 7.1pt; background: #F1F5F9; padding: 0.5px 2.5px; border-radius: 2px; }}
a {{ color: #0369A1; text-decoration: none; }}
table {{ width: 100%; border-collapse: collapse; margin: 5px 0 6px 0; font-size: 6.9pt; line-height: 1.24; }}
th {{ background: #0F172A; color: #FFF; padding: 3.5px 4px; text-align: left; border: 0.5px solid #334155; }}
th code {{ background: transparent; color: #FFF; padding: 0; }}
td {{ padding: 2.8px 4px; border: 0.5px solid #CBD5E1; }}
tbody tr:nth-child(even) {{ background: #F8FAFC; }}
tbody tr:last-child {{ background: #F0F9FF; font-weight: 600; }}
.footer {{ margin-top: 6px; padding-top: 4px; border-top: 1px solid #CBD5E1; font-size: 6.7pt; color: #64748B; text-align: center; }}
</style></head><body>{body}
<div class="footer">Exploratory Computational Research Only · Full V2 Hemolysis &amp; Proteomics Audit Report &amp; Reproducible Scripts: https://github.com/barber5/heds</div>
</body></html>"""
    open(HTML_PATH, "w", encoding="utf-8").write(html)
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-sandbox", "--no-pdf-header-footer",
                    f"--print-to-pdf={PDF_WS}", f"file://{HTML_PATH}"], check=True)
    shutil.copy2(PDF_WS, PDF_ART)
    print("Built 1-Page Executive Brief PDF ->", PDF_WS)

if __name__ == "__main__":
    main()
