#!/usr/bin/env python3
"""Portable V3 builder for hEDS_1Page_Executive_Brief.pdf (engineered for 1 single page)."""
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
    def_md = sd.parent / "docs" / "hEDS_1Page_Executive_Brief.md"
    def_pdf = sd.parent / "docs" / "hEDS_1Page_Executive_Brief.pdf"
    ap = argparse.ArgumentParser(description="Build 1-Page Executive Brief PDF")
    ap.add_argument("--md", type=Path, default=def_md)
    ap.add_argument("--out-pdf", type=Path, default=def_pdf)
    args = ap.parse_args()

    md = args.md.read_text(encoding="utf-8")
    md = latex_to_html(md)
    body = markdown.markdown(md, extensions=["tables", "sane_lists", "smarty"])
    html = f"""<!DOCTYPE html><html><head><meta charset="utf-8"/>
<style>
@page {{ size: letter portrait; margin: 0.40in 0.48in 0.38in 0.48in; }}
body {{ font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif; font-size: 7.9pt; line-height: 1.33; color: #0F172A; margin: 0; }}
h1 {{ font-size: 13.0pt; line-height: 1.16; font-weight: 800; color: #0F172A; margin: 0 0 4px 0; }}
h1 + p {{ font-size: 7.6pt; color: #475569; margin: 0 0 7px 0; padding-bottom: 5px; border-bottom: 2px solid #0F766E; }}
hr {{ display: none; }}
h3 {{ font-size: 9.0pt; font-weight: 750; color: #0F766E; margin: 7px 0 3px 0; }}
p {{ margin: 0 0 4.5px 0; text-align: justify; }}
ul, ol {{ margin: 2px 0 5px 0; padding-left: 16px; }}
li {{ margin-bottom: 3.5px; text-align: justify; }}
code {{ font-family: "SFMono-Regular", Menlo, monospace; font-size: 7.6pt; background: #F1F5F9; padding: 0.5px 2.5px; border-radius: 2px; }}
a {{ color: #0F766E; text-decoration: none; }}
table {{ width: 100%; border-collapse: collapse; margin: 6px 0 7px 0; font-size: 7.5pt; line-height: 1.28; }}
th {{ background: #0F172A; color: #FFF; padding: 4px 5px; text-align: left; border: 0.5px solid #334155; }}
th code {{ background: transparent; color: #FFF; padding: 0; }}
td {{ padding: 3.5px 5px; border: 0.5px solid #CBD5E1; }}
tbody tr:nth-child(even) {{ background: #F8FAFC; }}
blockquote {{ margin: 7px 0; padding: 6px 9px; background: #F0FDFA; border-left: 3px solid #0F766E; font-size: 8.0pt; }}
blockquote p {{ margin: 0; }}
.footer {{ margin-top: 8px; padding-top: 5px; border-top: 1px solid #CBD5E1; font-size: 7.0pt; color: #64748B; text-align: center; }}
</style></head><body>{body}
<div class="footer">Exploratory Computational Research Only · Full Technical Report, Appendix &amp; Portable Scripts: https://github.com/barber5/heds</div>
</body></html>"""
    html_path = args.out_pdf.with_suffix(".tmp.html")
    html_path.write_text(html, encoding="utf-8")
    args.out_pdf.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-sandbox", "--no-pdf-header-footer",
                    f"--print-to-pdf={args.out_pdf.resolve()}", f"file://{html_path.resolve()}"], check=True)
    html_path.unlink(missing_ok=True)
    print("Built 1-Page Executive Brief PDF ->", args.out_pdf)


if __name__ == "__main__":
    main()
