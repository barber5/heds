#!/usr/bin/env python3
"""
Convert the unified 4-phase hEDS/HSD technical monograph (heds_multiomic_monograph.md)
into a publication-grade PDF using clean HTML/CSS + inline vector SVG circuit diagram
+ headless Google Chrome (--print-to-pdf).
"""
import os
import re
import shutil
import subprocess
import markdown

ARTIFACT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75"
MD_PATH = os.path.join(ARTIFACT_DIR, "heds_multiomic_monograph.md")
HTML_PATH = os.path.join(ARTIFACT_DIR, "scratch/heds/heds_multiomic_monograph.html")
PDF_OUT_WORKSPACE = "/Users/rickbarber/Downloads/biofacts/hEDS_MultiOmic_Technical_Monograph.pdf"
PDF_OUT_ARTIFACT = os.path.join(ARTIFACT_DIR, "hEDS_MultiOmic_Technical_Monograph.pdf")
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

CIRCUIT_SVG = """
<div class="svg-figure">
<svg viewBox="0 0 980 390" xmlns="http://www.w3.org/2000/svg" style="width:100%;height:auto;font-family:-apple-system,BlinkMacSystemFont,'Helvetica Neue',Arial,sans-serif;">
  <defs>
    <marker id="arr-dark" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#334155"/>
    </marker>
    <marker id="arr-red" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#DC2626"/>
    </marker>
    <marker id="arr-teal" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#0D9488"/>
    </marker>
    <marker id="tbar-teal" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="8" markerHeight="8" orient="auto">
      <line x1="5" y1="1" x2="5" y2="9" stroke="#0D9488" stroke-width="2.6"/>
    </marker>
  </defs>

  <!-- Compartment 1 Box -->
  <rect x="8" y="10" width="540" height="265" rx="10" fill="#F8FAFC" stroke="#0284C7" stroke-width="1.6"/>
  <text x="20" y="30" font-size="11.5" font-weight="700" fill="#0369A1">COMPARTMENT 1: Deep Reticular Dermis (500–900 µm) &amp; Load-Bearing ACL Ligament</text>

  <!-- Phase 1 Genetics Node -->
  <rect x="20" y="42" width="228" height="62" rx="7" fill="#E0F2FE" stroke="#0284C7" stroke-width="1.2"/>
  <text x="134" y="59" text-anchor="middle" font-size="10.2" font-weight="700" fill="#0F172A">Phase 1 Polygenic ECM &amp; Mechano Loci</text>
  <text x="134" y="74" text-anchor="middle" font-size="8.8" fill="#334155">7/9 Direct ENCODE dELS/CTCF Enhancers</text>
  <text x="134" y="88" text-anchor="middle" font-size="8.5" fill="#0369A1">PIEZO1 · SMURF2 · EFEMP1 · FNDC1 · THBS2/4 · LOXL1</text>

  <!-- Lower Female Baseline Node -->
  <rect x="20" y="114" width="228" height="48" rx="7" fill="#EDE9FE" stroke="#7C3AED" stroke-width="1.2"/>
  <text x="134" y="131" text-anchor="middle" font-size="9.8" font-weight="700" fill="#4C1D95">Lower In Vivo Female ECM Reserve</text>
  <text x="134" y="145" text-anchor="middle" font-size="8.4" fill="#5B21B6">GTEx Artery (13/14 F&lt;M) &amp; Nerve (12/14 F&lt;M)</text>
  <text x="134" y="156" text-anchor="middle" font-size="8.2" fill="#5B21B6">COMP · THBS4 · COL12A1 · VCAN; Fibro IGFBP7 ↓</text>

  <!-- Mechano-Blindness Hub -->
  <rect x="285" y="56" width="246" height="58" rx="7" fill="#FEF3C7" stroke="#D97706" stroke-width="1.4"/>
  <text x="408" y="74" text-anchor="middle" font-size="10.4" font-weight="700" fill="#92400E">Fibroblast Mechano-Blindness</text>
  <text x="408" y="89" text-anchor="middle" font-size="8.8" fill="#78350F">Locked in Compliant 4–25 kPa Hydrogel State</text>
  <text x="408" y="103" text-anchor="middle" font-size="8.5" font-weight="600" fill="#B45309">(Phenocopy vs 3 GPa TCP: g=+1.08–1.30, OR=6.0–8.4)</text>

  <!-- Arrows into Mechano-Blindness -->
  <line x1="248" y1="73" x2="282" y2="78" stroke="#334155" stroke-width="1.6" marker-end="url(#arr-dark)"/>
  <line x1="248" y1="135" x2="282" y2="99" stroke="#334155" stroke-width="1.6" marker-end="url(#arr-dark)"/>

  <!-- Loss of Priming (M4_DN) -->
  <rect x="20" y="180" width="232" height="82" rx="7" fill="#ECFEFF" stroke="#0891B2" stroke-width="1.2"/>
  <text x="136" y="197" text-anchor="middle" font-size="10.0" font-weight="700" fill="#155E75">Homeostatic Priming Loss (M4_DN)</text>
  <text x="136" y="212" text-anchor="middle" font-size="8.7" fill="#164E63">SMAD4 · NFE2L2 · ARNTL · ZMIZ1 ↓</text>
  <text x="136" y="227" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0E7490">PI16 -8.1× · TNXB -3.7× · COMP -3.2×</text>
  <text x="136" y="242" text-anchor="middle" font-size="8.5" fill="#155E75">Clean Serum Drop: MYOC ↓ (q=1.1e-8) · COMP ↓</text>
  <text x="136" y="255" text-anchor="middle" font-size="8.0" fill="#475569">9/9 Shared ECM Proteins Concordant Across Continents</text>

  <!-- NF-kB / MMP Flare (M4b_UP) -->
  <rect x="285" y="158" width="246" height="104" rx="7" fill="#FEF2F2" stroke="#DC2626" stroke-width="1.4"/>
  <text x="408" y="176" text-anchor="middle" font-size="10.2" font-weight="700" fill="#991B1B">NF-κB (RELA/NFKB1) + JUN Switch ↑</text>
  <text x="408" y="191" text-anchor="middle" font-size="8.6" fill="#B91C1C">Soft 4 kPa UP Master TF: FDR = 3.3 × 10⁻⁸</text>
  <text x="408" y="207" text-anchor="middle" font-size="9.0" font-weight="700" fill="#DC2626">MMP1 ↑ · MMP3 ↑ · CXCL1/6/8 ↑</text>
  <text x="408" y="222" text-anchor="middle" font-size="8.5" fill="#7F1D1D">CCL19+ / Macrophage-Like Inflammatory State</text>
  <text x="408" y="237" text-anchor="middle" font-size="8.2" fill="#991B1B">(Soft 4 kPa: MMP3 +25×, MMP1 +11×, CXCL8 +3.8×)</text>
  <text x="408" y="252" text-anchor="middle" font-size="8.0" font-style="italic" fill="#7F1D1D">Proteolytic matrix softening feeds back to Mechano-Blindness</text>

  <!-- Arrows from Mechano-Blindness -->
  <line x1="340" y1="114" x2="210" y2="177" stroke="#334155" stroke-width="1.5" marker-end="url(#arr-dark)"/>
  <line x1="408" y1="114" x2="408" y2="155" stroke="#DC2626" stroke-width="1.8" marker-end="url(#arr-red)"/>
  <!-- Feedback loop arrow -->
  <path d="M 531 205 C 546 185, 546 105, 534 88" fill="none" stroke="#DC2626" stroke-width="1.8" stroke-dasharray="4,3" marker-end="url(#arr-red)"/>

  <!-- Compartment 2 Box -->
  <rect x="564" y="10" width="408" height="265" rx="10" fill="#FAF5FF" stroke="#9333EA" stroke-width="1.6"/>
  <text x="574" y="30" font-size="10.4" font-weight="700" fill="#6B21A8">COMPARTMENT 2: Deep Adventitial Neuro-Immune Niche (500–1,500 µm)</text>

  <!-- Progesterone Brake Node -->
  <rect x="578" y="44" width="380" height="74" rx="7" fill="#CCFBF1" stroke="#0D9488" stroke-width="1.5"/>
  <text x="768" y="61" text-anchor="middle" font-size="10.4" font-weight="700" fill="#115E59">Tonic Progesterone + Estradiol Molecular Brake (PGR)</text>
  <text x="768" y="76" text-anchor="middle" font-size="8.8" fill="#134E4A">Trans-Represses Exact Same RELA/NFKB1 Axis (FDR = 4.1 × 10⁻⁸)</text>
  <text x="768" y="91" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0F766E">Rescue g = −0.58: MMP1 −86× · MMP3 −38× · COMP +11.4×</text>
  <text x="768" y="106" text-anchor="middle" font-size="8.3" font-style="italic" fill="#115E59">Brake lifts on luteal withdrawal, postpartum, or perimenopause → Cyclical Flares</text>

  <!-- Inhibitory arrow from Progesterone Brake to NF-kB -->
  <path d="M 578 88 C 556 88, 558 175, 535 178" fill="none" stroke="#0D9488" stroke-width="2.2" stroke-dasharray="5,3" marker-end="url(#tbar-teal)"/>

  <!-- Perivascular ACKR3 / PI16 Node -->
  <rect x="574" y="136" width="166" height="122" rx="7" fill="#F3E8FF" stroke="#9333EA" stroke-width="1.2"/>
  <text x="657" y="154" text-anchor="middle" font-size="9.5" font-weight="700" fill="#581C87">Perivascular &amp; Lymphatic</text>
  <text x="657" y="168" text-anchor="middle" font-size="9.4" font-weight="700" fill="#581C87">Adventitial Plexus</text>
  <text x="657" y="185" text-anchor="middle" font-size="8.2" fill="#6B21A8">ACKR3+ / PIEZO1+ Vessels</text>
  <text x="657" y="199" text-anchor="middle" font-size="8.2" fill="#6B21A8">TNXB+ / PIEZO1+ Lymphatics</text>
  <text x="657" y="213" text-anchor="middle" font-size="8.2" fill="#6B21A8">PI16+ Universal Progenitors</text>
  <text x="657" y="230" text-anchor="middle" font-size="8.0" fill="#475569">Deep Fascia Z: PI16 +0.45</text>
  <text x="657" y="244" text-anchor="middle" font-size="8.0" fill="#475569">ACKR3 +0.45 (6/6 Slides)</text>

  <!-- Mast / Myeloid Node -->
  <rect x="796" y="136" width="166" height="122" rx="7" fill="#FFF1F2" stroke="#E11D48" stroke-width="1.2"/>
  <text x="879" y="154" text-anchor="middle" font-size="9.5" font-weight="700" fill="#881337">Dermal Myeloid &amp;</text>
  <text x="879" y="168" text-anchor="middle" font-size="9.4" font-weight="700" fill="#881337">Mast-Cell Niche</text>
  <text x="879" y="185" text-anchor="middle" font-size="8.2" fill="#9F1239">TPSAB1+ / CPA3+ Mast Cells</text>
  <text x="879" y="199" text-anchor="middle" font-size="8.2" fill="#9F1239">CLEC10A+ cDCs (Serum q=0.036)</text>
  <text x="879" y="213" text-anchor="middle" font-size="8.2" fill="#9F1239">C1QA+ Macrophages</text>
  <text x="879" y="230" text-anchor="middle" font-size="8.0" fill="#475569">Local Dermal C1R (18.4%)</text>
  <text x="879" y="244" text-anchor="middle" font-size="8.0" fill="#475569">&amp; C3 (18.7% Visium Spots)</text>

  <!-- Bidirectional 1-Hop Coupling Arrow -->
  <line x1="744" y1="196" x2="792" y2="196" stroke="#9333EA" stroke-width="1.8" marker-start="url(#arr-dark)" marker-end="url(#arr-dark)"/>
  <text x="768" y="184" text-anchor="middle" font-size="7.8" font-weight="700" fill="#6B21A8">1-Hop</text>
  <text x="768" y="211" text-anchor="middle" font-size="7.4" fill="#6B21A8">r_adj=+0.16</text>
  <text x="768" y="222" text-anchor="middle" font-size="7.4" fill="#6B21A8">Z=+9.3</text>

  <!-- Compartment 3 Box (Bottom Span) -->
  <rect x="8" y="290" width="964" height="88" rx="10" fill="#F1F5F9" stroke="#475569" stroke-width="1.5"/>
  <text x="20" y="310" font-size="11.3" font-weight="700" fill="#1E293B">COMPARTMENT 3: Orthogonal Systemic Hepatic Complement MAC &amp; HDL Axis (Extra-Cutaneous)</text>

  <rect x="20" y="321" width="290" height="46" rx="6" fill="#FFFFFF" stroke="#64748B" stroke-width="1.1"/>
  <text x="165" y="339" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0F172A">Hepatocytes (Liver Synthesis)</text>
  <text x="165" y="355" text-anchor="middle" font-size="8.4" fill="#475569">HPA z = +6.10 (FDR=7.3e-6) · 0/22 Fibro DEGs</text>

  <line x1="312" y1="344" x2="352" y2="344" stroke="#475569" stroke-width="1.7" marker-end="url(#arr-dark)"/>

  <rect x="355" y="321" width="320" height="46" rx="6" fill="#FFFFFF" stroke="#64748B" stroke-width="1.1"/>
  <text x="515" y="339" text-anchor="middle" font-size="9.5" font-weight="700" fill="#0F172A">Circulating Serum Terminal MAC &amp; HDL (US DIA-MS)</text>
  <text x="515" y="355" text-anchor="middle" font-size="8.4" fill="#475569">C8B · C8G · C8A · C9 ↓ (Reactome FDR=2.1e-7) · SAA4 ↓ · PON1 ↑</text>

  <line x1="677" y1="344" x2="712" y2="344" stroke="#94A3B8" stroke-width="1.4" stroke-dasharray="3,3"/>

  <rect x="714" y="321" width="246" height="46" rx="6" fill="#E2E8F0" stroke="#64748B" stroke-width="1.1"/>
  <text x="837" y="339" text-anchor="middle" font-size="9.3" font-weight="700" fill="#334155">Skin Negative Control Confirmed</text>
  <text x="837" y="355" text-anchor="middle" font-size="8.3" fill="#475569">Visium C9=0.00%, C8A=0.01% · r_adj=−0.060</text>
</svg>
<div class="fig-caption"><strong>Integrative Mechanistic Circuit:</strong> Three-compartment working model linking Phase 1 polygenic ECM/mechanosensing enhancers, fibroblast mechano-blindness (compliant 4–25 kPa state), tonic progesterone–NF-κB trans-repression, deep adventitial neuro-immune coupling, and orthogonal hepatic terminal complement MAC depletion.</div>
</div>
"""

def latex_to_html(text):
    """Convert inline $...$ LaTeX expressions cleanly to semantic HTML (zero raw LaTeX in PDF)."""
    def repl(m):
        s = m.group(1)
        # First unwrap \bar{...} and \text{...} cleanly (handles nested braces like r_{\text{adj}}!)
        s = re.sub(r"\\bar\{\\log_2\\text\{FC\}\}", "mean log<sub>2</sub>FC", s)
        s = re.sub(r"\\bar\{([a-zA-Z])\}", r"<i>\1&#772;</i>", s)
        s = re.sub(r"\\text\{([^}]+)\}", r"\1", s)
        # Standard math tokens
        s = s.replace(r"\log_{10}", "log<sub>10</sub>")
        s = s.replace(r"\log_2", "log<sub>2</sub>")
        s = s.replace(r"\log", "log")
        s = s.replace(r"\sqrt{6}", "&radic;6")
        s = s.replace(r"\sum", "&Sigma;")
        s = s.replace(r"\min", "min")
        s = s.replace(r"\times", "&times;")
        s = s.replace(r"\beta", "<i>&beta;</i>")
        s = s.replace(r"\lambda", "<i>&lambda;</i>")
        s = s.replace(r"\tau", "<i>&tau;</i>")
        s = s.replace(r"\rho", "<i>&rho;</i>")
        s = s.replace(r"\alpha", "&alpha;")
        s = s.replace(r"\ge", "&ge;")
        s = s.replace(r"\le", "&le;")
        s = s.replace(r"\in", "&isin;")
        s = s.replace(r"\to", "&rarr;")
        s = s.replace(r"\approx", "&approx;")
        s = s.replace(r"\%", "%")
        # Powers and subscripts
        s = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", s)
        s = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", s)
        s = re.sub(r"\^([0-9\-]+)", r"<sup>\1</sup>", s)
        s = re.sub(r"_([a-zA-Z0-9]+)", r"<sub>\1</sub>", s)
        # Italicize single variable letters p, q, g, r, I, Z, N, n where outside tags
        s = re.sub(r"(?<![A-Za-z0-9/<&;])([pqgrIZNn])(?![A-Za-z0-9>])", r"<i>\1</i>", s)
        return s

    parts = re.split(r"(`[^`]+`)", text)
    for i in range(0, len(parts), 2):
        parts[i] = re.sub(r"\$([^$\n]+)\$", repl, parts[i])
    return "".join(parts)

def fix_markdown_lists(md_text):
    """Ensure Python-Markdown parses every bullet & 2-space nested bullet cleanly."""
    out = []
    lines = md_text.splitlines()
    for i, line in enumerate(lines):
        # Convert 2-space nested list indentation to 4-space (required by python-markdown)
        if re.match(r"^  (- |\d+\. )", line):
            line = "  " + line
        # Insert blank line before a top-level list if previous line is plain paragraph text
        if re.match(r"^(- |\d+\. )", line) and i > 0:
            prev = lines[i - 1]
            if prev.strip() and not re.match(r"^(\s*- |\s*\d+\. |>|#)", prev):
                out.append("")
        out.append(line)
    return "\n".join(out)

def convert_alerts(html):
    """Convert GitHub-style > [!IMPORTANT|NOTE|TIP] blockquotes into styled callout boxes."""
    def repl(m):
        kind = m.group(1).upper()
        body = m.group(2).strip()
        cls = {"IMPORTANT": "callout-important", "NOTE": "callout-note", "TIP": "callout-tip"}.get(kind, "callout-note")
        return f'<div class="callout {cls}"><div class="callout-body">{body}</div></div>'
    return re.sub(
        r"<blockquote>\s*<p>\[!(IMPORTANT|NOTE|TIP|WARNING|CAUTION)\]\s*(.*?)</p>(.*?)</blockquote>",
        lambda m: f'<div class="callout callout-{m.group(1).lower()}"><p>{m.group(2)}</p>{m.group(3)}</div>',
        html,
        flags=re.DOTALL
    )

def main():
    with open(MD_PATH, "r", encoding="utf-8") as f:
        md_text = f.read()

    # Replace mermaid block with a unique placeholder before markdown conversion
    md_text = re.sub(r"```mermaid.*?```", "\n\n%%MERMAID_CIRCUIT_SVG%%\n\n", md_text, flags=re.DOTALL)

    # Fix list spacing & nested indentation, then convert inline LaTeX cleanly to HTML
    md_text = fix_markdown_lists(md_text)
    md_text = latex_to_html(md_text)

    # Render Markdown -> HTML
    html_body = markdown.markdown(
        md_text,
        extensions=["tables", "fenced_code", "sane_lists", "smarty"]
    )
    html_body = convert_alerts(html_body)
    html_body = html_body.replace("<p>%%MERMAID_CIRCUIT_SVG%%</p>", CIRCUIT_SVG)
    html_body = html_body.replace("%%MERMAID_CIRCUIT_SVG%%", CIRCUIT_SVG)

    # Wrap images with figure containers and captions from alt text, using file:// URIs
    fig_counter = [0]
    def img_repl(m):
        alt = m.group(1)
        src = m.group(2)
        if src.startswith("/"):
            src = "file://" + src
        fig_counter[0] += 1
        return (
            f'<figure class="plate-figure">'
            f'<img src="{src}" alt="{alt}"/>'
            f'<figcaption><strong>Figure {fig_counter[0]}.</strong> {alt}</figcaption>'
            f'</figure>'
        )
    html_body = re.sub(r'<p><img alt="([^"]*)" src="([^"]*)"\s*/?></p>', img_repl, html_body)

    # Make local file:// links in Section 6 look clean (monospaced basename)
    html_body = re.sub(r'<a href="file://[^"]+">([^<]+)</a>', r'<code class="file-ref">\1</code>', html_body)

    # Clean chapter breaks only where needed (let Results phases flow naturally without half-empty pages!)
    html_body = html_body.replace("<h2>2. Data Sources &amp; Methods</h2>", '<div class="page-break"></div><h2>2. Data Sources &amp; Methods</h2>')
    html_body = html_body.replace("<h2>3. Results</h2>", '<div class="page-break"></div><h2>3. Results</h2>')
    html_body = html_body.replace("<h2>5. Verified Bibliography", '<div class="page-break"></div><h2>5. Verified Bibliography')

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>Multi-Omic, Spatial, and Mechanistic Architecture of hEDS and HSD</title>
<style>
  @page {{
    size: letter portrait;
    margin: 0.62in 0.60in 0.65in 0.60in;
    @top-left {{
      content: "Multi-Omic, Spatial & Mechanistic Architecture of hEDS / HSD";
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 7.5pt;
      color: #64748B;
    }}
    @top-right {{
      content: "Open-Data Technical Monograph (Exploratory Research)";
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 7.5pt;
      color: #64748B;
    }}
    @bottom-center {{
      content: "Page " counter(page) " of " counter(pages);
      font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
      font-size: 8pt;
      color: #475569;
    }}
  }}
  @page :first {{
    @top-left {{ content: none; }}
    @top-right {{ content: none; }}
  }}

  * {{ box-sizing: border-box; }}
  body {{
    font-family: "Charter", "Georgia", "Times New Roman", serif;
    font-size: 9.4pt;
    line-height: 1.46;
    color: #0F172A;
    margin: 0;
    padding: 0;
  }}

  h1 {{
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 18.5pt;
    line-height: 1.18;
    font-weight: 800;
    color: #0F172A;
    margin: 0 0 6px 0;
    letter-spacing: -0.015em;
  }}
  h1 + h3 {{
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 10.6pt;
    font-weight: 500;
    color: #475569;
    margin: 0 0 14px 0;
    padding-bottom: 10px;
    border-bottom: 2.2px solid #0284C7;
  }}
  h2 {{
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 13pt;
    font-weight: 750;
    color: #0369A1;
    margin: 16px 0 7px 0;
    padding-bottom: 3px;
    border-bottom: 1px solid #CBD5E1;
    break-after: avoid;
  }}
  h3 {{
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 10.8pt;
    font-weight: 700;
    color: #0F172A;
    margin: 13px 0 5px 0;
    break-after: avoid;
  }}
  h4 {{
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 9.6pt;
    font-weight: 700;
    color: #1E293B;
    margin: 10px 0 4px 0;
    break-after: avoid;
  }}

  p {{ margin: 0 0 7px 0; text-align: justify; hyphens: auto; }}
  ul, ol {{ margin: 4px 0 8px 0; padding-left: 18px; }}
  li {{ margin-bottom: 3.5px; text-align: justify; }}
  hr {{ border: none; border-top: 1px solid #E2E8F0; margin: 10px 0; }}

  code {{
    font-family: "SFMono-Regular", "Menlo", "Consolas", monospace;
    font-size: 8.0pt;
    background: #F1F5F9;
    color: #0F172A;
    padding: 0.5px 3.5px;
    border-radius: 3px;
  }}
  code.file-ref {{
    background: #EFF6FF;
    color: #1D4ED8;
  }}

  a {{ color: #0369A1; text-decoration: none; }}

  .callout {{
    margin: 9px 0 11px 0;
    padding: 8px 11px;
    border-radius: 5px;
    font-size: 8.6pt;
    line-height: 1.40;
    break-inside: avoid;
  }}
  .callout p {{ margin: 0 0 4px 0; text-align: left; }}
  .callout p:last-child, .callout ul:last-child {{ margin-bottom: 0; }}
  .callout-important {{ background: #FEF2F2; border-left: 3.5px solid #DC2626; color: #7F1D1D; }}
  .callout-note {{ background: #F0F9FF; border-left: 3.5px solid #0284C7; color: #0C4A6E; }}
  .callout-tip {{ background: #F0FDFA; border-left: 3.5px solid #0D9488; color: #134E4A; }}

  table {{
    width: 100%;
    border-collapse: collapse;
    margin: 8px 0 11px 0;
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 7.25pt;
    line-height: 1.30;
    table-layout: auto;
  }}
  thead {{ display: table-header-group; }}
  tr {{ break-inside: avoid; }}
  th {{
    background: #0F172A;
    color: #FFFFFF;
    font-weight: 600;
    text-align: left;
    padding: 4.5px 5px;
    border: 0.5px solid #334155;
  }}
  th code {{ background: transparent; color: #FFFFFF; padding: 0; }}
  td {{
    padding: 3.8px 5px;
    border: 0.5px solid #CBD5E1;
    vertical-align: top;
    word-wrap: break-word;
  }}
  tbody tr:nth-child(even) {{ background: #F8FAFC; }}

  .plate-figure {{
    margin: 8px 0 11px 0;
    padding: 6px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
    break-inside: avoid;
  }}
  .plate-figure img {{
    width: 100%;
    height: auto;
    display: block;
  }}
  .plate-figure figcaption, .fig-caption {{
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 7.8pt;
    line-height: 1.35;
    color: #334155;
    margin-top: 5px;
    text-align: left;
  }}
  .svg-figure {{
    margin: 10px 0 12px 0;
    padding: 6px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
    break-inside: avoid;
  }}

  .page-break {{ page-break-before: always; break-before: page; }}

  /* Compact bibliography formatting */
  h2 + ol {{
    font-size: 7.8pt;
    line-height: 1.34;
    padding-left: 20px;
  }}
  h2 + ol li {{
    margin-bottom: 2.5px;
    text-align: left;
  }}
</style>
</head>
<body>
{html_body}
</body>
</html>
"""
    os.makedirs(os.path.dirname(HTML_PATH), exist_ok=True)
    with open(HTML_PATH, "w", encoding="utf-8") as f:
        f.write(full_html)
    print(f"Wrote HTML -> {HTML_PATH}")

    # Render PDF with headless Google Chrome (--no-pdf-header-footer removes Chrome's default timestamp while keeping CSS @page boxes!)
    cmd = [
        CHROME,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        "--allow-file-access-from-files",
        f"--print-to-pdf={PDF_OUT_WORKSPACE}",
        f"file://{HTML_PATH}",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if res.returncode != 0:
        print("Chrome stderr:", res.stderr)
        raise RuntimeError("Chrome print-to-pdf failed")
    shutil.copy2(PDF_OUT_WORKSPACE, PDF_OUT_ARTIFACT)
    sz = os.path.getsize(PDF_OUT_WORKSPACE) / (1024 * 1024)
    print(f"Rendered PDF ({sz:.2f} MB) -> {PDF_OUT_WORKSPACE}")
    print(f"Copied PDF -> {PDF_OUT_ARTIFACT}")

if __name__ == "__main__":
    main()
