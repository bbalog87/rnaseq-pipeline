"""Draw docs/images/workflow.svg, the pipeline overview shown in the README.

Run from the repository folder:  python3 docs/make_workflow_svg.py
Plain SVG (no dependencies), so GitHub renders it sharply at any size.
"""
from pathlib import Path

W, H = 1800, 790
FONT = "Helvetica, Arial, 'Liberation Sans', 'DejaVu Sans', sans-serif"
INK, MUTED, LINE, CARD = "#1F2933", "#52606D", "#CBD2D9", "#FFFFFF"
# one colour per step (Okabe-Ito based, colour-blind safe)
STEPS = [
    ("1", "QC", "quality control", "qc", "#0072B2",
     ["Check inputs and design", "Select samples", "Filter genes (filterByExpr)",
      "TMM normalisation", "PCA, correlation, flags"]),
    ("2", "DE", "differential expression", "de", "#009E73",
     ["DESeq2 (Wald, apeglm)", "edgeR (quasi-likelihood)", "limma-voom (eBayes, treat)",
      "Pairs, covariates, contrasts", "MA, volcano, heatmap"]),
    ("3", "Enrichment", "GSEA and ORA", "enrich", "#D55E00",
     ["GSEA on all tested genes", "ORA of up and down genes", "Hallmark bundled, offline",
      "Your own GMT files", "MSigDB through msigdbr"]),
    ("4", "Report", "HTML, Word, PDF", "report", "#CC79A7",
     ["Quarto, or plain HTML", "QC, results, enrichment", "Methods text, references",
      "Exact command, versions", "Notes and warnings"]),
]
INPUTS = [("Count table", "raw counts, genes x samples"),
          ("Sample sheet", "groups, pairs, covariates"),
          ("Gene annotation", "optional, IDs to symbols"),
          ("Gene sets", "hallmark | GMT | --msigdb")]
OUTPUTS = [("Report", "HTML, Word, PDF"),
           ("DE tables", "de_results.csv per contrast"),
           ("Enrichment tables", "gsea_*.csv, ora_*.csv"),
           ("Figures", "PNG, PDF, SVG"),
           ("Expression matrix", "normalised, all samples")]

def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, s, size=16, weight="normal", fill=INK, anchor="start"):
    return (f'<text x="{x}" y="{y}" font-family="{FONT}" font-size="{size}" font-weight="{weight}" '
            f'fill="{fill}" text-anchor="{anchor}">{esc(s)}</text>')


def rect(x, y, w, h, fill=CARD, stroke=LINE, r=12, sw=1.5):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'


def arrow(x1, y1, x2, y2, color=MUTED):
    return (f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="2.5" '
            f'marker-end="url(#arrow)"/>')


out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" '
       f'aria-label="rnaseq-pipeline workflow">',
       '<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" '
       f'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{MUTED}"/></marker></defs>',
       rect(0, 0, W, H, fill="#F5F7FA", stroke="none", r=18),
       text(40, 58, "rnaseq-pipeline", 30, "bold"),
       text(275, 58, "raw counts to differential expression, enrichment and a report", 20, fill=MUTED)]

# inputs column
ix, iy, iw, ih, gap = 40, 110, 230, 70, 14
out.append(text(ix, iy - 14, "INPUTS", 14, "bold", MUTED))
for k, (t, sub) in enumerate(INPUTS):
    y = iy + k * (ih + gap)
    out.append(rect(ix, y, iw, ih))
    out.append(text(ix + 18, y + 30, t, 18, "bold"))
    out.append(text(ix + 18, y + 54, sub, 14, fill=MUTED))
in_mid = iy + (4 * ih + 3 * gap) / 2

# step cards
sx0, sy, sw_, sh, sgap = 330, 110, 270, 322, 26
out.append(text(sx0, sy - 14, "STEPS  (run all, or any subset with --steps)", 14, "bold", MUTED))
for k, (num, title, sub, key, col, lines) in enumerate(STEPS):
    x = sx0 + k * (sw_ + sgap)
    out.append(rect(x, sy, sw_, sh))
    out.append(f'<path d="M{x},{sy + 12} a12,12 0 0 1 12,-12 h{sw_ - 24} a12,12 0 0 1 12,12 v58 h-{sw_} z" fill="{col}"/>')
    out.append(f'<circle cx="{x + 32}" cy="{sy + 35}" r="18" fill="#FFFFFF"/>')
    out.append(text(x + 32, sy + 42, num, 20, "bold", col, "middle"))
    out.append(text(x + 62, sy + 32, title, 20, "bold", "#FFFFFF"))
    out.append(text(x + 62, sy + 54, sub, 15, "normal", "#FFFFFF"))
    for j, ln in enumerate(lines):
        y = sy + 104 + j * 36
        out.append(f'<circle cx="{x + 22}" cy="{y - 5}" r="3.5" fill="{col}"/>')
        out.append(text(x + 36, y, ln, 15))
    out.append(text(x + sw_ / 2, sy + sh - 18, f"--steps {key}", 13.5, fill=MUTED, anchor="middle"))
    if k < 3:
        out.append(arrow(x + sw_ + 3, sy + 35, x + sw_ + sgap - 3, sy + 35))
out.append(arrow(ix + iw + 4, in_mid, sx0 - 6, in_mid))

# outputs column
ox = sx0 + 4 * sw_ + 3 * sgap + 40
ow = W - 40 - ox
out.append(text(ox, iy - 14, "OUTPUTS", 14, "bold", MUTED))
oh, ogap = 56, 10.5
for k, (t, sub) in enumerate(OUTPUTS):
    y = iy + k * (oh + ogap)
    out.append(rect(ox, y, ow, oh))
    out.append(text(ox + 16, y + 24, t, 16, "bold"))
    if sub:
        out.append(text(ox + 16, y + 45, sub, 13.5, fill=MUTED))
last_x = sx0 + 3 * (sw_ + sgap) + sw_
out.append(arrow(last_x + 4, in_mid, ox - 6, in_mid))

# traceability band
by = 470
out.append(rect(330, by, 4 * sw_ + 3 * sgap, 104, fill="#E8EEF4", stroke="none"))
out.append(text(350, by + 30, "Every run is traceable", 17, "bold"))
items = [("run_manifest.json", "versions, options, MD5 checksums"), ("config_used.yaml", "repeat the run exactly"),
         ("pipeline.log", "every message, time-stamped"), ("checkpoints/", "rerun later steps only")]
cw = (4 * sw_ + 3 * sgap - 40) / 4
for k, (t, sub) in enumerate(items):
    x = 350 + k * cw
    out.append(text(x, by + 62, t, 15, "bold"))
    out.append(text(x, by + 84, sub, 14, fill=MUTED))
for k in range(4):
    x = sx0 + k * (sw_ + sgap) + sw_ / 2
    out.append(f'<line x1="{x}" y1="{sy + sh}" x2="{x}" y2="{by}" stroke="{LINE}" stroke-width="2" stroke-dasharray="5 5"/>')

# run-anywhere band
ry, rgap = 625, 20
rw = (W - 80 - 4 * rgap) / 5
out.append(text(40, ry - 12, "RUNS ON", 14, "bold", MUTED))
envs = [("Rscript", "Linux, macOS, WSL"), ("conda / mamba", "pinned lock file"),
        ("Apptainer", "oras://ghcr.io image"), ("SLURM", "single jobs, arrays"),
        ("GitHub Actions", "tests and validation")]
for k, (t, sub) in enumerate(envs):
    x = 40 + k * (rw + rgap)
    out.append(rect(x, ry, rw, 70))
    out.append(text(x + 18, ry + 30, t, 17, "bold"))
    out.append(text(x + 18, ry + 54, sub, 14, fill=MUTED))
out.append(text(40, H - 28, "For research use only. Not validated for clinical or diagnostic use.", 13, fill=MUTED))
out.append(text(W - 40, H - 28, "github.com/bbalog87/rnaseq-pipeline", 13, fill=MUTED, anchor="end"))
out.append("</svg>")

dest = Path(__file__).resolve().parent / "images" / "workflow.svg"
dest.parent.mkdir(exist_ok=True)
dest.write_text("\n".join(out) + "\n", encoding="utf-8")
print("written", dest)
