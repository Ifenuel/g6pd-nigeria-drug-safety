#!/usr/bin/env python3
"""Generate 3 publication-grade 300-DPI figures for Pharmacogenomics (T&F)."""
import math, os
from PIL import Image, ImageDraw, ImageFont

OUT_DIR = "figures"
os.makedirs(OUT_DIR, exist_ok=True)

# Pick Times New Roman if available, else Liberation Serif
def pick_font(candidates, size):
    for p in candidates:
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()

REG_PATHS = [
    "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
]
BOLD_PATHS = [
    "/usr/share/fonts/truetype/liberation/LiberationSerif-Bold.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf",
]
ITAL_PATHS = [
    "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Italic.ttf",
]

S = 2  # 2x supersampling for crisp anti-aliased output

def make_canvas(w_px, h_px):
    img = Image.new("RGB", (w_px * S, h_px * S), "white")
    draw = ImageDraw.Draw(img)
    return img, draw

def save_300dpi(img, path, w_px, h_px):
    out = img.resize((w_px, h_px), Image.Resampling.LANCZOS)
    out.save(path, dpi=(300, 300))
    print("Saved:", path, out.size)

def draw_text_right(draw, x, y, text, font, fill="black"):
    bb = draw.textbbox((0, 0), text, font=font)
    tw, th = bb[2] - bb[0], bb[3] - bb[1]
    draw.text((x - tw, y - th / 2 - bb[1]), text, font=font, fill=fill)

def draw_text_left(draw, x, y, text, font, fill="black"):
    bb = draw.textbbox((0, 0), text, font=font)
    th = bb[3] - bb[1]
    draw.text((x, y - th / 2 - bb[1]), text, font=font, fill=fill)

def draw_text_center(draw, x, y, text, font, fill="black"):
    bb = draw.textbbox((0, 0), text, font=font)
    tw, th = bb[2] - bb[0], bb[3] - bb[1]
    draw.text((x - tw / 2, y - th / 2 - bb[1]), text, font=font, fill=fill)

def draw_circle(draw, cx, cy, r, fill="black", outline="black", width=2):
    draw.ellipse((cx - r, cy - r, cx + r, cy + r), fill=fill, outline=outline, width=width * S)

def draw_square(draw, cx, cy, r, fill="black", outline="black", width=2):
    draw.rectangle((cx - r, cy - r, cx + r, cy + r), fill=fill, outline=outline, width=width * S)

def draw_diamond(draw, cx, cy, r, fill="black", outline="black", width=2):
    pts = [(cx, cy - r), (cx + r, cy), (cx, cy + r), (cx - r, cy)]
    draw.polygon(pts, fill=fill, outline=outline)

# ==============================================================================
# FIGURE 1: G6PD A- (rs1050828, c.202G>A) allele frequency with Wilson 95% CIs
# ==============================================================================
def make_fig1():
    W, H = 2250, 1250  # 7.5 x 4.17 in at 300 DPI
    img, draw = make_canvas(W, H)
    f_title = pick_font(BOLD_PATHS, 42 * S)
    f_sub = pick_font(REG_PATHS, 30 * S)
    f_lbl = pick_font(REG_PATHS, 32 * S)
    f_lbl_b = pick_font(BOLD_PATHS, 32 * S)
    f_val = pick_font(REG_PATHS, 29 * S)
    f_axis = pick_font(REG_PATHS, 30 * S)
    f_note = pick_font(ITAL_PATHS, 26 * S)

    # Title
    draw_text_left(draw, 80 * S, 65 * S, "G6PD A- (rs1050828, c.202G>A) Allele Frequency Across Populations", f_title)
    draw_text_left(draw, 80 * S, 118 * S, "Point estimates with Wilson 95% confidence intervals (X-chromosome allele counts)", f_sub, fill="#333333")

    rows = [
        ("Yoruba, Ibadan (YRI, 1000G)", 20.73, 15.23, 27.57, "20.7% (34/164)", "nigeria"),
        ("Esan, Edo State (ESN, 1000G)", 15.86, 10.81, 22.68, "15.9% (23/145)", "nigeria"),
        ("Pooled Nigerian (ESN + YRI)", 18.45, 14.52, 23.15, "18.4% (57/309)", "pooled"),
        ("Non-Nigerian 1000G African", 11.24, 9.10, 13.80, "11.2% (78/694)", "wider"),
        ("gnomAD v4 African exomes", 13.10, 12.70, 13.51, "13.1% (3,458/26,398)", "wider"),
        ("gnomAD v4 African genomes", 11.57, 11.22, 11.93, "11.6% (3,566/30,814)", "wider"),
    ]

    x0, x1 = 690 * S, 1660 * S
    y_top, y_bot = 210 * S, 960 * S
    xmax = 30.0
    def xmap(v):
        return x0 + (v / xmax) * (x1 - x0)

    # Vertical gridlines
    for tick in [0, 5, 10, 15, 20, 25, 30]:
        tx = xmap(tick)
        draw.line((tx, y_top - 20 * S, tx, y_bot + 10 * S), fill="#E0E0E0", width=2 * S)
        draw_text_center(draw, tx, y_bot + 45 * S, f"{tick}%", f_axis)

    # Separator between Nigerian and wider African
    sep_y = y_top + 2.5 * ((y_bot - y_top) / (len(rows) - 1))
    draw.line((80 * S, sep_y, 2170 * S, sep_y), fill="#BBBBBB", width=2 * S)

    # Axes
    draw.line((x0, y_bot + 10 * S, x1, y_bot + 10 * S), fill="black", width=3 * S)
    draw.line((x0, y_top - 20 * S, x0, y_bot + 10 * S), fill="black", width=3 * S)

    # Plot rows
    for i, (label, est, lo, hi, right_txt, kind) in enumerate(rows):
        yc = y_top + i * ((y_bot - y_top) / (len(rows) - 1))
        font_use = f_lbl_b if kind == "pooled" else f_lbl
        draw_text_right(draw, x0 - 30 * S, yc, label, font_use)
        # CI bar
        lx, hx, ex = xmap(lo), xmap(hi), xmap(est)
        draw.line((lx, yc, hx, yc), fill="black", width=4 * S)
        cap = 10 * S
        draw.line((lx, yc - cap, lx, yc + cap), fill="black", width=3 * S)
        draw.line((hx, yc - cap, hx, yc + cap), fill="black", width=3 * S)
        # Marker
        r = 13 * S
        if kind == "nigeria":
            draw_circle(draw, ex, yc, r, fill="black", outline="black", width=2)
        elif kind == "pooled":
            draw_diamond(draw, ex, yc, 16 * S, fill="black", outline="black", width=2)
        else:
            draw_circle(draw, ex, yc, r, fill="white", outline="black", width=3)
        # Right value label
        draw_text_left(draw, x1 + 35 * S, yc, right_txt, f_val)

    # Axis title
    draw_text_center(draw, (x0 + x1) / 2, y_bot + 105 * S, "Allele frequency (% of X chromosomes)", f_lbl_b)

    # Legend + statistical note
    ly = y_bot + 185 * S
    draw_circle(draw, 120 * S, ly, 10 * S, fill="black", outline="black", width=2)
    draw_text_left(draw, 145 * S, ly, "Nigerian 1000G cohorts", f_note)
    draw_diamond(draw, 540 * S, ly, 12 * S, fill="black", outline="black", width=2)
    draw_text_left(draw, 565 * S, ly, "Pooled Nigerian (ESN + YRI)", f_note)
    draw_circle(draw, 1015 * S, ly, 10 * S, fill="white", outline="black", width=3)
    draw_text_left(draw, 1040 * S, ly, "Wider African reference cohorts", f_note)
    draw_text_left(draw, 80 * S, ly + 48 * S, "Pooled Nigerian vs. non-Nigerian 1000G AFR: Fisher's exact P = 0.0026; YRI vs. gnomAD exomes: P = 0.0072; ESN vs. YRI: P = 0.305.", f_note, fill="#333333")

    save_300dpi(img, f"{OUT_DIR}/Figure1_G6PD_A_minus_frequencies.png", W, H)

# ==============================================================================
# FIGURE 2: Rare non-A- G6PD variants in gnomAD v4 African exomes & genomes
# ==============================================================================
def make_fig2():
    W, H = 2250, 1450
    img, draw = make_canvas(W, H)
    f_title = pick_font(BOLD_PATHS, 40 * S)
    f_sub = pick_font(REG_PATHS, 29 * S)
    f_lbl = pick_font(REG_PATHS, 30 * S)
    f_lbl_b = pick_font(BOLD_PATHS, 30 * S)
    f_axis = pick_font(REG_PATHS, 29 * S)
    f_note = pick_font(ITAL_PATHS, 26 * S)

    draw_text_left(draw, 80 * S, 65 * S, "Rare Non-A- G6PD Variants in gnomAD v4 African Cohorts", f_title)
    draw_text_left(draw, 80 * S, 118 * S, "MANE Select (NM_001042351.3) coordinates; all were absent (0/309) in Nigerian ESN and YRI", f_sub, fill="#333333")

    # (label, exome_pct, genome_pct, is_uncertain)
    variants = [
        ("c.968T>C p.Leu323Pro (A-968 / Betica-Selma)", 70/26401*100, 142/31208*100, False),
        ("c.1048G>C p.Asp350His*", 93/26403*100, 111/31043*100, True),
        ("c.542A>T p.Asp181Val (Santamaria)", 23/26402*100, 38/30751*100, False),
        ("c.1360C>T p.Arg454Cys (Union)", 6/26393*100, 11/31171*100, False),
        ("c.563C>T p.Ser188Phe (Mediterranean)", 8/26401*100, 4/30815*100, False),
        ("c.697G>A p.Val233Ile*", 4/26402*100, 5/30842*100, True),
        ("c.844G>C p.Asp282His (Seattle)", 2/26402*100, 3/31124*100, False),
        ("c.187G>A p.Glu63Lys", 2/26396*100, 2/30907*100, False),
        ("c.634A>G p.Met212Val*", 1/26390*100, 2/30749*100, True),
        ("c.241C>T p.Arg81Cys", None, 2/30951*100, False),
    ]

    x0, x1 = 920 * S, 2060 * S
    y_top, y_bot = 215 * S, 1140 * S
    log_min, log_max = math.log10(0.002), math.log10(1.0)
    def xmap(pct):
        return x0 + (math.log10(pct) - log_min) / (log_max - log_min) * (x1 - x0)

    for tick, tlbl in [(0.003, "0.003%"), (0.01, "0.01%"), (0.03, "0.03%"), (0.1, "0.1%"), (0.3, "0.3%"), (1.0, "1.0%")]:
        tx = xmap(tick)
        draw.line((tx, y_top - 20 * S, tx, y_bot + 15 * S), fill="#E0E0E0", width=2 * S)
        draw_text_center(draw, tx, y_bot + 48 * S, tlbl, f_axis)

    draw.line((x0, y_bot + 15 * S, x1, y_bot + 15 * S), fill="black", width=3 * S)
    draw.line((x0, y_top - 20 * S, x0, y_bot + 15 * S), fill="black", width=3 * S)

    step = (y_bot - y_top) / (len(variants) - 1)
    for i, (lbl, ex, ge, unc) in enumerate(variants):
        yc = y_top + i * step
        draw.line((x0, yc, x1, yc), fill="#F2F2F2", width=2 * S)
        draw_text_right(draw, x0 - 25 * S, yc, lbl, f_lbl, fill="#444444" if unc else "black")
        if ex is not None and ge is not None:
            draw.line((xmap(ex), yc, xmap(ge), yc), fill="#888888", width=3 * S)
        if ex is not None:
            draw_circle(draw, xmap(ex), yc, 12 * S, fill="white", outline="black", width=3)
        if ge is not None:
            draw_square(draw, xmap(ge), yc, 11 * S, fill="black", outline="black", width=2)

    draw_text_center(draw, (x0 + x1) / 2, y_bot + 108 * S, "Alternate allele frequency (% of X chromosomes, log scale)", f_lbl_b)

    ly = y_bot + 190 * S
    draw_circle(draw, 120 * S, ly, 10 * S, fill="white", outline="black", width=3)
    draw_text_left(draw, 145 * S, ly, "gnomAD v4 African exomes (n ~ 26,400 X chr)", f_note)
    draw_square(draw, 840 * S, ly, 10 * S, fill="black", outline="black", width=2)
    draw_text_left(draw, 865 * S, ly, "gnomAD v4 African genomes (n ~ 30,800 X chr)", f_note)
    draw_text_left(draw, 80 * S, ly + 48 * S, "*Uncertain or conflicting ClinVar classification (excluded from main deficient total). All non-A- deficient alleles sum to +0.45% (exomes) and +0.67% (genomes).", f_note, fill="#333333")

    save_300dpi(img, f"{OUT_DIR}/Figure2_rare_G6PD_variants_gnomAD.png", W, H)

# ==============================================================================
# FIGURE 3: Predicted HWE G6PD genotype proportions in ESN and YRI with 95% CIs
# ==============================================================================
def make_fig3():
    W, H = 2250, 1180
    img, draw = make_canvas(W, H)
    f_title = pick_font(BOLD_PATHS, 40 * S)
    f_sub = pick_font(REG_PATHS, 29 * S)
    f_lbl = pick_font(REG_PATHS, 32 * S)
    f_lbl_b = pick_font(BOLD_PATHS, 32 * S)
    f_val = pick_font(REG_PATHS, 28 * S)
    f_axis = pick_font(REG_PATHS, 29 * S)
    f_note = pick_font(ITAL_PATHS, 26 * S)

    draw_text_left(draw, 80 * S, 65 * S, "Predicted G6PD Genotype Proportions in Nigerian Cohorts", f_title)
    draw_text_left(draw, 80 * S, 118 * S, "Hardy-Weinberg projections from G6PD A- allele frequencies with propagated 95% confidence intervals", f_sub, fill="#333333")

    # (row_label, esn_est, esn_lo, esn_hi, yri_est, yri_lo, yri_hi)
    cats = [
        ("Heterozygous females (variable phenotype)", 26.7, 19.3, 35.1, 32.9, 25.8, 39.9),
        ("Hemizygous deficient males", 15.9, 10.8, 22.7, 20.7, 15.2, 27.6),
        ("All complete genetic deficiency (1:1 sex ratio)", 9.2, 6.0, 13.9, 12.5, 8.8, 17.6),
        ("Homozygous deficient females", 2.5, 1.2, 5.1, 4.3, 2.3, 7.6),
    ]

    x0, x1 = 760 * S, 1780 * S
    y_top, y_bot = 230 * S, 860 * S
    xmax = 45.0
    def xmap(v):
        return x0 + (v / xmax) * (x1 - x0)

    for tick in [0, 5, 10, 15, 20, 25, 30, 35, 40, 45]:
        tx = xmap(tick)
        draw.line((tx, y_top - 30 * S, tx, y_bot + 40 * S), fill="#E0E0E0", width=2 * S)
        draw_text_center(draw, tx, y_bot + 75 * S, f"{tick}%", f_axis)

    draw.line((x0, y_bot + 40 * S, x1, y_bot + 40 * S), fill="black", width=3 * S)
    draw.line((x0, y_top - 30 * S, x0, y_bot + 40 * S), fill="black", width=3 * S)

    step = (y_bot - y_top) / (len(cats) - 1)
    off = 22 * S
    for i, (lbl, ee, el, eh, ye, yl, yh) in enumerate(cats):
        yc = y_top + i * step
        draw_text_right(draw, x0 - 30 * S, yc, lbl, f_lbl)
        # ESN (upper offset, grey circle)
        y_esn = yc - off
        draw.line((xmap(el), y_esn, xmap(eh), y_esn), fill="#777777", width=4 * S)
        draw_circle(draw, xmap(ee), y_esn, 12 * S, fill="#888888", outline="black", width=2)
        draw_text_left(draw, x1 + 30 * S, y_esn, f"ESN: {ee:.1f}% ({el:.1f}-{eh:.1f}%)", f_val, fill="#444444")
        # YRI (lower offset, black square)
        y_yri = yc + off
        draw.line((xmap(yl), y_yri, xmap(yh), y_yri), fill="black", width=4 * S)
        draw_square(draw, xmap(ye), y_yri, 11 * S, fill="black", outline="black", width=2)
        draw_text_left(draw, x1 + 30 * S, y_yri, f"YRI: {ye:.1f}% ({yl:.1f}-{yh:.1f}%)", f_val, fill="black")

    draw_text_center(draw, (x0 + x1) / 2, y_bot + 135 * S, "Predicted proportion (%)", f_lbl_b)

    ly = y_bot + 210 * S
    draw_circle(draw, 120 * S, ly, 10 * S, fill="#888888", outline="black", width=2)
    draw_text_left(draw, 145 * S, ly, "Esan, Edo State (ESN; q = 15.9%)", f_note)
    draw_square(draw, 720 * S, ly, 10 * S, fill="black", outline="black", width=2)
    draw_text_left(draw, 745 * S, ly, "Yoruba, Ibadan (YRI; q = 20.7%)", f_note)
    draw_text_left(draw, 80 * S, ly + 48 * S, "Complete genetic deficiency = (q + q^2)/2; heterozygous females require quantitative enzyme testing before high-risk oxidant drugs.", f_note, fill="#333333")

    save_300dpi(img, f"{OUT_DIR}/Figure3_predicted_genotype_proportions.png", W, H)

if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
