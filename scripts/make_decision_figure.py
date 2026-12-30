"""Make Figure 4: clinical decision pathway for G6PD testing before oxidant drugs."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FONT_DIR = os.path.join(BASE, "fonts")
font_files = ["Tinos-Regular.ttf", "Tinos-Bold.ttf", "Tinos-Italic.ttf", "Tinos-BoldItalic.ttf"]
if all(os.path.exists(os.path.join(FONT_DIR, f)) for f in font_files):
    for f in font_files:
        font_manager.fontManager.addfont(os.path.join(FONT_DIR, f))
    FAMILY = "Tinos"
else:
    FAMILY = "DejaVu Serif"
plt.rcParams["font.family"] = FAMILY

fig, ax = plt.subplots(figsize=(7.4, 9.0), dpi=300)
ax.set_xlim(0, 100)
ax.set_ylim(0, 120)
ax.axis("off")

INK = "#111111"
LIGHT = "#F4F4F4"
MID = "#E6E6E6"


def box(x, y, w, h, text, fc="white", fs=8.8, bold=False, align="center"):
    patch = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.35,rounding_size=1.2",
        linewidth=1.0, edgecolor=INK, facecolor=fc, zorder=2
    )
    ax.add_patch(patch)
    ax.text(
        x, y, text, ha="center", va="center", fontsize=fs,
        fontweight="bold" if bold else "normal", color=INK,
        linespacing=1.35, wrap=True, zorder=3
    )
    return (x, y, w, h)


def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=11,
        linewidth=0.9, color=INK, zorder=1
    ))


# Top question
box(50, 113, 78, 9, "Oxidant drug needed: check the drug and dose", fc=MID, fs=10.2, bold=True)
# Branch spine from the top question to the three risk rows
ax.plot([50, 50], [108.5, 43], color=INK, linewidth=0.9, zorder=1)

# Low risk
box(24, 91, 42, 18,
    "Low-to-no risk\nSingle low-dose primaquine 0.25 mg/kg for\nP. falciparum; chloroquine; hydroxychloroquine;\nquinine; sulfamethoxazole",
    fc=LIGHT, fs=8.0, bold=False)
box(76, 91, 42, 18,
    "Use the standard dose.\nNo G6PD test is needed before single\nlow-dose primaquine for P. falciparum.",
    fc="white", fs=8.0)
arrow(50, 91, 45.5, 91)
arrow(45.2, 91, 54.8, 91)

# Medium risk
box(24, 68, 42, 13,
    "Medium risk\nNitrofurantoin; primaquine 0.75 mg/kg or\n45 mg once weekly for 8 weeks",
    fc=LIGHT, fs=8.0)
box(76, 68, 42, 13,
    "Use with caution.\nMonitor for anaemia.\nTest if available.",
    fc="white", fs=8.0)
arrow(50, 68, 45.5, 68)
arrow(45.2, 68, 54.8, 68)

# High risk
box(24, 43, 42, 16,
    "High risk\nStandard-dose primaquine 0.25-0.5 mg/kg daily\nfor 14 days; tafenoquine; rasburicase; dapsone;\nmethylene blue; pegloticase; toluidine blue",
    fc=LIGHT, fs=8.0)
box(76, 43, 42, 16,
    "Know the G6PD status before treatment.\nIf status is unknown, test first.\nThen use the result below.",
    fc="white", fs=8.0)
arrow(50, 43, 45.5, 43)
arrow(45.2, 43, 54.8, 43)

# Testing decision
box(76, 23, 42, 9, "G6PD result", fc=MID, fs=9.4, bold=True)
arrow(76, 35, 76, 27.5)

# Outcomes
box(18, 8.5, 30, 10,
    "Normal\nUse the standard dose.", fc="white", fs=8.0)
box(50, 8.5, 30, 10,
    "Deficient\nAvoid the drug and\nchoose an alternative.", fc="white", fs=8.0)
box(82, 8.5, 30, 10,
    "Heterozygous female\nDo a quantitative enzyme test\nbefore a high-risk drug.", fc="white", fs=8.0)

# arrows from result to outcomes
arrow(68, 18.5, 34, 13.5)
arrow(76, 18.5, 62, 13.5)
arrow(84, 18.5, 78, 13.5)


plt.subplots_adjust(left=0.02, right=0.98, top=0.99, bottom=0.01)
out = os.path.join(BASE, "figures", "fig4_decision_pathway.png")
os.makedirs(os.path.dirname(out), exist_ok=True)
plt.savefig(out, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.08)
print("wrote", out)
