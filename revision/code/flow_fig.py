"""Revision 1, B7: patient flow from each public release to every analysis (python3 -I). arg: OUT_PNG
Counts were read from the cached contact files and fits (hup_contact, hup_contact_extra, ds003029_contact) and the
exclusion notes of notebooks 16-18."""
import sys, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2, EXC, BOX = "#1f2328", "#59636e", "#fbeee8", "#eef3fb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
f, ax = plt.subplots(figsize=(12.3, 6.3)); ax.set_xlim(-2, 119); ax.set_ylim(0, 100); ax.axis("off")

def box(x, y, t, w=26, h=6.5, fc=BOX, bold=False):
    ax.add_patch(plt.Rectangle((x - w / 2, y - h / 2), w, h, fc=fc, ec="#8c959f", lw=0.7))
    ax.text(x, y, t, ha="center", va="center", color=INK, fontsize=7.6, fontweight="bold" if bold else "normal", linespacing=1.25)
def arrow(x0, y0, x1, y1): ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
def excl(x, y, t, w=33): box(x, y, t, w=w, h=6.5, fc=EXC)

# HUP column (x = 22), ds003029 column (x = 72)
for X, top, rows in ((20, "HUP, OpenNeuro ds004100\n58 patients", [
        ("no ictal recording (sub-HUP165): 1\nno SOZ / resection labels (sub-HUP132): 1", "56 with ictal data\n(42 first set + 14 added later)"),
        ("no channel recruited in the recording: 4\n(2 first set, 2 added)", "52 scored at contact scale\n34 seizure-free / 18 not")]),
                     (70, "ds003029, OpenNeuro v1.0.7\n35 patients", [
        ("UMF 002-005: only 1-2 s of data\naround the onset mark: 4", "31 with ictal data\n(NIH, UMMC, JHH, UMF)"),
        ("no channel recruited (pt12): 1", "30 scored at contact scale")])):
    box(X, 92, top, bold=True); y = 92
    for e, keep in rows:
        arrow(X, y - 3.3, X, y - 15.2); excl(X + 30, y - 9, e); arrow(X, y - 9, X + 13.5, y - 9); y -= 18.5; box(X, y, keep)

# per-analysis subsets
box(7, 34, "resected-channel\noutcome: 40\n(first set; 17 not\nseizure-free)", w=16, h=11)
box(25.5, 34, "next seizure: 28\n(first set, 2 seizures,\nrecruitment in both)", w=17, h=11)
box(42, 34, "cross-seizure\nstability: 38", w=13, h=11)
for x in (7, 25.5, 42): arrow(20, 51.7, x, 39.6)
box(62, 34, "SOZ localisation: 29\n(1 without SOZ labels)", w=17, h=11)
box(81, 34, "outcome: 25\n(5 not operated;\n18 / 7)", w=15, h=11)
box(99, 34, "next seizure: 22\nstability: 26", w=16, h=11)
for x in (62, 81, 99): arrow(70, 51.7, x, 39.6)

# pooled
box(20, 10, "Pooled outcome (Table 5): 52 + 25 = 77\n25 not seizure-free", w=36, h=8, bold=True)
box(56, 10, "Localisation: 52 + 29 = 81", w=24, h=8, bold=True)
box(92, 10, "Robustness and\nrevision checks: 52 + 30 = 82", w=32, h=8, bold=True)
ax.text(0, 2, "Region scale (30 HUP patients) and the single-patient development fit (Penn sub-PID08) are separate cohorts and not shown.",
        color=INK2, fontsize=7)
f.savefig(sys.argv[1], dpi=200, bbox_inches="tight"); print("saved", sys.argv[1])
