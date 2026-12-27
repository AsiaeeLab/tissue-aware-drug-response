#!/usr/bin/env python3
"""Regenerate the six E13 manuscript figures from audited CSV reports.

Run with Python 3.9+, NumPy, pandas, SciPy and Matplotlib (3.9+). No fitted
objects or raw data are loaded. The only historical constants are the eight
legacy E8 occurrence counts transcribed from the Stage A audit, section 4.
"""
import os
from pathlib import Path

# Configure numerical libraries and headless rendering before importing them.
os.environ.update(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MPLBACKEND="Agg")
os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".mplconfig"))

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text
from scipy.stats import wilcoxon

DATA = Path(os.environ.get("DSEN_REVISION_DIR", "../../results/revision"))
MAIN, A, B, C = (DATA / name for name in ("e13_main", "e13_stage_a", "e13_stage_b", "e13_stage_c"))
OUT = Path(__file__).resolve().parents[2] / "manuscript" / "Figures"

ORANGE, BLUE, TEAL, PINK = "#D55E00", "#0072B2", "#009E73", "#CC79A7"
NAVY, SKY, PURPLE = "#164B75", "#56B4E9", "#623985"
INK, MUTED, GRAY, LIGHT = "#192D3B", "#526675", "#666666", "#999999"
REF = dict(color="#657581", lw=0.95, ls=(0, (4, 3)), zorder=1)
BLOOD = "HAEMATOPOIETIC_AND_LYMPHOID_TISSUE"
TISSUE = {
    "BREAST": "Breast", "CENTRAL_NERVOUS_SYSTEM": "CNS", BLOOD: "Blood",
    "LARGE_INTESTINE": "Large intestine", "LUNG": "Lung", "OVARY": "Ovary",
    "PANCREAS": "Pancreas", "SKIN": "Skin",
}
STYLE = {
    "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
    "font.size": 8.6, "text.color": INK, "axes.labelcolor": INK,
    "axes.labelsize": 9.6, "axes.labelpad": 5, "axes.axisbelow": True,
    "axes.spines.right": False, "axes.spines.top": False,
    "axes.linewidth": 0.7, "axes.edgecolor": "#8696A1",
    "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6, "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.major.width": 0.65, "ytick.major.width": 0.65,
    "grid.alpha": 0.25, "grid.color": "#879AA8", "grid.linewidth": 0.65,
    "grid.linestyle": "--", "figure.facecolor": "white", "axes.facecolor": "white",
    "legend.frameon": True, "legend.edgecolor": "none", "legend.framealpha": 1,
    "legend.facecolor": "white", "legend.fontsize": 8.4, "legend.handletextpad": 0.55,
    "legend.borderaxespad": 0.25, "legend.labelspacing": 0.6, "legend.columnspacing": 1.2,
    "pdf.fonttype": 42, "pdf.use14corefonts": False, "savefig.facecolor": "white",
}


def read(path, **kw):
    return pd.read_csv(path, float_precision="round_trip", **kw)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def panel(fig, tag, title, left, top, bounds, grid="x"):
    """Place the heading and frame separately in inches from the upper left."""
    w, h = fig.get_size_inches()
    x0, x1, y0, y1 = bounds
    fig.text(left/w, 1-top/h, tag + ".", fontsize=13, weight="bold", va="baseline")
    fig.text((left+0.31)/w, 1-top/h, title, fontsize=10.8, weight="bold", va="baseline")
    ax = fig.add_axes([x0/w, 1-y1/h, (x1-x0)/w, (y1-y0)/h])
    ax.grid(axis=grid)
    return ax


def save(fig, stem):
    """Reject clipped or colliding text at the final 300-dpi print size."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    labels = []
    for label in fig.findobj(Text):
        if not label.get_visible() or not label.get_text().strip():
            continue
        # Exclude leader lines from an annotation's text rectangle.
        box = Text.get_window_extent(label, renderer)
        if not box.width or not box.height:
            continue
        name = label.get_text()
        check(fig.bbox.contains(*box.min) and fig.bbox.contains(*box.max),
              f"{stem}: clipped label {name!r}")
        for other, rect in labels:
            check(not box.overlaps(rect), f"{stem}: overlapping labels {name!r} and {other!r}")
        labels.append((name, box))
    for ext in ("pdf", "png"):
        path = OUT / f"{stem}.{ext}"
        metadata = {"CreationDate": None, "ModDate": None} if ext == "pdf" else {}
        fig.savefig(path, dpi=300, metadata=metadata)
        check(path.stat().st_size > 1000, f"Empty export: {path}")
    plt.close(fig)


def key(color, label, marker="o"):
    return Line2D([], [], marker=marker, color=color, linestyle="none",
                  markersize=5.4, label=label)


def note(ax, x, y, label, **kwargs):
    ax.text(x, y, label, va="top", transform=ax.transAxes,
            fontsize=8.6, linespacing=1.5, **kwargs)


def gain_bars(ax, gains, marks=None, digits=2):
    gains = gains.sort_values(ascending=False)
    y = np.arange(len(gains))
    ax.barh(y, gains, height=0.59, color=np.where(gains > 0, ORANGE, BLUE))
    ax.axvline(0, **REF)
    ax.set_yticks(y, [TISSUE[t] if t != BLOOD else "Blood (Heme)" for t in gains.index])
    ax.set_ylim(len(gains)-0.42, -0.58)
    ax.tick_params(axis="y", length=0, pad=6)
    ax.set_xlabel("Mean MSE reduction vs. EN (%)")
    for i, (tissue, v) in enumerate(gains.items()):
        label = f"{v:+.{digits}f}%{(marks or {}).get(tissue, '')}".replace("-", "−")
        ax.annotate(label, (v, i), xytext=(4 if v > 0 else -4, 0),
                    textcoords="offset points", va="center", ha="left" if v > 0 else "right",
                    fontsize=8.4, weight="medium")
    return ", ".join(f"{TISSUE[t]} {v:+.4f}%" for t, v in gains.items())


def tissue_tests():
    # Recover absolute paired differences from the saved relative gains. Direct
    # subtraction of CSV-rounded MSEs can erase nonzero differences near zero.
    data = read(MAIN / "e13_per_drug_tissue.csv").set_index(["tissue", "drug"])
    en = data.loc[data.arm == "en", "outer_mse"]
    delta = data.loc[data.arm == "dsen", "pct_vs_en"] * en / 100
    check(delta.notna().all() and len(delta) == 1643, "Unexpected tissue pairs")
    raw = delta.groupby(level="tissue").apply(
        lambda v: wilcoxon(v, correction=True, method="approx").pvalue
    ).sort_values()
    holm = (raw * np.arange(len(raw), 0, -1)).cummax().clip(upper=1)
    markers = {t: "*" if holm[t] < .05 else "†" for t in raw.index if raw[t] < .05}
    check(markers == {"CENTRAL_NERVOUS_SYSTEM": "*", BLOOD: "*", "BREAST": "†"},
          "Recheck tissue-level significance")
    print("1A tests", ", ".join(f"{TISSUE[t]} p={raw[t]:.6g}, Holm={holm[t]:.6g}"
                                 for t in markers))
    return markers


def overview(per_drug, hp):
    fig = plt.figure(figsize=(12, 3.8), dpi=300)
    a = panel(fig, "A", "DSEN Nested CV by Tissue", .13, .28, (1.09, 3.96, .54, 3.06))
    b = panel(fig, "B", "Prediction Difficulty and MSE Reduction", 4.16, .28,
              (4.79, 8.31, .54, 3.06), "both")
    c = panel(fig, "C", "Full-Cohort Penalty Selection", 8.55, .28,
              (9.12, 11.85, .54, 3.06), "y")
    tissues = read(MAIN / "e13_tissue_summary.csv")
    gains = tissues[tissues.arm == "dsen"].set_index("tissue").mean_pct_vs_en
    a.set(xlim=(-1.93, 2.89), xticks=[-1, 0, 1, 2])
    print("1A", gain_bars(a, gains, tissue_tests(), 3))
    fig.text(2.42/12, .105/3.8, r"* Holm $p < 0.05$      † Unadjusted $p < 0.05$",
             ha="center", color=MUTED, fontsize=8.1)

    all_drugs = per_drug[per_drug.subgroup == "all"].set_index("drug")
    x = 1000 * all_drugs.loc[all_drugs.arm == "en", "outer_mse"]
    y = all_drugs.loc[all_drugs.arm == "dsen", "pct_vs_en"].reindex(x.index)
    groups = [(y > 0, ORANGE, "DSEN win"), (y < 0, BLUE, "EN win"), (y == 0, LIGHT, "Exact tie")]
    check([mask.sum() for mask, *_ in groups] == [72, 117, 35], "Unexpected nested outcomes")
    b.axhline(0, **REF)
    for mask, color, _ in groups:
        b.scatter(x[mask], y[mask], color=color, s=17, alpha=.74, lw=.35, edgecolors="white", zorder=2)
    b.set(xlim=(-2.7, 90), xticks=np.arange(0, 81, 20), ylim=(-17, 12),
          yticks=np.arange(-15, 11, 5), xlabel=r"EN nested CV MSE ($\times\,10^{-3}$)",
          ylabel="DSEN MSE reduction (%)")
    b.legend(handles=[key(col, f"{name} (n={mask.sum()})") for mask, col, name in groups],
             loc="upper right", handlelength=1, fontsize=8.1)
    outliers = {"Ponatinib": (12, 9.2), "CX-5461": (34, 7.5), "Quizartinib": (25, -13.8)}
    check(list(outliers) == [*y.nlargest(2).index, y.idxmin()], "Recheck drug labels")
    for name, pos in outliers.items():
        b.annotate(name, (x[name], y[name]), xytext=pos, fontsize=8.3, va="center", ha="center",
                   arrowprops=dict(arrowstyle="-", color=MUTED, lw=.7, shrinkB=3))
    print("1B", ", ".join(f"{name} {mask.sum()}" for mask, _, name in groups),
          ", ".join(f"{d} {y[d]:+.4f}%" for d in outliers))

    tau = [1, np.sqrt(2), 2, 2*np.sqrt(2), 4, np.inf]
    counts = [np.isclose(hp.tau_dsen, t, rtol=1e-12).sum() for t in tau]
    check(sum(counts) == len(hp) == 224 and np.array_equal(hp.use_dsen, np.isfinite(hp.tau_dsen)),
          "Unexpected tuning grid or fallback")
    bars = c.bar(range(6), counts, color=[ORANGE]*5 + [LIGHT], width=.66)
    c.bar_label(bars, padding=4, fontsize=9.2, weight="bold")
    c.set_xticks(range(6), [r"$1$", r"$\sqrt{2}$", r"$2$", r"$2\sqrt{2}$", r"$4$", r"$\infty$"],
                 fontsize=10.2)
    c.set(ylim=(0, 178), yticks=np.arange(0, 161, 40), ylabel="Drugs",
          xlabel=r"Penalty multiplier ($\tau$)")
    c.legend(handles=[Patch(color=ORANGE, label=f"Finite (n={sum(counts[:-1])})"),
                      Patch(color=LIGHT, label=f"EN fallback (n={counts[-1]})")],
             loc="upper left", handlelength=1.15)
    print("1C τ = 1, √2, 2, 2√2, 4, ∞", counts)
    save(fig, "fig1_dsen_overview")


def box_strip(ax, groups, colors, seed):
    """Offset the observations from the boxes so the quartiles stay visible."""
    rng = np.random.default_rng(seed)
    for i, (values, color) in enumerate(zip(groups, colors)):
        line = dict(color=color, linewidth=1.15)
        ax.boxplot(values, positions=[i-.135], widths=.28, manage_ticks=False,
                   showfliers=False, patch_artist=True,
                   boxprops=dict(edgecolor=color, facecolor=mpl.colors.to_rgba(color, .14)),
                   whiskerprops=line, capprops=line, medianprops=dict(color=INK, linewidth=1.6))
        ax.scatter(i+rng.uniform(.065, .31, len(values)), values, color=color,
                   s=11, lw=.28, edgecolor="white", alpha=.62, zorder=3)
    ax.set_xlim(-.5, len(groups)-.5)
    ax.tick_params(axis="x", length=0, pad=8)


def characterization(features):
    fig = plt.figure(figsize=(12.7, 4.3), dpi=300)
    a = panel(fig, "A", "Curated Target Recovery (n=182)", .12, .29,
              (.68, 3.71, .56, 3.54), "y")
    b = panel(fig, "B", "Stable Features per Drug", 3.99, .29,
              (4.59, 8.78, .56, 3.54), "y")
    c = panel(fig, "C", r"Own-Tissue High Expression ($z>1$)", 8.98, .29,
              (10.05, 12.56, .56, 3.54))

    rec = read(A / "tables/target_recovery_extended_summary.csv").sort_values("threshold")
    check((rec.n_drugs == 182).all() and np.allclose(rec.threshold, [.005, .05, .1, .25, .5, .75]),
          "Unexpected target recovery denominators or thresholds")
    curves = [
        ("en", "EN", NAVY, "-", "o"),
        ("dsen_combined", "DSEN combined", PURPLE, "--", "s"),
        ("dsen_shared", "DSEN shared", SKY, ":", "^"),
        ("dsen_tissue", "DSEN tissue", ORANGE, "-.", "D"),
    ]
    a.set_xscale("function", functions=(np.sqrt, np.square))
    for column, label, color, ls, marker in curves:
        a.plot(rec.threshold, rec[column+"_any_pct"], label=label, color=color,
               ls=ls, marker=marker, lw=1.65, ms=4.3, mew=.7, mec="white")
    a.set(xlim=(.0004, .83), ylim=(-2, 65), yticks=np.arange(0, 61, 10),
          xlabel="Minimum bootstrap selection frequency", ylabel="Drugs with a target recovered (%)")
    a.set_xticks(rec.threshold, [f"{v*100:g}%" for v in rec.threshold])
    a.legend(loc="upper right", handlelength=2.9)
    print("2A recovered / 182 at 0.5, 5, 10, 25, 50, 75%",
          " | ".join(f"{name} {rec[col+'_any_n'].tolist()}" for col, name, *_ in curves))

    active, fallback = features[features.use_dsen], features[~features.use_dsen]
    groups = [active.en_stable_features, active.dsen_shared_stable_features,
              active.dsen_tissue_stable_features, fallback.en_stable_features]
    names = ["EN", "DSEN shared", "DSEN tissue", "EN = DSEN"]
    box_strip(b, groups, [BLUE, PURPLE, ORANGE, GRAY], seed=13)
    b.set_xticks(range(4), [f"{name}\n({'active' if i < 3 else 'fallback'}, n={len(g)})"
                            for i, (name, g) in enumerate(zip(names, groups))], fontsize=8.1)
    b.set(ylim=(-5, 166), yticks=np.arange(0, 141, 20),
          ylabel="Distinct features in ≥50% of bootstraps")
    for i, group in enumerate(groups):
        b.text(i, 156, f"Median {group.median():.1f}", ha="center", va="center",
               fontsize=8.2, weight="bold")
    print("2B", ", ".join(f"{name} n={len(g)} median={g.median():.1f}"
                          for name, g in zip(names, groups)))

    spec = read(A / "e4_primary/tissue_specificity.csv")
    rows = spec[(spec.scenario == "all") & (spec.threshold == .5) &
                (spec.criterion == "z_gt_1")].set_index("tissue", verify_integrity=True)
    combo = rows.loc["Combined"]
    ratios = rows.drop("Combined").odds_ratio_vs_shared.sort_values(ascending=False)
    check(set(ratios.index) == set(TISSUE), "Missing tissue-specific odds ratios")
    c.set_xscale("log", base=2)
    c.set(xlim=(.82, 52), ylim=(9.85, -.6), xlabel="Odds ratio vs. matched shared block")
    c.set_xticks([1, 2, 4, 8, 16, 32], ["1", "2", "4", "8", "16", "32"])
    c.minorticks_off()
    c.axvline(1, **REF)
    c.axhline(1.83, lw=.7, color="#CBD4DB")
    positions = [0, *np.arange(2.45, 10, 1)]
    c.set_yticks(positions, ["Combined (MH)"] + [TISSUE[t] for t in ratios.index])
    c.get_yticklabels()[0].set_weight("bold")
    c.tick_params(axis="y", length=0, pad=5)
    for i, (y, ratio) in enumerate(zip(positions, [combo.odds_ratio_vs_shared, *ratios])):
        col = NAVY if i == 0 else ORANGE
        c.hlines(y, 1, ratio, color=col, alpha=.48, linewidth=1.55)
        c.plot(ratio, y, marker="D" if i == 0 else "o", color=col, ms=5.6)
        label = f"{ratio:.1f}" if i else rf"{ratio:.2f}  ($p={combo.permutation_p_vs_shared:.3f}$)"
        c.annotate(label, (ratio, y), (6, 0), textcoords="offset points", va="center",
                   fontsize=8.4, weight="normal" if i else "bold")
    # These counts belong to two different estimands. Only the matched pair
    # contributes to the combined Mantel–Haenszel odds ratio displayed above.
    matched = f"{combo.matched_tissue_n:,} tissue vs. {combo.matched_shared_n:,} shared"
    overall = f"{combo.tissue_expression_mapped:,} tissue occurrences overall"
    c.text(.5, .69, "Matched " + matched, transform=c.get_yaxis_transform(),
           va="center", ha="center", color=MUTED, fontsize=8.1)
    c.text(.5, 1.30, overall, transform=c.get_yaxis_transform(), va="center",
           ha="center", color=MUTED, fontsize=8.1)
    print(f"2C combined OR={combo.odds_ratio_vs_shared:.5f}, p={combo.permutation_p_vs_shared:.6f}, "
          f"matched {matched}, {overall}", ", ".join(f"{TISSUE[t]} {r:.2f}" for t, r in ratios.items()))
    save(fig, "fig2_dsen_characterization")


def feature_label(row, targets):
    if row.modality.startswith("RPPA"):
        display = row.feature.removesuffix("_Caution").replace("_", " ") + " (RPPA)"
    elif row.modality == "Expression":
        display = f"{row.gene} (Expr)"
    else:
        raise ValueError(f"Unrecognized case study feature: {row.feature}")
    block = "Shared" if row.block == "Shared" else TISSUE[row.tissue]
    return f"{display}{'*' if row.gene in targets else ''} · {block}"


def case_studies(per_drug, hp):
    drugs = ["Ponatinib", "Nilotinib", "Obatoclax Mesylate"]
    check(hp.set_index("drug").loc[drugs, "use_dsen"].all(), "Case study selected EN fallback")
    pred = read(MAIN / "e13_predictions.csv", usecols=["drug", "tissue", "cell_line", "y", "dsen"])
    gains = per_drug[per_drug.arm == "dsen"].set_index(["drug", "subgroup"])
    stable = read(A / "e4_primary/stable_features.csv")
    stable = stable[(stable.threshold == .5) & stable.drug.isin(drugs)]
    annotations = read(A / "e4_primary/drug_annotations.csv").set_index("drug").targets
    fig = plt.figure(figsize=(10.5, 9.3), dpi=300)
    for i, drug in enumerate(drugs):
        top = 3.1*i
        a = panel(fig, "ACE"[i], drug, .15, top+.27,
                  (.69, 4.23, top+.48, top+2.48), "both")
        b = panel(fig, "BDF"[i], "Tissue and Shared Features", 4.56, top+.27,
                  (6.85, 10.32, top+.48, top+2.48))
        p = pred[pred.drug == drug]
        blood = p.tissue == BLOOD
        overall, solid = (gains.loc[(drug, group)] for group in ("all", "solid_only"))
        check(len(p) == overall.n_test and (~blood).sum() == solid.n_test and p.cell_line.is_unique,
              f"Wrong held-out sample for {drug}")
        a.plot([0, 1.04], [0, 1.04], **REF)
        for mask, col in [(~blood, BLUE), (blood, ORANGE)]:
            a.scatter(p.y[mask], p.dsen[mask], s=14, c=col, alpha=.62, lw=.28,
                      edgecolor="white", zorder=2)
        ticks = np.linspace(0, 1, 6)
        # Some held-out predictions exceed 1. Do not clamp them to the AUC domain.
        a.set(xlim=(-.015, 1.03), ylim=(-.02, 1.125), xticks=ticks, yticks=ticks,
              xlabel="Observed GDSC AUC", ylabel="Predicted DSEN AUC")
        if i == 0:
            a.legend(handles=[key(ORANGE, "Blood"), key(BLUE, "Solid")],
                     loc="upper left", handlelength=1, ncol=2)
        stats = f"{overall.pct_vs_en:+.2f}% overall  ·  {solid.pct_vs_en:+.1f}% solid"
        x, y, align = (.97, .23, "right") if i < 2 else (.035, .96, "left")
        note(a, x, y, "MSE reduction vs. EN\n" + stats, ha=align)
        print(f"3{'ACE'[i]} {drug}, {blood.sum()} blood + {(~blood).sum()} solid, {stats}")

        # Use the stable tissue occurrences, not the deduplicated tissue union.
        # A shorter shared list leaves additional slots for tissue deviations.
        subset = stable[stable.drug == drug].sort_values(
            ["frequency", "feature", "tissue"], ascending=[False, True, True])
        shared = subset[subset.block == "Shared"].head(3)
        tissue = subset[subset.block == "Tissue"].head(6-len(shared))
        best = pd.concat([tissue, shared])
        check(len(best) == 6 and best.frequency.ge(.5).all(), f"Missing stable features for {drug}")
        targets = set(annotations[drug].split(";"))
        labels = [feature_label(row, targets) for row in best.itertuples()]
        y = np.arange(6) + .32*(best.block == "Shared").to_numpy()
        pct = 100*best.frequency.to_numpy()
        bars = b.barh(y, pct, height=.64, color=np.where(best.block == "Tissue", ORANGE, BLUE))
        b.set_yticks(y, labels)
        b.set(ylim=(6.0, -.68), xlim=(0, 116), xticks=np.arange(0, 101, 20),
              xlabel="Bootstrap selection frequency (%)")
        b.tick_params(axis="y", length=0, pad=6, labelsize=8.8)
        b.bar_label(bars, [f"{v:g}%" for v in pct], padding=4, fontsize=8.5)
        if any("*" in label for label in labels):
            fig.text(10.31/10.5, 1-(top+.27)/9.3, "* Curated target", fontsize=8.4,
                     ha="right", color=MUTED)
        print(f"3{'BDF'[i]}", ", ".join(f"{name} {value:g}%" for name, value in zip(labels, pct)))
    save(fig, "fig3_case_studies")


def external_validation():
    fig = plt.figure(figsize=(11.9, 4.45), dpi=300)
    a = panel(fig, "A", "External Prediction on Independent Cell Lines", .14, .29,
              (.68, 6.41, .56, 3.78), "y")
    b = panel(fig, "B", "Signature Reproducibility, GDSC ↔ CTRPv2 (n=68)", 6.68, .29,
              (8.36, 10.67, .56, 3.78))
    summary = read(B / "summary_predictions.csv")
    tests = read(B / "pairwise_tests.csv")

    def primary(df):
        return df[(df.stratum == "independent_seen") & (df.constant_correlation == "zero")]

    summary = primary(summary).set_index(["dataset", "method"], verify_integrity=True)
    tests = primary(tests)
    tests = tests[(tests.unit == "gdsc_column") & (tests.metric == "spearman")]
    q = tests.set_index(["dataset", "comparison"], verify_integrity=True).p_bh
    models = {
        "dsen": ("DSEN", ORANGE), "en": ("EN", BLUE), "en_ti": ("EN+TI", PINK),
        "rf": ("RF", TEAL), "tglasso": ("TG-LASSO", GRAY), "tmean": ("Tissue mean", LIGHT),
    }
    cohorts = {"ctrp": "GDSC → CTRPv2", "gcsi": "GDSC → gCSI", "gdsc": "CTRPv2 → GDSC"}
    centers = np.arange(3)*7.2
    labels = []
    print("4A median pooled Spearman ρ in order", ", ".join(name for name, _ in models.values()))
    for center, (dataset, title) in zip(centers, cohorts.items()):
        group = summary.loc[dataset].loc[list(models)]
        n = group.n_drugs.iloc[0]
        check((group.n_spearman_defined == n).all(), "Incomplete external cohort")
        labels.append(f"{title}\n(n={n})")
        x = center + np.arange(6)-2.5
        values = group.median_spearman.to_numpy()
        bars = a.bar(x, values, width=.83, color=[color for _, color in models.values()])
        a.bar_label(bars, [f"{v:.3f}".lstrip("0") for v in values], padding=3, fontsize=7.9)
        print(f"   {title} n={n}", " ".join(f"{v:.6f}" for v in values))
        # The tissue-mean reference belongs to a separate BH family.
        for j, method in enumerate(list(models)[1:5], start=1):
            adjusted = q[dataset, "dsen_vs_"+method]
            if adjusted < .05:
                y = values.max()+.043
                a.plot([x[0], x[0], x[j], x[j]], [y-.01, y, y, y-.01], color=INK, lw=.8)
                text = f"{adjusted:.4f}" if adjusted < .001 else f"{adjusted:.3f}"
                stars = "***" if adjusted < .001 else "**" if adjusted < .01 else "*"
                a.text((x[0]+x[j])/2, y+.008, rf"$q={text}$  {stars}", ha="center", fontsize=8.5)
                print(f"   DSEN vs. {models[method][0]} BH q={adjusted:.7f}")
    a.set_xticks(centers, labels, fontsize=9.2)
    a.tick_params(axis="x", length=0, pad=7)
    a.set(xlim=(-3.18, centers[-1]+3.18), ylim=(0, .51), yticks=np.arange(0, .41, .1),
          ylabel=r"Median pooled Spearman $\rho$")
    a.legend(handles=[Patch(facecolor=c, label=n) for n, c in models.values()],
             loc="upper center", ncol=6, handlelength=1.15, columnspacing=1.35)

    perm = read(B / "permutation_summary.csv")
    gene = perm[perm.metric == "gene_jaccard"].set_index(["method", "block"], verify_integrity=True)
    finite = gene.loc["dsen_finite"].drop("Shared")
    order = [BLOOD, "OVARY", "BREAST", "SKIN"]
    check(set(finite.index[finite.p_bh < .05]) == set(order), "Recheck significant finite blocks")
    selected = [("en", "EN"), ("dsen", "Shared"), ("dsen", BLOOD)]
    selected.extend(("dsen_finite", t) for t in order)
    rows = gene.loc[selected]
    names = ["EN (Shared)", "DSEN Primary (Shared)", "DSEN Primary (Blood)"]
    names += [f"DSEN Finite ({TISSUE[t]})" for t in order]
    y = np.arange(len(rows)) + np.array([0, 0, 0, .3, .3, .3, .3])
    b.set(xlim=(-.001, .035), ylim=(6.95, -1.25), xlabel="Mean gene Jaccard index")
    b.set_xticks([0, .01, .02, .03], ["0", "0.01", "0.02", "0.03"])
    b.set_yticks(y, names, fontsize=8.6)
    b.tick_params(axis="y", length=0, pad=6)
    b.spines["left"].set_bounds(-.42, 6.95)
    b.axhline(2.65, lw=.7, color="#CBD4DB")
    b.hlines(y, rows.null_mean, rows.observed_mean, color="#C7D1D8", lw=1.6, zorder=1)
    b.errorbar(rows.null_mean, y, xerr=[rows.null_mean-rows.null_q025, rows.null_q975-rows.null_mean],
               fmt="s", color=NAVY, ms=4.4, lw=1.2, capsize=3, capthick=1.1, zorder=2)
    b.scatter(rows.observed_mean, y, color=ORANGE, s=39, edgecolor="white", lw=.65, zorder=3)
    b.legend(handles=[key(ORANGE, "Observed"), key(NAVY, "Null mean (95% interval)", "s")],
             loc="upper left", bbox_to_anchor=(-.60, 1.0), ncol=2, handlelength=1.05)
    # Defined matched Jaccards / compounds available for each block.
    for x, heading in [(1.15, "Defined"), (1.40, r"BH $q$")]:
        b.text(x, -.88, heading, transform=b.get_yaxis_transform(), va="center", ha="center",
               fontsize=8.4, weight="bold")
    print("4B defined / available, observed, null [2.5%, 97.5%], BH q")
    for yy, name, row in zip(y, names, rows.itertuples()):
        counts = f"{row.n_matched_defined}/{row.n_compounds}"
        for xx, value in [(1.15, counts), (1.40, f"{row.p_bh:.4f}")]:
            b.text(xx, yy, value, transform=b.get_yaxis_transform(), va="center", ha="center",
                   fontsize=8.6)
        print(f"   {name} {counts}  {row.observed_mean:.6f}  {row.null_mean:.6f} "
              f"[{row.null_q025:.6f}, {row.null_q975:.6f}]  {row.p_bh:.6f}")
    save(fig, "fig4_external_validation")


# AUDIT_E13_STAGE_A.md §4, "Legacy E8 selections" at 50% stability.
# The E13 exports do not include historical counts. Keep the audited counts
# here to avoid reading any non-E13 data or parsing Markdown at run time.
E8_OCCURRENCES = {
    "BREAST": 245, "CENTRAL_NERVOUS_SYSTEM": 137, BLOOD: 2750, "LARGE_INTESTINE": 188,
    "LUNG": 974, "OVARY": 77, "PANCREAS": 64, "SKIN": 124,
}


def sparsity(features):
    fig = plt.figure(figsize=(10.5, 4.2), dpi=300)
    a = panel(fig, "A", "Stable Shared Features (n=224)", .14, .29,
              (.72, 4.65, .54, 3.61), "both")
    b = panel(fig, "B", "Tissue Selection at ≥50% Stability", 4.99, .29,
              (6.11, 10.33, .54, 3.61))
    active = features[features.use_dsen]
    fallback = features[~features.use_dsen]
    check((fallback.en_stable_features == fallback.dsen_shared_stable_features).all(),
          "EN fallback differs from EN")
    a.plot([0, 135], [0, 135], **REF)
    for group, col in [(fallback, LIGHT), (active, ORANGE)]:
        a.scatter(group.en_stable_features, group.dsen_shared_stable_features, s=23,
                  color=col, alpha=.72, lw=.45, edgecolor="white", zorder=2)
    a.set(xlim=(-4, 136), ylim=(-5, 137), xticks=range(0, 131, 20), yticks=range(0, 131, 20),
          xlabel="Stable EN features", ylabel="Stable DSEN shared features")
    a.legend(handles=[key(ORANGE, f"Active DSEN (n={len(active)})"),
                      key(LIGHT, f"EN fallback (n={len(fallback)})")],
             loc="upper left", handlelength=1.0)
    n, s = len(active), (active.dsen_shared_stable_features < active.en_stable_features).sum()
    sparse = f"{s}/{n} ({100*s/n:.1f}%) strictly sparser"
    medians = (f"Active medians   EN {active.en_stable_features.median():.1f}"
               f"  ·  DSEN {active.dsen_shared_stable_features.median():.1f}")
    note(a, .035, .80, sparse + "\n" + medians)
    print(f"S1A {len(features)} drugs, {len(fallback)} fallbacks, {sparse}, {medians}")

    balance = read(A / "tables/tissue_selection_balance.csv")
    # Weight the two groups by their eligible profile counts, including zeros.
    totals = (balance.mean_stable * balance.n_drugs).groupby(balance.tissue).sum()
    check(np.allclose(totals, totals.round(), rtol=0, atol=1e-9), "Noninteger occurrence counts")
    counts = totals.round().astype(int).sort_values(ascending=False)
    legacy = pd.Series(E8_OCCURRENCES).loc[counts.index]
    check(counts.sum() == 1890 and legacy.sum() == 4559, "Unexpected stable occurrence totals")
    primary = 100*counts/counts.sum()
    old = 100*legacy/legacy.sum()
    y = np.arange(8)
    for offset, shares, col, label in [(-.19, old, GRAY, "Legacy penalty"),
                                       (.19, primary, ORANGE, "Revised DSEN")]:
        bars = b.barh(y+offset, shares, height=.32, color=col, label=label)
        b.bar_label(bars, [f"{v:.1f}" for v in shares], padding=3, fontsize=8.0)
    b.set_yticks(y, [TISSUE[t] for t in counts.index])
    b.tick_params(axis="y", length=0, pad=6)
    b.set(xlim=(0, 68), ylim=(7.52, -.55), xticks=np.arange(0, 61, 10),
          xlabel="Share of stable tissue-feature occurrences (%)")
    b.legend(loc="center left", bbox_to_anchor=(.49, .56), handlelength=1.35)
    concentration = " → ".join(f"{v.loc[[BLOOD, 'LUNG']].sum():.1f}%" for v in (old, primary))
    note(b, .515, .425, "Lung + Blood\n" + concentration, weight="bold")
    print("S1B E8 → E13", ", ".join(f"{TISSUE[t]} {old[t]:.2f}→{primary[t]:.2f}%"
                                    for t in primary.index), "Lung + Blood", concentration)
    save(fig, "figS1_feature_sparsity")


def generalization():
    fig = plt.figure(figsize=(11, 4.3), dpi=300)
    a = panel(fig, "A", "Leave-Tissue-Out Prediction (1,643 Holdouts)", .14, .29,
              (1.13, 5.48, .55, 3.68))
    b = panel(fig, "B", "Tissue-Deviation Variance", 5.87, .29,
              (6.57, 10.83, .55, 3.68), "y")
    lto = read(C / "lto_summary.csv")
    holdouts = lto[(lto.arm == "dsen") & (lto.level == "holdout")].set_index("group")
    tissues = holdouts.loc[list(TISSUE)]
    check(tissues.n_holdouts.sum() == holdouts.loc["all_1643", "n_holdouts"] == 1643,
          "Unexpected holdout denominator")
    a.set(xlim=(-2.08, 2.47), xticks=[-2, -1, 0, 1, 2])
    print("S2A", gain_bars(a, tissues.mean_gain_pct))
    matched = holdouts.loc["e5_1622"]
    old, current = matched.legacy_e5_rate, matched.empty_shared_rate
    change = f"{old:.1%} → {current:.1%}  ({old/current:.1f}×)"
    description = f"Empty shared block\nLegacy → revised\n{change}"
    note(a, .036, .95, description,
         bbox=dict(boxstyle="round,pad=.55", facecolor="white", edgecolor="#CBD4DB", lw=.8))
    print("    ", description.replace("\n", "  "))

    levels = read(A / "e4_primary/level_shift_per_drug.csv")
    groups = []
    for scope in ("all_mean_coefficients", "stable_0.5"):
        data = levels[(levels.scope == scope) & (levels.total_ss > 0)]
        check(np.allclose(data.between_ss/data.total_ss, data.between_fraction) and
              np.allclose(data.between_ss + data.within_ss, data.total_ss),
              f"Unexpected unscaled decomposition for {scope}")
        groups.append(data.between_fraction*100)
    check(list(map(len, groups)) == [69, 60], "Unexpected nonzero-variance denominators")
    box_strip(b, groups, [BLUE, ORANGE], seed=31)
    b.set(ylim=(-3, 103), yticks=np.arange(0, 101, 20),
          ylabel=r"Between-tissue variance fraction $F_{\mathrm{between}}$ (%)")
    names = ["All coefficients", "Stable ≥50%"]
    b.set_xticks([0, 1], [f"{name} (n={len(g)})" for name, g in zip(names, groups)], fontsize=9.2)
    for i, (name, group) in enumerate(zip(names, groups)):
        med = group.median()
        b.text(i, 94, f"Median between {med:.1f}%\nMedian within {100-med:.1f}%",
               weight="bold", ha="center", va="center", linespacing=1.45, fontsize=8.6)
        print(f"S2B {name} n={len(group)}, median between {med:.3f}%, within {100-med:.3f}%")
    save(fig, "figS2_lto_and_levelshift")


def main():
    mpl.rcdefaults()
    mpl.rcParams.update(STYLE)
    OUT.mkdir(parents=True, exist_ok=True)
    per_drug = read(MAIN / "e13_per_drug.csv")
    hp = read(A / "final_tuning/final_hparams_cc.csv")
    features = read(A / "tables/feature_stability_summary.csv")
    active = hp.set_index("drug", verify_integrity=True).use_dsen.sort_index()
    check(active.equals(features.set_index("drug").use_dsen.sort_index()) and active.sum() == 72,
          "Inconsistent active drug populations")
    overview(per_drug, hp)
    characterization(features)
    case_studies(per_drug, hp)
    external_validation()
    sparsity(features)
    generalization()
    print(f"Verified 6 vector PDFs and 6 300-dpi PNGs in {OUT}")


if __name__ == "__main__":
    main()

