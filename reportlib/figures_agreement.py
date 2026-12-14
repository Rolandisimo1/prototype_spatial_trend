"""Stream-agreement figures: the theta1 forest plot and the three-check matrix.

Both were built as session code and so went stale when species landed. They are
module functions here, reading the posteriors directly, so adding a species is a
re-run rather than an edit.

theta1 has TWO thresholds, not one. Zero is the no-correspondence value: the
expected iNaturalist count becomes constant across cells, so records carry no
spatial information about abundance. One is proportionality. The healthy state
is strictly between them, and the verdict is read off the INTERVAL, never the
mean -- a mean in the healthy band whose interval spans a threshold is
uninformative, not healthy.
"""
import glob
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PAL = dict(soil="#1F1714", wet="#5E5048", dust="#95847A", birch="#C8BCB2",
           green="#649158", red="#8D4652", yellow="#B2A14A", rust="#936743")


def _pct(b, sd):
    return 100 * (np.exp(b / sd) - 1)


def camonly_trends(search_root):
    """Camera-only control fits, newest pull winning on duplicate species."""
    rows = []
    for f in sorted(glob.glob(f"{search_root}/**/*camonly_posterior_win5.csv",
                              recursive=True)):
        base = os.path.basename(f).replace("_camonly_posterior_win5.csv", "")
        sp = base.split("_v2u")[0]
        d = os.path.dirname(f)
        ysf = glob.glob(os.path.join(d, f"year_scaling_{base}*camonly.csv"))
        if not ysf:
            continue
        po = pd.read_csv(f)
        sd = float(pd.read_csv(ysf[0]).query("coefficient == 'year_beta'")["year_sd"].iloc[0])
        r = po[po.param.astype(str).str.fullmatch("year_beta")]
        if not len(r):
            continue
        r = r.iloc[0]
        rows.append({"species": sp.replace("_", " ").capitalize(),
                     "camonly_pct": _pct(float(r["mean"]), sd),
                     "camonly_lo": _pct(float(r["q2.5"]), sd),
                     "camonly_hi": _pct(float(r["q97.5"]), sd)})
    return pd.DataFrame(rows).drop_duplicates("species", keep="last")


def criteria_table(fleet, agreement, camonly):
    """The three checks, per species, plus how far iNaturalist moved the estimate."""
    m = fleet.merge(agreement, on="species", how="left", suffixes=("", "_ag"))
    m = m.merge(camonly, on="species", how="left")
    m["joint_resolved"] = m.direction.isin(["increase", "decline"])
    m["camonly_resolved"] = (m.camonly_lo > 0) | (m.camonly_hi < 0)
    m["camonly_direction"] = np.where(
        m.camonly_lo > 0, "increase",
        np.where(m.camonly_hi < 0, "decline", "not resolved"))
    m["c1_theta1"] = np.where(
        ~m.theta1_usable.astype(bool), "not estimable",
        np.where(m.ci_includes_0.astype(bool), "no correspondence",
                 np.where(m.theta1_ci_reaches_1.astype(bool), "reaches proportional",
                          "partial, healthy")))
    # Both-unresolved is AGREEMENT on no trend, not a failure to confirm: the
    # camera-only fit says the same thing the joint fit says.
    m["c2_direction_agrees"] = np.where(
        m.joint_resolved & (m.camonly_direction == m.direction), "confirms",
        np.where(m.joint_resolved & (m.camonly_direction == "not resolved"),
                 "cannot confirm",
                 np.where(m.joint_resolved, "contradicts", "agree: no trend")))
    m["c2_pass"] = m.c2_direction_agrees.isin(["confirms", "agree: no trend"])
    m["c3_joint_inside_camonly_ci"] = ((m.trend_pct_yr >= m.camonly_lo)
                                       & (m.trend_pct_yr <= m.camonly_hi))
    m["displacement_pp_yr"] = m.trend_pct_yr - m.camonly_pct
    m["criteria_passed"] = [
        f"{int((r.c1_theta1 == 'partial, healthy') + bool(r.c2_pass) + bool(r.c3_joint_inside_camonly_ci))} of 3"
        for r in m.itertuples()]
    return m


def fig_theta1_forest(agreement, out="fig_stream_agreement_win5.png"):
    """Forest plot of theta1 with both thresholds marked."""
    d = agreement.sort_values("theta1").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(12.4, 0.46 * len(d) + 2.6))
    y = np.arange(len(d))[::-1]
    ax.axvspan(0, 1, color="#f0f3ef", zorder=0)
    ax.axvline(0, color=PAL["red"], lw=2.4, ls="--", zorder=1)
    ax.axvline(1, color=PAL["rust"], lw=2.4, ls="--", zorder=1)
    for yi, r in zip(y, d.itertuples()):
        usable = bool(r.theta1_usable)
        c = (PAL["green"] if (usable and not r.ci_includes_0
                              and not r.theta1_ci_reaches_1)
             else PAL["red"] if r.ci_includes_0
             else PAL["rust"] if r.theta1_ci_reaches_1 else PAL["dust"])
        ax.plot([r.theta1_lo, r.theta1_hi], [yi, yi], color=c, lw=5.0,
                solid_capstyle="round", alpha=1.0 if usable else 0.32, zorder=3)
        ax.plot(r.theta1, yi, "o", color=c, ms=12,
                markerfacecolor=c if usable else "white", zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([r.species + ("" if r.theta1_usable else "  (chains unsettled)")
                        for r in d.itertuples()], fontsize=16)
    for i, r in enumerate(d.itertuples()):
        if not r.theta1_usable:
            ax.get_yticklabels()[i].set_color(PAL["dust"])
    ax.tick_params(labelsize=15)
    ax.set_xlabel("theta1, the exponent linking iNaturalist records to abundance",
                  fontsize=18)
    ax.set_title("Do the two data streams agree, species by species?",
                 fontsize=23, loc="left", pad=20)
    lo = min(-0.85, float(d.theta1_lo.min()) - 0.1)
    hi = max(2.05, float(d.theta1_hi.max()) + 0.1)
    ax.set_xlim(lo, hi)
    ax.set_ylim(-1.6, len(d) - 0.4)
    ax.text(0, -1.5, "records say nothing\nabout where animals are", color=PAL["red"],
            fontsize=14, ha="center", va="bottom", linespacing=1.35)
    ax.text(1, -1.5, "records track\nabundance exactly", color=PAL["rust"],
            fontsize=14, ha="center", va="bottom", linespacing=1.35)
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight", dpi=170)
    plt.close(fig)
    return out


def fig_criteria_matrix(crit, out="fig_stream_agreement_criteria.png"):
    """The three checks as a matrix, with the displacement alongside."""
    Mx = crit.sort_values(["criteria_passed", "displacement_pp_yr"],
                          ascending=[False, True]).reset_index(drop=True)
    C1 = {"partial, healthy": PAL["green"], "reaches proportional": PAL["rust"],
          "no correspondence": PAL["red"], "not estimable": PAL["dust"]}
    C2 = {"confirms": PAL["green"], "agree: no trend": PAL["green"],
          "cannot confirm": PAL["yellow"], "contradicts": PAL["red"]}
    L1 = {"partial, healthy": "yes", "reaches proportional": "at the limit",
          "no correspondence": "no", "not estimable": "not estimable"}
    L2 = {"confirms": "confirms direction", "agree: no trend": "agree: no trend",
          "cannot confirm": "cannot confirm", "contradicts": "contradicts"}
    fig, (ax, axd) = plt.subplots(1, 2, figsize=(16.4, 0.52 * len(Mx) + 3.2),
                                  width_ratios=[1.58, 1])
    y = np.arange(len(Mx))[::-1]
    for i, r in enumerate(Mx.itertuples()):
        yi = y[i]
        cols = [C1[r.c1_theta1], C2[r.c2_direction_agrees],
                PAL["green"] if r.c3_joint_inside_camonly_ci else PAL["red"]]
        for j, c in enumerate(cols):
            ax.add_patch(plt.Rectangle((j - 0.42, yi - 0.38), 0.84, 0.76,
                                       facecolor=c, edgecolor="white", lw=2))
        ax.text(0, yi, L1[r.c1_theta1], ha="center", va="center", fontsize=11,
                color="white")
        ax.text(1, yi, L2[r.c2_direction_agrees], ha="center", va="center",
                fontsize=10, color="white")
        ax.text(2, yi, "inside" if r.c3_joint_inside_camonly_ci else "outside",
                ha="center", va="center", fontsize=11, color="white")
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["1. theta1 says\nthe streams match",
                        "2. cameras alone give\nthe same verdict",
                        "3. cameras alone\nsupport the number"], fontsize=14)
    ax.xaxis.set_ticks_position("top")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.species}   ({r.criteria_passed})"
                        for r in Mx.itertuples()], fontsize=14)
    ax.set_xlim(-0.6, 2.6)
    ax.set_ylim(-0.7, len(Mx) - 0.3)
    for sp_ in ("top", "right", "bottom", "left"):
        ax.spines[sp_].set_visible(False)
    ax.tick_params(length=0)

    axd.axvline(0, color=PAL["dust"], lw=1.4)
    for i, r in enumerate(Mx.itertuples()):
        c = (PAL["red"] if not r.c3_joint_inside_camonly_ci
             else PAL["yellow"] if abs(r.displacement_pp_yr) > 3 else PAL["green"])
        axd.barh(y[i], r.displacement_pp_yr, color=c, height=0.62)
    axd.set_yticks(y)
    axd.set_yticklabels([])
    axd.tick_params(labelsize=13)
    axd.set_xlabel("joint minus camera-only (percentage points per year)", fontsize=14)
    axd.set_ylim(-0.7, len(Mx) - 0.3)
    fig.text(0.02, 1.005, "Three independent checks on whether the streams agree",
             fontsize=22, ha="left", va="bottom")
    fig.text(0.665, 0.955, "How far adding iNaturalist\nmoved the estimate",
             fontsize=15, ha="left", va="bottom", color=PAL["wet"], linespacing=1.3)
    fig.tight_layout(rect=[0, 0, 1, 0.945])
    fig.savefig(out, bbox_inches="tight", dpi=170)
    plt.close(fig)
    return out
