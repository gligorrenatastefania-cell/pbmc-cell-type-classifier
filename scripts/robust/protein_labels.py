"""Cell identity from surface proteins only (CITE-seq). No RNA value and no classifier output is used.

Every marker is split into background and signal with a two-part Gaussian mixture, separately in each
capture library, on centred log ratios. A cell counts as positive above 90% and negative below 10%
posterior probability; anything between is "not sure". The rules in `label` then name a cell only if
all the markers it needs are clear and those of the other lineages are absent.
"""
import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

# Accepted names of each antibody, after `clean`. The first one present is used.
NAMES = {
    "CD3": ["CD3", "CD3-1", "CD3-2"], "CD4": ["CD4", "CD4-1", "CD4-2"], "CD8": ["CD8", "CD8A"],
    "CD19": ["CD19"], "CD20": ["CD20"], "CD56": ["CD56", "CD56-2", "CD56-1"], "CD16": ["CD16"],
    "CD14": ["CD14"], "CD33": ["CD33"], "CD64": ["CD64"], "CD36": ["CD36"], "CD11B": ["CD11B", "CD11B-1"],
    "CD11C": ["CD11C", "ITGAX"], "CD123": ["CD123", "CD123-IL-3R"], "CD303": ["CD303"], "CD304": ["CD304"],
    "CD1C": ["CD1C"], "HLADR": ["HLA-DR", "HLA-DR_DP_DQ", "MHCII(HLA-DR)"], "CD45RA": ["CD45RA", "CD45RA-BIO"],
    "CD62L": ["CD62L"], "CD335": ["CD335", "NCR1"], "CD41": ["CD41", "ITGA2B"], "CD235": ["CD235AB", "CD235A"],
}
MIN_PROTEIN = 100     # counts of all antibodies together
MIN_LIBRARY = 200     # smaller libraries of a cohort are pooled


def clean(name):
    name = name.upper().split("|")[0].strip()
    for start in ("ADT-", "AB_", "ADT_"):
        name = name.removeprefix(start)
    return name


def find_markers(names):
    cleaned = [clean(n) for n in names]
    return {m: cleaned.index(next(o for o in options if o in cleaned))
            for m, options in NAMES.items() if any(o in cleaned for o in options)}


def posterior(x):
    """Probability that each value belongs to the upper of two Gaussians, their distance and the upper share."""
    x = x.reshape(-1, 1)
    # several starting points, because the positive cells can be 2% or 80% of a library; best likelihood wins
    fits = [GaussianMixture(2, covariance_type="tied", means_init=np.percentile(x, q).reshape(-1, 1), random_state=0).fit(x)
            for q in ([5, 60], [25, 99.5], [50, 99.5], [10, 90])]
    g = max(fits, key=lambda f: f.lower_bound_)
    lo, hi = np.argsort(g.means_.ravel())
    sd = np.sqrt(np.broadcast_to(g.covariances_.ravel(), 2))
    gap = (g.means_[hi, 0] - g.means_[lo, 0]) / (0.5 * (sd[lo] + sd[hi]))
    p = g.predict_proba(x)[:, hi]
    p[x.ravel() <= g.means_[lo, 0]] = 0
    p[x.ravel() >= g.means_[hi, 0]] = 1
    return p, float(gap), float(g.weights_[hi])


def marker_calls(counts, names, library):
    counts = np.asarray(counts, float)
    total = counts.sum(1)
    use = total >= MIN_PROTEIN
    logs = np.log1p(counts)
    clr = logs - logs.mean(1, keepdims=True)
    library = pd.Series(np.asarray(library, str))
    size = library[use].value_counts()
    library = library.where(library.map(size).fillna(0) >= MIN_LIBRARY, "small libraries")
    out = pd.DataFrame(np.nan, index=range(len(counts)), columns=list(find_markers(names)))
    report = []
    for lib in pd.unique(library[use]):
        k = np.flatnonzero(use & (library == lib).to_numpy())
        for m, j in find_markers(names).items():
            if len(k) < 50 or (counts[k, j] > 0).mean() < 0.01:
                continue
            p, gap, share = posterior(clr[k, j])
            out.loc[k, m] = p
            report.append((lib, m, gap, share))
    return out, pd.DataFrame(report, columns=["library", "marker", "gap", "share"])


MIN_GAP = 2.4         # distance between the two Gaussians, in standard deviations, for a marker to be used
MYELOID = ["CD33", "CD64", "CD11B", "CD14"]
CD4, CD8, B, MONO, MONO16, NK, DC = TYPES = [
    "CD4+ T cell", "CD8+ T cell", "B cell", "CD14+ monocyte", "CD16+ monocyte", "Natural killer cell", "Dendritic cell"]


def label(counts, names, library):
    """Protein name of each cell, or None; the per-library marker report; the markers that were used."""
    p, report = marker_calls(counts, names, library)
    out, usable = apply_rules(p, report)
    return out, report, usable


def apply_rules(p, report):
    good = report[report.gap >= MIN_GAP]
    # a marker is used in a data set if it separates in at least half of its libraries
    share = good.groupby("marker").library.nunique() / report.groupby("marker").library.nunique()
    usable = set(share[share >= 0.5].index)
    yes = {m: (p[m] > 0.9).to_numpy() for m in usable}
    no = {m: (p[m] < 0.1).to_numpy() for m in usable}
    n = len(p)
    measured = p.notna().any(axis=1).to_numpy()

    def absent(*markers):
        """Not positive; a marker that cannot be read is skipped."""
        return np.logical_and.reduce([measured] + [~yes[m] for m in markers if m in usable])

    def has(*markers):
        """All clearly positive; impossible if one cannot be read."""
        return np.logical_and.reduce([measured] + [yes.get(m, np.zeros(n, bool)) for m in markers])

    def clear(m):
        return no.get(m, np.zeros(n, bool))

    seen = [m for m in MYELOID if m in usable]
    myeloid = np.mean([yes[m] for m in seen], axis=0) if seen else np.zeros(n)
    low, high = (myeloid < 0.5) & measured, (myeloid > 0.5) & measured
    pdc_marker = has("CD123") & (has("CD303") | has("CD304"))
    # natural killer cells also carry CD16 and CD11c, so a CD16 monocyte needs one more myeloid sign
    supported = np.logical_or.reduce([np.zeros(n, bool)] + [yes[m] for m in MYELOID + ["HLADR"] if m in usable])
    rules = {
        CD4: has("CD3", "CD4") & clear("CD8") & absent("CD19") & low,
        CD8: has("CD3", "CD8") & clear("CD4") & absent("CD19") & low,
        B: has("CD19") & clear("CD3") & absent("CD56") & low,
        NK: has("CD56") & clear("CD3") & absent("CD19", "CD4", "CD123") & low,
        MONO: high & (has("CD14") if "CD14" in usable else measured) & clear("CD3") & absent("CD19", "CD56", "CD16", "CD1C"),
        MONO16: has("CD16", "CD11C") & supported & clear("CD3") & absent("CD19", "CD56", "CD1C"),
        DC: clear("CD3") & absent("CD19", "CD56", "CD16", "CD14") & low & (pdc_marker | has("CD1C", "CD11C", "HLADR")),
    }
    hits = np.sum(list(rules.values()), axis=0)
    out = np.full(n, None, dtype=object)
    for t, k in rules.items():
        out[k & (hits == 1)] = t
    return out, sorted(usable)
