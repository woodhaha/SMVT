"""SLC5A6 spatial localisation in two additional cancers, from data already on disk.

Why this exists: the manuscript's tumour-intrinsic claim currently rests on ONE
colorectal single-cell atlas (GSE178341), and the Limitations section says so. This
adds spatial, whole-transcriptome evidence in liver (LIHC, with tumour AND matched
control sections) and pancreatic (PDAC, 5 tumours) using the Visium data already
downloaded for a different project - no new downloads, since GEO series access is
presently blocked from this host (blanket 403 "Access forbidden").

Method, per sample:
  1. CPM-normalise the spot x gene matrix (Visium Human Transcriptome Probe Set).
  2. Classify spots by marker dominance: epithelial (EPCAM/KRT8/KRT18/KRT19),
     stromal (COL1A1/COL1A2/PDGFRB), endothelial (PECAM1). A spot is assigned only
     when one compartment's mean z-score beats the others by MARGIN; ambiguous spots
     are reported, not silently dropped into either class.
  3. SLC5A6 prevalence = % spots with UMI > 0, plus mean CPM, overall and by class,
     with tumour vs control contrast for LIHC.

Outputs: outputs/spatial_slc5a6_summary.csv + console table. No figure here; the
figure step reads this CSV so the numbers in the plot are the numbers computed here.
"""
import os
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import load_npz, issparse
import h5py

SPATIAL = r"D:\Researching\ImmunoTargets\data\spatial"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
GENE = "SLC5A6"
EPITHELIAL = ["EPCAM", "KRT8", "KRT18", "KRT19"]
STROMAL = ["COL1A1", "COL1A2", "PDGFRB"]
ENDOTHEL = ["PECAM1"]
MARGIN = 0.5          # z-score lead required to call a spot a compartment
os.makedirs(OUT, exist_ok=True)

SAMPLES = [
    ("LIHC", "Tumor1", "tumour"), ("LIHC", "Tumor2", "tumour"),
    ("LIHC", "Control1", "control"), ("LIHC", "Control2", "control"),
    ("PDAC", "GSM8443449_PDAC-p1", "tumour"), ("PDAC", "GSM8443450_PDAC-p2", "tumour"),
    ("PDAC", "GSM8443451_PDAC-p3", "tumour"), ("PDAC", "GSM8443452_PDAC-p4", "tumour"),
    ("PDAC", "GSM8443453_PDAC-p5", "tumour"),
]


def load_matrix(project, sample):
    """Return (features, barcodes, sparse spots x genes matrix) for either layout."""
    if project == "PDAC":
        h5 = os.path.join(SPATIAL, "paad", f"{sample}_filtered_feature_bc_matrix.h5")
        if not os.path.exists(h5):
            return None
        with h5py.File(h5, "r") as f:
            grp = f["matrix"] if "matrix" in f else f["filtered_feature_bc_matrix"]
            data = grp["data"][:]
            indices = grp["indices"][:]
            indptr = grp["indptr"][:]
            # the stored shape is authoritative: these files are CSC over barcodes
            # (indptr length = n_barcodes + 1) with genes as the other axis, so
            # inferring (len(names), len(bc)) from the arrays raises
            # "index pointer size 4988 should be 17944".
            shape = tuple(int(x) for x in grp["shape"][:])
            names = [x.decode() if isinstance(x, bytes) else str(x)
                     for x in grp["features/name"][:]]
            types = [x.decode() if isinstance(x, bytes) else str(x)
                     for x in grp["features/feature_type"][:]] if "features/feature_type" in grp else [""] * len(names)
            bc = [x.decode() if isinstance(x, bytes) else str(x) for x in grp["barcodes"][:]]
        from scipy.sparse import csc_matrix
        genes = np.array(names)
        keep = np.array([t == "Gene Expression" for t in types]) if types[0] else np.ones(len(names), bool)
        m = csc_matrix((data, indices, indptr), shape=shape).T.tocsr()   # entities x genes
        return genes, bc, m[:, keep] if keep.all() else m[:, keep]
    base = os.path.join(SPATIAL, "lihc", sample)
    d = os.path.join(base, "filtered_feature_bc_matrix")
    if not os.path.isdir(d):
        # two of the four LIHC sections unzip one level deeper (Tumor1/Tumor1/...)
        hits = [r for r, dirs, _ in os.walk(base) if "filtered_feature_bc_matrix" in dirs]
        if not hits:
            return None
        d = os.path.join(hits[0], "filtered_feature_bc_matrix")
    bc = pd.read_csv(os.path.join(d, "barcodes.tsv.gz"), header=None)[0].astype(str).tolist()
    feat = pd.read_csv(os.path.join(d, "features.tsv.gz"), sep="\t", header=None)
    # column order is Ensembl / gene symbol / feature type; taking column 2 would
    # rename every gene to "Gene Expression" and make SLC5A6 look absent from the panel
    names = feat[1].astype(str).tolist()
    mm = mmread(os.path.join(d, "matrix.mtx.gz")).tocsr().T.tocsr()
    return np.array(names), bc, mm


def cpm(mat):
    # sparse division can return COO, which is not subscriptable; normalise the
    # format so column indexing below works regardless of scipy version.
    tot = np.asarray(mat.sum(axis=0)).ravel()
    tot[tot == 0] = 1.0
    return (mat / tot * 1e4).tocsr()


def analyse(project, sample, kind):
    got = load_matrix(project, sample)
    if got is None:
        return None, f"{project}/{sample}: files not found"
    names, bc, mat = got
    idx = {g: np.where(names == g)[0] for g in [GENE] + EPITHELIAL + STROMAL + ENDOTHEL}
    missing = [g for g, i in idx.items() if len(i) == 0]
    gene_i = idx[GENE][0] if len(idx[GENE]) else None
    if gene_i is None:
        return None, f"{project}/{sample}: {GENE} absent from panel"

    C = cpm(mat.tocsr() if not issparse(mat) else mat)
    counts = np.asarray(mat[:, gene_i].todense()).ravel() if issparse(mat) else np.asarray(mat[:, gene_i]).ravel()
    c_gene = np.asarray(C[:, gene_i].todense()).ravel()

    def z(genes):
        cols = np.concatenate([idx[g] for g in genes if len(idx[g])])
        v = np.asarray(C[:, cols].todense()) if issparse(C) else np.asarray(C[:, cols])
        v = np.log1p(v.mean(axis=1))
        return (v - v.mean()) / (v.std() + 1e-9)

    epi, stro, endo = z(EPITHELIAL), z(STROMAL), z(ENDOTHEL)
    lead_epi = epi - np.maximum(stro, endo)
    lead_stro = stro - np.maximum(epi, endo)
    cls = np.where(lead_epi > MARGIN, "epithelial",
          np.where(lead_stro > MARGIN, "stromal", "ambiguous"))

    rows = []
    for group in ("all", "epithelial", "stromal", "ambiguous"):
        sel = np.ones(len(bc), bool) if group == "all" else cls == group
        n = int(sel.sum())
        if n == 0:
            continue
        rows.append({"project": project, "sample": sample, "section_type": kind,
                     "compartment": group, "n_spots": n,
                     "pct_spots_SLC5A6_pos": round(100 * float((counts[sel] > 0).mean()), 2),
                     "mean_CPM": round(float(c_gene[sel].mean()), 3),
                     "median_CPM": round(float(np.median(c_gene[sel])), 3)})
    meta = {"project": project, "sample": sample, "n_total_spots": len(bc),
            "pct_epithelial": round(100 * float((cls == "epithelial").mean()), 1),
            "pct_stromal": round(100 * float((cls == "stromal").mean()), 1),
            "pct_ambiguous": round(100 * float((cls == "ambiguous").mean()), 1),
            "panel_missing_genes": ",".join(missing) or "none"}
    return rows, meta


def main():
    all_rows, metas, skipped = [], [], []
    for project, sample, kind in SAMPLES:
        rows, meta = analyse(project, sample, kind)
        if rows is None:
            skipped.append(meta)
            continue
        all_rows += rows
        metas.append(meta)
    if not all_rows:
        raise SystemExit("FATAL: no spatial sample could be read. Nothing to report.")
    df = pd.DataFrame(all_rows)
    df.to_csv(os.path.join(OUT, "spatial_slc5a6_summary.csv"), index=False)
    pd.DataFrame(metas).to_csv(os.path.join(OUT, "spatial_slc5a6_spot_classes.csv"), index=False)

    print("=== spot-class composition per section ===")
    print(pd.DataFrame(metas).to_string(index=False))
    print("\n=== SLC5A6 prevalence by section and compartment ===")
    piv = df.pivot_table(index=["project", "sample", "section_type"],
                         columns="compartment", values="pct_spots_SLC5A6_pos")
    print(piv.round(2).to_string())
    print("\n=== LIHC tumour vs control (epithelial spots) ===")
    l = df[(df.project == "LIHC") & (df.compartment == "epithelial")]
    print(l[["sample", "section_type", "n_spots", "pct_spots_SLC5A6_pos", "mean_CPM"]].to_string(index=False))
    print("\n=== PDAC (tumour only, no normal in this set) ===")
    p = df[(df.project == "PDAC") & (df.compartment == "epithelial")]
    print(p[["sample", "n_spots", "pct_spots_SLC5A6_pos", "mean_CPM"]].to_string(index=False))
    if skipped:
        print("\nSKIPPED (not silently ignored):")
        for s in skipped:
            print("   ", s)
    print(f"\nwrote {os.path.join(OUT, 'spatial_slc5a6_summary.csv')} rows={len(df)}")


if __name__ == "__main__":
    main()
