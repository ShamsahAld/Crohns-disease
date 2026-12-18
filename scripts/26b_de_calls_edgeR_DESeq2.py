"""26b_de_calls_edgeR_DESeq2.py - roadmap step 9: Gene calls from edgeR + DESeq2 (replaces the edgeR + MrVI rule of 26_de_calls.py).
CALLED in a unit when: edgeR QL FDR < 0.05 and |log2FC| >= 0.25; DESeq2 padj < 0.05 with the same sign; not guarded (Ig, epithelial-dominant,
mito, ribo, haemoglobin, sex genes); not ambient-risk (lineage expression < 20% of the highest other immune lineage, which has >= 5 CPM).
Ambient-risk is computed exactly as in 26_de_calls.py: CPM of the summed raw counts of each lineage (pseudobulk_counts.npz from 24b).
ROBUST = called + logCPM >= 1 + limma-voom patient-aware FDR < 0.05 and edgeR therapy/age-adjusted FDR < 0.05, same sign.
MrVI: for genes called in the earlier edgeR+MrVI analysis, 'mrvi_confirmed' = True (MrVI was the agreement filter there)."""
import re, sys, numpy as np, pandas as pd
# Run inside the folder of the DE run (contains pbde/, pseudobulk_counts.npz, pseudobulk_units.csv). Copy in result_tables/02_immune_input/epithelial_dominant_genes.csv and result_tables/06_expression/previous_edgeR_MrVI/de_called_genes.csv (renamed de_called_genes_edgeR_MrVI_old.csv).
D = "pbde"; OUT = sys.argv[1] if len(sys.argv) > 1 else "."
er = pd.read_csv(f"{D}/pseudobulk_de_results.csv"); ds = pd.read_csv(f"{D}/pseudobulk_deseq2_results.csv")
de = er.merge(ds[["unit", "gene", "baseMean", "log2FC", "log2FC_shrunk", "stat", "padj"]].rename(columns={"log2FC": "log2FC_deseq2", "stat": "stat_deseq2", "padj": "padj_deseq2"}), on=["unit", "gene"], how="left")
epi = set(pd.read_csv("epithelial_dominant_genes.csv").iloc[:, 0].astype(str))
IEG = set("FOS FOSB JUN JUNB JUND EGR1 EGR2 EGR3 ATF3 IER2 IER3 IER5 DUSP1 DUSP2 DUSP5 DUSP6 NR4A1 NR4A2 NR4A3 HSPA1A HSPA1B HSPA6 HSPB1 HSPH1 DNAJB1 ZFP36 ZFP36L1 ZFP36L2 KLF2 KLF4 KLF6 BTG1 BTG2 SOCS3 CEBPB CEBPD PPP1R15A GADD45B MAFF MCL1 CXCL1 CXCL2 CXCL3 CCL3 CCL4 CCL3L1 CCL4L2".split())
SEX = set("XIST TSIX UTY DDX3Y KDM5D EIF1AY RPS4Y1 ZFY USP9Y".split())
def guard(g):
    if g.startswith("MT-"): return "mito"
    if g.startswith("MTRNR2L"): return "mito-like"
    if re.match(r"^(RPS|RPL|MRPS|MRPL)\d", g) or g in ("RPLP0", "RPLP1", "RPLP2", "RPSA"): return "ribo"
    if re.match(r"^HB[ABDEGMQZ]", g): return "hemoglobin"
    if re.match(r"^IG[HKL]", g) or g == "JCHAIN": return "Ig"
    if g in SEX: return "sex"
    if g in epi: return "epithelial-dominant"
    if re.match(r"^TR[ABGD][VJC]", g): return "TCR"
    if g in IEG: return "IEG/stress"
    return ""
de["guard_class"] = de.gene.map(guard)
de["guarded"] = de.guard_class.isin({"Ig", "epithelial-dominant", "mito", "mito-like", "ribo", "hemoglobin", "sex"})
LN = ["T_NK", "plasma", "B", "myeloid", "mast"]
pz = np.load("pseudobulk_counts.npz"); genes = pz["genes"].astype(str); cpm = {}
for L in LN: S = pz["U::lineage:" + L].sum(0).astype(float); cpm[L] = S / S.sum() * 1e6
cpm = pd.DataFrame(cpm, index=genes)
units = pd.read_csv("pseudobulk_units.csv").set_index("unit")
lin = lambda u: u.split(":", 1)[1] if u.startswith("lineage:") else units.loc[u, "lineage"]
amb = {}
for u in de.unit.unique():
    L = lin(u); mx = cpm[[x for x in LN if x != L]].max(1); amb[u] = ((cpm[L] < 0.2 * mx) & (mx >= 5)).to_dict()
de["ambient_risk"] = [bool(amb[u].get(g, False)) for u, g in zip(de.unit, de.gene)]
de["edger_sig"] = (de.FDR < 0.05) & (de.logFC.abs() >= 0.25)
de["deseq2_agrees"] = (de.padj_deseq2 < 0.05) & (np.sign(de.log2FC_deseq2) == np.sign(de.logFC))
de["called"] = de.edger_sig & de.deseq2_agrees & ~de.guarded & ~de.ambient_risk
de["robust"] = de.called & (de.logCPM >= 1) & (de.FDR_patient < 0.05) & (de.FDR_adj < 0.05) & (np.sign(de.logFC_patient) == np.sign(de.logFC)) & (np.sign(de.logFC_adj) == np.sign(de.logFC))
old = pd.read_csv("de_called_genes_edgeR_MrVI_old.csv")[["unit", "gene"]].assign(mrvi_confirmed=True)
de = de.merge(old, on=["unit", "gene"], how="left"); de["mrvi_confirmed"] = de.mrvi_confirmed.fillna(False).astype(bool)
de["direction"] = np.where(de.logFC > 0, "up in inflamed", "down in inflamed")
de.to_csv(f"{OUT}/de_edgeR_DESeq2_all.csv.gz", index=False)
c = de[de.called].sort_values(["unit", "FDR"]); c.to_csv(f"{OUT}/de_called_genes_edgeR_DESeq2.csv", index=False)
g = de.groupby("unit")
s = pd.DataFrame({"genes_tested": g.size(), "edgeR_sig": g.edger_sig.sum(), "edgeR_and_DESeq2": g.apply(lambda x: int((x.edger_sig & x.deseq2_agrees).sum())),
                  "called": g.called.sum(), "robust": g.robust.sum(),
                  "called_up": g.apply(lambda x: int((x.called & (x.logFC > 0)).sum())), "called_down": g.apply(lambda x: int((x.called & (x.logFC < 0)).sum())),
                  "called_also_mrvi_confirmed": g.apply(lambda x: int((x.called & x.mrvi_confirmed).sum())),
                  "old_mrvi_calls": g.mrvi_confirmed.sum()}).reset_index()
s.to_csv(f"{OUT}/de_unit_summary_edgeR_DESeq2.csv", index=False)
print(s.to_string(index=False))
print("TOTAL called", int(de.called.sum()), "| robust", int(de.robust.sum()), "| old edgeR+MrVI calls", int(de.mrvi_confirmed.sum()),
      "| old calls also called now", int((de.called & de.mrvi_confirmed).sum()))
print("old calls flagged ambient-risk:", int((de.mrvi_confirmed & de.ambient_risk).sum()), "| old calls failing DESeq2:", int((de.mrvi_confirmed & ~de.deseq2_agrees).sum()))
