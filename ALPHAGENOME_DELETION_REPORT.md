# AlphaGenome deletion benchmark report

## Scope and interpretation

This report summarizes 11 experimentally motivated deletion cases: five
deletions larger than 1 Mb evaluated with breakpoint-centered synthetic
junctions, and six verified deletions below 1 Mb evaluated with matched REF/ALT
inputs. RNA-seq and CAGE are treated as the primary target-gene endpoints.
ATAC, DNase, H3K27ac, CTCF, splicing, and contact maps are mechanistic support;
structural change alone is not called enhancer hijacking.

For the figures below, **AVERAGE** means the mean of all tracks surviving the
ontology, modality/marker, and strand filters. **SELECTED** means one track
chosen before inspecting the effect, using ontology match, tissue relevance,
correct marker, and target-gene strand. Contact-map tracks are often generic
proxies and must be interpreted cautiously.

## All-case summary

| Size | Case | Expected mechanism and direction | Main observation | Conclusion |
|---|---|---|---|---|
| >1 Mb | FGF9 | Enhancer hijacking; FGF9 increases | RNA +1.375 and CAGE +0.961 log2; regulatory/contact context changes | Strong expression support; partial mechanistic support |
| >1 Mb | EPHA4–PAX3 | TAD-boundary loss and enhancer hijacking; PAX3 increases | RNA +0.093 and CAGE +0.071 log2; contact remodeling; no clear H3K27ac gain | Weak/partial support |
| >1 Mb | SK-N-MC–MYC | Neo-loop/enhancer hijacking; MYC increases | RNA rises slightly, CAGE is unchanged/slightly lower; structural tracks change | Mixed/weak support |
| >1 Mb | MNX1 AML-U4366 | Enhancer hijacking; MNX1 increases | New RNA/CAGE signal at MNX1 with chromatin/contact remodeling | Moderate-to-strong support |
| >1 Mb | RAG2–LMO2 TA01 | Enhancer hijacking; LMO2 increases | No convincing LMO2 RNA/CAGE increase despite structural changes | Not convincingly detected |
| <1 Mb | LMNB1 upstream | Enhancer adoption; LMNB1 increases | RNA +0.046 and CAGE +0.239 log2; strong contact remodeling | Weak/partial support |
| <1 Mb | PAX6 downstream | Enhancer loss; PAX6 decreases | RNA and CAGE increase slightly, opposite to expectation | Not detected |
| <1 Mb | FOXF1 enhancer | Enhancer loss; FOXF1 decreases | RNA/CAGE increase slightly; chromatin evidence is mixed | Not detected |
| <1 Mb | DYNC1I1–DLX5/6 | Enhancer loss; DLX5 and DLX6 decrease | DLX5 RNA −0.330/CAGE −0.267; DLX6 changes are small | Strong for DLX5, weak for DLX6 |
| <1 Mb | STIL–TAL1 | STIL promoter adoption/fusion; TAL1 increases | TAL1 RNA +2.46–2.62 and splice-junction signal +1.48 log2 | Strongly detected |
| <1 Mb | FOXL2 upstream | Enhancer loss; FOXL2 decreases | All signs are negative, but magnitudes are near zero | Directionally concordant, not convincing |

---

## 1. FGF9 deletion (>1 Mb)

**Expected.** The 1.720-Mb deletion places right-flank regulatory elements next
to FGF9. A paper-concordant result requires increased FGF9 transcription plus
evidence that the new regulatory/contact environment is altered.

**Observed.** Skeletal-muscle RNA-seq increases by 1.375 log2 and CAGE by 0.961
log2. H3K27ac and contact maps change around the reconstructed junction.

**Judgement.** Strong support for target-gene activation and partial support for
the enhancer-hijacking mechanism. Expression evidence is large and concordant,
but skeletal muscle and H1-hESC contact tracks are proxies for the disease
context.

### Expression

![FGF9 RNA-seq](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/RNA-seq_left_right_alt.png)

![FGF9 CAGE](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/CAGE_left_right_alt.png)

### Mechanism

![FGF9 H3K27ac](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/H3K27ac_left_right_alt.png)

![FGF9 contact maps](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 2. EPHA4–PAX3 boundary deletion (>1 Mb)

**Expected.** Loss of the EPHA4/PAX3 domain boundary allows EPHA4-domain
enhancers to contact and activate PAX3.

**Observed.** PAX3 RNA-seq and CAGE increase only slightly (+0.093 and +0.071
log2). The contact map is clearly remodeled, while H3K27ac does not show a clear
new increase at PAX3.

**Judgement.** Weak/partial support. Expression modalities agree with the paper
direction but the effect is small, and the enhancer-activity evidence is weaker
than the structural evidence.

### Expression

![PAX3 RNA-seq](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/RNA-seq_left_right_alt.png)

![PAX3 CAGE](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/CAGE_left_right_alt.png)

### Mechanism

![PAX3 H3K27ac](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/H3K27ac_left_right_alt.png)

![PAX3 contact maps](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 3. SK-N-MC–MYC deletion (>1 Mb)

**Expected.** The deletion forms a neo-loop that hijacks distal regulatory
activity and increases MYC in the SK-N-MC neuroepithelioma context.

**Observed.** Neural-crest RNA-seq near MYC increases slightly, but brain CAGE is
unchanged or slightly lower. DNase, CTCF, and contact maps show structural or
regulatory remodeling.

**Judgement.** Mixed/weak support. MYC activation is not concordant across the
two primary expression modalities, so chromatin/contact changes alone are not
sufficient to call successful hijacking.

### Expression

![MYC RNA-seq](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/RNA-seq_left_right_alt.png)

![MYC CAGE](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CAGE_left_right_alt.png)

### Mechanism

![MYC DNase](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/DNase_left_right_alt.png)

![MYC CTCF](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CTCF_left_right_alt.png)

![MYC contact maps](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 4. MNX1 AML-U4366 deletion (>1 Mb)

**Expected.** The 7q deletion brings an active myeloid enhancer domain into the
MNX1 neighborhood, activating MNX1 in AML-U4366.

**Observed.** ALT shows new RNA and especially CAGE signal at MNX1 relative to
the homologous REF-right input. DNase, H3K27ac, and contact context are also
remodeled.

**Judgement.** Moderate-to-strong support. Target-gene transcription and
mechanistic tracks agree, but confidence is reduced because the available
myeloid tracks are proxies and a 64-Mb deletion is represented only by its local
synthetic junction.

### Expression

![MNX1 RNA-seq](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/RNA-seq_left_right_alt.png)

![MNX1 CAGE](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/CAGE_left_right_alt.png)

### Mechanism

![MNX1 DNase](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/DNase_left_right_alt.png)

![MNX1 H3K27ac](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/H3K27ac_left_right_alt.png)

![MNX1 contact maps](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 5. RAG2–LMO2 TA01 deletion (>1 Mb)

**Expected.** The T-ALL deletion hijacks RAG-region regulatory activity and
activates LMO2.

**Observed.** Thymus RNA-seq and Jurkat CAGE do not show a convincing ALT
increase at LMO2. ATAC, DNase, H3K27ac, and contact maps do change.

**Judgement.** Not convincingly detected. The required endpoint is LMO2
activation; without it, changes in mechanistic tracks cannot establish
enhancer hijacking.

### Expression

![LMO2 RNA-seq](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/RNA-seq_left_right_alt.png)

![LMO2 CAGE](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/CAGE_left_right_alt.png)

### Mechanism

![LMO2 ATAC](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/ATAC_left_right_alt.png)

![LMO2 DNase](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/DNase_left_right_alt.png)

![LMO2 H3K27ac](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/H3K27ac_left_right_alt.png)

![LMO2 contact maps](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 6. LMNB1 upstream deletion (<1 Mb)

**Expected.** Boundary deletion permits enhancer adoption and increases LMNB1.

**Observed.** Brain RNA-seq increases by 0.046 log2 and CAGE by 0.239 log2.
DNase and CTCF increase slightly, while contact architecture is strongly
remodeled.

**Judgement.** Weak/partial support. Both expression modalities have the
expected sign, but neither reaches the predefined 0.25-log2 threshold. The
contact result is supportive rather than decisive.

### Expression: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_RNA-seq_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_RNA-seq_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_CAGE_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_CAGE_SELECTED.png" width="49%">

### Mechanism: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_DNase_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_DNase_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_CTCF_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_CTCF_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_CONTACT_MAPS_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_3_LMNB1_upstream_deletion/LMNB1_CONTACT_MAPS_SELECTED.png" width="49%">

---

## 7. PAX6 downstream deletion (<1 Mb)

**Expected.** Removal of downstream eye enhancers reduces PAX6. This is an
enhancer-loss case, not enhancer hijacking.

**Observed.** Brain RNA-seq and CAGE increase slightly (+0.041 and +0.087 log2),
opposite to expectation. Eye/brain DNase and CTCF also rise slightly, while the
contact map changes.

**Judgement.** Not detected. Both primary expression modalities move in the
wrong direction, so structural changes cannot rescue the interpretation.

### Expression: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_RNA-seq_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_RNA-seq_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_CAGE_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_CAGE_SELECTED.png" width="49%">

### Mechanism: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_DNase_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_DNase_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_CTCF_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_CTCF_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_CONTACT_MAPS_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_4_PAX6_downstream_regulatory_deletion/PAX6_CONTACT_MAPS_SELECTED.png" width="49%">

---

## 8. FOXF1 enhancer deletion (<1 Mb)

**Expected.** Deletion of the lung enhancer reduces FOXF1. This is enhancer
loss rather than hijacking.

**Observed.** Lung RNA-seq and CAGE increase slightly instead of decreasing.
ATAC and DNase fall minimally, whereas H3K27ac rises minimally; contact change
is small.

**Judgement.** Not detected. The target-gene endpoint is opposite to the paper,
and chromatin modalities do not converge on enhancer loss.

### Expression: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_RNA-seq_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_RNA-seq_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_CAGE_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_CAGE_SELECTED.png" width="49%">

### Mechanism: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_ATAC_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_ATAC_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_DNase_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_DNase_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_H3K27ac_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_H3K27ac_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_CONTACT_MAPS_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_5_FOXF1_lung_enhancer_deletion/FOXF1_CONTACT_MAPS_SELECTED.png" width="49%">

---

## 9. DYNC1I1 enhancer deletion affecting DLX5/DLX6 (<1 Mb)

**Expected.** Deletion of DYNC1I1 exonic limb enhancers reduces both DLX5 and
DLX6. This is enhancer loss.

**Observed.** DLX5 RNA-seq decreases by 0.330 log2 and CAGE by 0.267 log2, with
lower H3K27ac and CTCF. DLX6 RNA-seq and CAGE decrease only slightly (−0.020 and
−0.075 log2). Contact architecture changes for both targets.

**Judgement.** Strong detection for DLX5 and weak detection for DLX6. DLX5
crosses the expression threshold in both modalities and has matching chromatin
evidence; DLX6 agrees only in sign.

### DLX5 expression: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_RNA-seq_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_RNA-seq_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_CAGE_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_CAGE_SELECTED.png" width="49%">

### DLX5 mechanism: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_H3K27ac_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_H3K27ac_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_CTCF_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_CTCF_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_CONTACT_MAPS_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX5_CONTACT_MAPS_SELECTED.png" width="49%">

### DLX6 expression: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_RNA-seq_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_RNA-seq_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_CAGE_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_CAGE_SELECTED.png" width="49%">

### DLX6 mechanism: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_H3K27ac_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_H3K27ac_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_CTCF_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_CTCF_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_CONTACT_MAPS_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_6_DYNC1I1_enhancer_deletion_DLX5_DLX6/DLX6_CONTACT_MAPS_SELECTED.png" width="49%">

---

## 10. STIL–TAL1 deletion (<1 Mb)

**Expected.** The deletion creates STIL promoter adoption/fusion and strongly
activates TAL1 in T-ALL.

**Observed.** Thymus TAL1 RNA-seq increases by 2.46–2.62 log2. A
TAL1-overlapping splice-junction endpoint increases by 1.48 log2. DNase,
H3K27ac, and contact context also change.

**Judgement.** Strongly detected and the clearest promoter-adoption positive
case. Large TAL1 activation plus a concordant fusion/splicing endpoint is direct
evidence and does not depend only on contact structure.

### Expression: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_RNA-seq_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_RNA-seq_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_CAGE_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_CAGE_SELECTED.png" width="49%">

### Mechanism: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_DNase_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_DNase_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_H3K27ac_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_H3K27ac_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_CONTACT_MAPS_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_7_STIL_TAL1_interstitial_deletion/TAL1_CONTACT_MAPS_SELECTED.png" width="49%">

The splice-junction effect is reported numerically in
[`ref_alt_comparison.tsv`](results/benchmark_lt1mb_verified_text/case_7_STIL_TAL1_interstitial_deletion/ref_alt_comparison.tsv).

---

## 11. FOXL2 upstream deletion (<1 Mb)

**Expected.** Loss of upstream cis-regulatory elements reduces FOXL2 in an
ovary/gonadal context.

**Observed.** Ovary RNA-seq decreases by only 0.004–0.010 log2 and gonad CAGE by
0.003 log2. ATAC, DNase, H3K27ac, and CTCF decrease minimally; the contact map is
nearly unchanged.

**Judgement.** Directionally concordant but not convincing. The modalities
agree in sign, but all magnitudes are near zero and there is no meaningful
structural change.

### Expression: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_RNA-seq_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_RNA-seq_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_CAGE_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_CAGE_SELECTED.png" width="49%">

### Mechanism: average and selected

<img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_ATAC_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_ATAC_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_DNase_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_DNase_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_H3K27ac_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_H3K27ac_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_CTCF_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_CTCF_SELECTED.png" width="49%">

<img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_CONTACT_MAPS_AVERAGE.png" width="49%"><img src="results/benchmark_lt1mb_verified_plots/case_8_FOXL2_upstream_regulatory_deletion/FOXL2_CONTACT_MAPS_SELECTED.png" width="49%">

---

## Overall conclusion

AlphaGenome most clearly recapitulates FGF9 enhancer hijacking, MNX1 enhancer
hijacking, and STIL–TAL1 promoter adoption. LMNB1 and PAX3 show weaker
directionally concordant expression effects. MYC is mixed, LMO2 is not
convincingly activated, and the enhancer-loss cases vary from strong detection
for DLX5 to failure for PAX6 and FOXF1. These results support using target-gene
expression as the primary endpoint and chromatin/contact modalities as
mechanistic corroboration, especially when synthetic-junction modeling or proxy
tissues are unavoidable.
