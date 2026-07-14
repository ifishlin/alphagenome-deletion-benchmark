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

## How to read the results

The main comparison is the predicted signal for the deletion allele (`ALT`)
relative to the reference allele (`REF`). Only two rules are needed to read the
summary table:

1. The sign of the log2 fold change must agree with the paper: positive means
   an increase and negative means a decrease.
2. `|log2FC| >= 0.25` is the effect-size threshold used in this report. A case
   is marked **Yes** only when at least two primary expression comparisons,
   such as RNA-seq and CAGE, both match the expected direction and reach this
   threshold.

ATAC, DNase, H3K27ac, CTCF, splicing, and contact maps are shown as additional
mechanistic information. No pass/fail threshold is assigned to these outputs.

## All-case summary

| Size | Case and source | Paper expectation | RNA-seq log2FC | CAGE / splicing log2FC | Expression threshold met? | Additional outputs shown | Main model limitation |
|---|---|---|---:|---:|---|---|---|
| >1 Mb | FGF9 (this study) | FGF9 ↑ | +1.375 | CAGE +0.961 | **Yes** | H3K27ac, contact map | Skeletal-muscle RNA and H1-hESC contact tracks are proxies |
| >1 Mb | [EPHA4–PAX3; Lupiáñez et al., 2015](https://doi.org/10.1016/j.cell.2015.04.004) | PAX3 ↑ | +0.093 | CAGE +0.071 | No | H3K27ac, contact map | Available tracks do not exactly match embryonic limb bud |
| >1 Mb | [SK-N-MC–MYC; Wang et al., 2021](https://doi.org/10.1038/s41592-021-01164-w) | MYC ↑ | ALT > REF | CAGE ALT ≤ REF | No | DNase, CTCF, contact map | Neural-crest and brain tracks are SK-N-MC proxies |
| >1 Mb | [MNX1 AML-U4366; Sollier et al., 2025](https://doi.org/10.1158/2643-3230.BCD-24-0278) | MNX1 ↑ | Signal present in ALT | Signal present in ALT | Not comparable | DNase, H3K27ac, contact map | A 64-Mb deletion is represented by a local synthetic junction |
| >1 Mb | [RAG2–LMO2; bioRxiv, 2025](https://doi.org/10.1101/2025.03.15.643352) | LMO2 ↑ | Expected increase absent | Expected increase absent | No | ATAC, DNase, H3K27ac, contact map | Proxy tissues; breakpoints estimated at Hi-C resolution |
| <1 Mb | [LMNB1; Giorgio et al., 2015](https://doi.org/10.1093/hmg/ddu730) | LMNB1 ↑ | +0.046 | CAGE +0.239 | No | DNase, CTCF, contact map | Brain tracks used |
| <1 Mb | [PAX6; Li et al., 2023](https://doi.org/10.1186/s12886-023-03147-1) | PAX6 ↓ | +0.041 (opposite) | CAGE +0.087 (opposite) | No | DNase, CTCF, contact map | Eye/brain proxy tracks |
| <1 Mb | [FOXF1; Szafranski et al., 2016](https://doi.org/10.1186/s13148-016-0278-2) | FOXF1 ↓ | ALT > REF (opposite) | ALT > REF (opposite) | No | ATAC, DNase, H3K27ac, contact map | Lung tracks used |
| <1 Mb | [DYNC1I1–DLX5; Tayebi et al., 2014](https://doi.org/10.1136/jmedgenet-2013-102142) | DLX5 ↓ | −0.330 | CAGE −0.267 | **Yes** | H3K27ac, CTCF, contact map | Available tracks are proxies for developing limb |
| <1 Mb | [DYNC1I1–DLX6; Tayebi et al., 2014](https://doi.org/10.1136/jmedgenet-2013-102142) | DLX6 ↓ | −0.020 | CAGE −0.075 | No | H3K27ac, CTCF, contact map | Available tracks are proxies for developing limb |
| <1 Mb | [STIL–TAL1; Bash et al., 1993](https://pubmed.ncbi.nlm.nih.gov/8255100/) | TAL1 ↑ | +2.46 to +2.62 | Splice junction +1.48 | **Yes** | DNase, H3K27ac, contact map | Synthetic allele; the original TAL1 TSS is deleted in ALT |
| <1 Mb | [FOXL2; D'haene et al., 2009](https://doi.org/10.1371/journal.pgen.1000522) | FOXL2 ↓ | −0.004 to −0.010 | CAGE −0.003 | No | ATAC, DNase, H3K27ac, CTCF, contact map | Ovary/gonad tracks used |

### Source papers

The FGF9 case is from this study and therefore has no external source paper.
The remaining benchmark cases are supported by the following primary sources:

1. Lupiáñez DG et al. *Disruptions of topological chromatin domains cause
   pathogenic rewiring of gene-enhancer interactions.* Cell (2015).
   DOI: [10.1016/j.cell.2015.04.004](https://doi.org/10.1016/j.cell.2015.04.004).
2. Wang X et al. *Genome-wide detection of enhancer-hijacking events from
   chromatin interaction data in rearranged genomes.* Nature Methods (2021).
   DOI: [10.1038/s41592-021-01164-w](https://doi.org/10.1038/s41592-021-01164-w).
3. Sollier E et al. *Enhancer Hijacking Discovery in Acute Myeloid Leukemia by
   Pyjacker Identifies MNX1 Activation via Deletion 7q.* Blood Cancer Discovery
   (2025). DOI: [10.1158/2643-3230.BCD-24-0278](https://doi.org/10.1158/2643-3230.BCD-24-0278).
4. *Hi-C for genome-wide detection of enhancer-hijacking rearrangements in
   routine lymphoid cancer biopsies.* bioRxiv (2025), preprint.
   DOI: [10.1101/2025.03.15.643352](https://doi.org/10.1101/2025.03.15.643352).
5. Giorgio E et al. *A large genomic deletion leads to enhancer adoption by the
   lamin B1 gene: a second path to autosomal dominant adult-onset demyelinating
   leukodystrophy (ADLD).* Human Molecular Genetics (2015).
   DOI: [10.1093/hmg/ddu730](https://doi.org/10.1093/hmg/ddu730).
6. Li et al. BMC Ophthalmology (2023).
   DOI: [10.1186/s12886-023-03147-1](https://doi.org/10.1186/s12886-023-03147-1).
7. Szafranski P et al. Clinical Epigenetics (2016).
   DOI: [10.1186/s13148-016-0278-2](https://doi.org/10.1186/s13148-016-0278-2).
8. Tayebi N et al. Journal of Medical Genetics (2014).
   DOI: [10.1136/jmedgenet-2013-102142](https://doi.org/10.1136/jmedgenet-2013-102142).
9. Bash RO et al. Blood (1993). PMID:
   [8255100](https://pubmed.ncbi.nlm.nih.gov/8255100/).
10. D'haene B et al. PLoS Genetics (2009).
    DOI: [10.1371/journal.pgen.1000522](https://doi.org/10.1371/journal.pgen.1000522).

---

## 1. FGF9 deletion (>1 Mb)

**Expected.** The 1.720-Mb deletion places right-flank regulatory elements next
to FGF9. A paper-concordant result requires increased FGF9 transcription plus
evidence that the new regulatory/contact environment is altered.

**Observed.** Skeletal-muscle RNA-seq increases by 1.375 log2 and CAGE by 0.961
log2. H3K27ac and contact maps change around the reconstructed junction.

**Evidence summary.** RNA-seq and CAGE both increase beyond 0.25 log2, while
H3K27ac and contact tracks also change. Skeletal muscle and H1-hESC contact
tracks are proxies for the disease context.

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

**Observed.** PAX3 RNA-seq and CAGE change by +0.093 and +0.071 log2. Neither
reaches the 0.25 threshold. H3K27ac and contact maps are shown below without a
pass/fail threshold.

**Evidence summary.** Both expression modalities agree with the paper direction
but remain below 0.25 log2.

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

**Observed.** Neural-crest RNA-seq is higher in ALT than REF, whereas brain CAGE
is unchanged or lower. DNase, CTCF, and contact maps are shown below as
mechanistic outputs without assigned thresholds.

**Evidence summary.** The two primary expression modalities are discordant:
RNA-seq is higher in ALT than REF, whereas CAGE is unchanged or lower.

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

**Observed.** ALT contains RNA and CAGE signal at MNX1 relative to the homologous
REF-right input. DNase, H3K27ac, and contact maps are shown below without
assigned thresholds.

**Evidence summary.** ALT has new RNA/CAGE signal at MNX1 and the mechanistic
tracks change in the same comparison. The available myeloid tracks are proxies,
and a 64-Mb deletion is represented only by its local synthetic junction.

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

**Observed.** Thymus RNA-seq and Jurkat CAGE do not show the expected ALT
increase at LMO2. ATAC, DNase, H3K27ac, and contact maps are shown below without
assigned thresholds.

**Evidence summary.** LMO2 RNA-seq and CAGE do not show the expected activation,
although the mechanistic tracks change.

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

**Observed.** Brain RNA-seq changes by +0.046 log2 and CAGE by +0.239 log2.
DNase changes by +0.079 log2 and CTCF by +0.023 log2 in the TSS-centered summary.
The contact map is shown without an assigned threshold.

**Evidence summary.** Both expression modalities have the expected sign, but
neither reaches the predefined 0.25-log2 threshold.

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

**Observed.** Brain RNA-seq and CAGE change by +0.041 and +0.087 log2, opposite
to expectation. DNase, CTCF, and contact maps are shown below without assigned
thresholds.

**Evidence summary.** Both primary expression modalities move opposite to the
paper expectation, while the contact map changes.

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

**Observed.** Lung RNA-seq and CAGE are higher in ALT than REF, opposite to the
expected direction. ATAC, DNase, H3K27ac, and contact maps are shown below
without assigned thresholds.

**Evidence summary.** The target-gene expression changes opposite to the paper
expectation, and the chromatin modalities do not move consistently in one
direction.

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

**Observed.** DLX5 RNA-seq changes by −0.330 log2 and CAGE by −0.267 log2.
DLX6 RNA-seq and CAGE change by −0.020 and −0.075 log2. H3K27ac, CTCF, and
contact maps are shown below without assigned thresholds.

**Evidence summary.** DLX5 crosses the 0.25-log2 expression threshold in both
modalities and H3K27ac/CTCF are lower. DLX6 RNA-seq and CAGE have the expected
sign but remain below the threshold.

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

**Expected.** The deletion creates STIL promoter adoption/fusion and activates
TAL1 in T-ALL.

**Observed.** Thymus TAL1 RNA-seq increases by 2.46–2.62 log2. A
TAL1-overlapping splice-junction endpoint increases by 1.48 log2. DNase,
H3K27ac, and contact context also change.

**Evidence summary.** TAL1 RNA-seq and the splice-junction endpoint both increase
well beyond 0.25 log2. DNase, H3K27ac, and contact context also change.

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

**Observed.** Ovary RNA-seq changes by −0.004 to −0.010 log2 and gonad CAGE by
−0.003 log2. ATAC, DNase, H3K27ac, CTCF, and contact maps are shown below
without assigned thresholds.

**Evidence summary.** The expression modalities agree with the expected
direction, but none reaches the 0.25-log2 threshold.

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

## Overall evidence pattern

FGF9, DLX5, and STIL–TAL1 each have at least two primary expression comparisons
in the paper-expected direction with `|log2FC| >= 0.25`. PAX3, LMNB1, DLX6, and
FOXL2 move in the expected direction but remain below that threshold. MYC has
discordant RNA-seq and CAGE directions. LMO2 lacks the expected expression
increase, and PAX6 and FOXF1 expression moves opposite to the paper expectation.
MNX1 develops new ALT RNA/CAGE signal, but its large synthetic-junction design
is not directly comparable to the matched REF/ALT aggregation used for the
smaller deletions. Chromatin and contact results are reported as mechanistic
observations and are not used by themselves to determine whether the expression
threshold is met.
