# AlphaGenome deletion benchmark: deletions larger than 1 Mb

## Scope

This report contains five deletion cases larger than 1 Mb, evaluated with three
1-Mb sequence inputs:

- `REF-left`: sequence around the left breakpoint.
- `REF-right`: sequence around the right breakpoint.
- `ALT-junction`: the retained left and right flanks joined at the deletion
  breakpoint.

The synthetic junction represents the local sequence created by the deletion,
not every consequence of deleting the full intervening chromosomal interval.

## Five-point enhancer-hijacking assessment

Enhancer hijacking should connect an active joined region to the target
promoter, activate that promoter, initiate transcription, and increase RNA
across the gene body. The table tests these five steps directly.

| >1 Mb case | RNA gene body ↑ | CAGE promoter ↑ | H3K27ac promoter ↑ | Joined region active | Promoter–joined region contact |
|---|---|---|---|---|---|
| FGF9 | ✅ | ✅ | ✅ | ✅ | ✅ |
| EPHA4–PAX3 | ✅ | ✅ | ❌ | ❌ | ✅ |
| SK-N-MC–MYC | ✅ | ❌ | NA | NA | ✅ |
| MNX1 AML-U4366 | ✅ | ✅ | ❌ | ✅ | ✅ |
| RAG2–LMO2 | ❌ | ❌ | ❌ | ✅ | ❌ |

- ✅: The expected evidence was observed.
- ❌: The expected evidence was not observed.
- `NA`: No H3K27ac track was available.

Only FGF9 satisfies all five observed criteria. Checks indicate that the
requested pattern was visible; they do not represent a statistical test.

## Case sources

- **FGF9:** this study; no external source paper.
- **EPHA4–PAX3:** Lupiáñez DG et al. *Disruptions of topological chromatin
  domains cause pathogenic rewiring of gene-enhancer interactions.* Cell
  (2015). [DOI: 10.1016/j.cell.2015.04.004](https://doi.org/10.1016/j.cell.2015.04.004).
- **SK-N-MC–MYC:** Wang X et al. *Genome-wide detection of enhancer-hijacking
  events from chromatin interaction data in rearranged genomes.* Nature Methods
  (2021). [DOI: 10.1038/s41592-021-01164-w](https://doi.org/10.1038/s41592-021-01164-w).
- **MNX1 AML-U4366:** Sollier E et al. *Enhancer Hijacking Discovery in Acute
  Myeloid Leukemia by Pyjacker Identifies MNX1 Activation via Deletion 7q.*
  Blood Cancer Discovery (2025).
  [DOI: 10.1158/2643-3230.BCD-24-0278](https://doi.org/10.1158/2643-3230.BCD-24-0278).
- **RAG2–LMO2 TA01:** *Hi-C for genome-wide detection of enhancer-hijacking
  rearrangements in routine lymphoid cancer biopsies.* bioRxiv (2025), preprint.
  [DOI: 10.1101/2025.03.15.643352](https://doi.org/10.1101/2025.03.15.643352).

**Figure legend:** green = gene body; arrow = strand; blue = promoter; black
dashed line = TSS; orange dotted line = breakpoint or ALT junction.

---

## 1. FGF9 deletion

**Expression result.** Skeletal-muscle RNA-seq changes by +1.375 log2 and CAGE
by +0.961 log2.

**Model limitation.** Skeletal muscle is used for expression and H1-hESC for the
contact map; both are proxies for the biological context of the deletion.

### Expression

![FGF9 RNA-seq](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/RNA-seq_left_right_alt.png)

![FGF9 CAGE](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/CAGE_left_right_alt.png)

### Additional mechanistic outputs

![FGF9 H3K27ac](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/H3K27ac_left_right_alt.png)

![FGF9 contact maps](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 2. EPHA4–PAX3 boundary deletion

**Expression result.** PAX3 RNA-seq changes by +0.093 log2 and CAGE by +0.071
log2.

**Model limitation.** The available expression and regulatory tracks do not
exactly reproduce the embryonic limb-bud context.

### Expression

![PAX3 RNA-seq](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/RNA-seq_left_right_alt.png)

![PAX3 CAGE](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/CAGE_left_right_alt.png)

### Additional mechanistic outputs

![PAX3 H3K27ac](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/H3K27ac_left_right_alt.png)

![PAX3 contact maps](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 3. SK-N-MC–MYC deletion

**Expression result.** Neural-crest RNA-seq is higher in ALT than REF, whereas
brain CAGE is unchanged or lower. The two primary expression modalities do not
agree.

**Model limitation.** Neural-crest and brain tracks are proxies for the SK-N-MC
neuroepithelioma context.

### Expression

![MYC RNA-seq](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/RNA-seq_left_right_alt.png)

![MYC CAGE](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CAGE_left_right_alt.png)

### Additional mechanistic outputs

![MYC DNase](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/DNase_left_right_alt.png)

![MYC CTCF](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CTCF_left_right_alt.png)

![MYC contact maps](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 4. MNX1 AML-U4366 deletion

**Expression result.** RNA and CAGE signal is present at MNX1 in ALT relative to
the homologous REF-right input.

**Model limitation.** The biological deletion spans approximately 64 Mb, while
the model input represents only the local synthetic junction. The myeloid
tracks are also proxies for AML-U4366.

### Expression

![MNX1 RNA-seq](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/RNA-seq_left_right_alt.png)

![MNX1 CAGE](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/CAGE_left_right_alt.png)

### Additional mechanistic outputs

![MNX1 DNase](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/DNase_left_right_alt.png)

![MNX1 H3K27ac](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/H3K27ac_left_right_alt.png)

![MNX1 contact maps](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/CONTACT_MAPS_left_right_alt.png)

---

## 5. RAG2–LMO2 TA01 deletion

**Expression result.** Thymus RNA-seq and Jurkat CAGE do not show the expected
ALT increase at LMO2.

**Model limitation.** Thymus and Jurkat are proxies for TA01. The breakpoint
positions were inferred at approximately 10-kb Hi-C resolution rather than
resolved at nucleotide level.

### Expression

![LMO2 RNA-seq](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/RNA-seq_left_right_alt.png)

![LMO2 CAGE](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/CAGE_left_right_alt.png)

### Additional mechanistic outputs

![LMO2 ATAC](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/ATAC_left_right_alt.png)

![LMO2 DNase](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/DNase_left_right_alt.png)

![LMO2 H3K27ac](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/H3K27ac_left_right_alt.png)

![LMO2 contact maps](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/CONTACT_MAPS_left_right_alt.png)
