# AlphaGenome deletion benchmark: deletions larger than 1 Mb

## Scope

This report contains five deletion cases larger than 1 Mb. Each deletion is
evaluated with three 1-Mb sequence inputs:

- `REF-left`: sequence around the left breakpoint.
- `REF-right`: sequence around the right breakpoint.
- `ALT-junction`: the retained left and right flanks joined at the deletion
  breakpoint.

The synthetic junction represents the local sequence created by the deletion.
It does not reproduce every consequence of deleting the full intervening
chromosomal interval.

RNA-seq and CAGE are treated as the primary target-gene endpoints. H3K27ac,
ATAC, DNase, CTCF, and contact maps are shown as mechanistic information and do
not have a pass/fail threshold in this report.

## Five-point enhancer-hijacking assessment

Enhancer hijacking should produce a connected chain of observations: the joined
region should be active, it should contact the target promoter, the promoter
should become active, transcription should initiate at the promoter, and RNA
should increase across the target-gene body. The following five observations
therefore test the predicted mechanism from regulatory activity through to the
final expression outcome:

1. **RNA gene body increase:** tests whether target-gene transcription rises.
2. **CAGE promoter increase:** tests whether transcription initiation rises at
   the target promoter.
3. **H3K27ac promoter increase:** tests whether the target promoter gains an
   active chromatin state.
4. **Joined region active:** tests whether the region brought next to the target
   contains active regulatory chromatin.
5. **Promoter–joined region contact:** tests whether the target promoter contacts
   the newly joined region in the ALT contact map.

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

Only FGF9 satisfies all five observed criteria. These symbols summarize visual
inspection of the selected tissue-proxy tracks; the RNA-seq and CAGE numerical
results are provided in the next table.

## How to read the results

Two rules are used for the expression comparison:

1. The direction must agree with the source paper: positive means an increase
   and negative means a decrease.
2. The expression effect-size threshold is `|log2FC| >= 0.25`. A case meets the
   threshold only when at least two primary expression comparisons agree with
   the expected direction and reach this value.

For the figures:

- Green shading marks the target-gene body.
- The arrow shows the gene strand and transcription direction.
- Blue shading marks the promoter region.
- The black dashed line marks the transcription start site (TSS).
- The orange dotted line marks the REF breakpoint or ALT junction.

## Expression details and case sources

| Case and source | Deletion size | Paper expectation | RNA-seq result | CAGE result | Expression threshold met? | Main limitation |
|---|---:|---|---|---|---|---|
| FGF9 (this study) | 1.720 Mb | FGF9 increases | +1.375 log2 | +0.961 log2 | **Yes** | Skeletal-muscle expression and H1-hESC contact tracks are proxies |
| [EPHA4–PAX3; Lupiáñez et al., 2015](https://doi.org/10.1016/j.cell.2015.04.004) | 1.736 Mb | PAX3 increases | +0.093 log2 | +0.071 log2 | No | Available tracks do not exactly match embryonic limb bud |
| [SK-N-MC–MYC; Wang et al., 2021](https://doi.org/10.1038/s41592-021-01164-w) | 1.495 Mb | MYC increases | ALT > REF | ALT ≤ REF | No | Neural-crest and brain tracks are proxies for SK-N-MC |
| [MNX1 AML-U4366; Sollier et al., 2025](https://doi.org/10.1158/2643-3230.BCD-24-0278) | 64.171 Mb | MNX1 increases | Signal present in ALT | Signal present in ALT | Not comparable | The 64-Mb deletion is represented only by its local junction |
| [RAG2–LMO2; bioRxiv, 2025](https://doi.org/10.1101/2025.03.15.643352) | 2.410 Mb | LMO2 increases | Expected increase absent | Expected increase absent | No | Proxy tissues and Hi-C-resolution breakpoint estimates |

Using the common expression rule, one of the five cases meets the threshold:
FGF9. MNX1 is kept separate because its 64-Mb synthetic-junction comparison is
not summarized with the same paired log2FC measurements.

---

## 1. FGF9 deletion

**Source.** This study; no external source paper.

**Expected.** The 1.720-Mb deletion places right-flank regulatory elements next
to FGF9, with increased FGF9 transcription expected.

**Expression result.** Skeletal-muscle RNA-seq changes by +1.375 log2 and CAGE
by +0.961 log2. Both reach the 0.25 threshold.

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

**Source.** Lupiáñez DG et al. *Disruptions of topological chromatin domains
cause pathogenic rewiring of gene-enhancer interactions.* Cell (2015).
[DOI: 10.1016/j.cell.2015.04.004](https://doi.org/10.1016/j.cell.2015.04.004).

**Expected.** Loss of the EPHA4/PAX3 domain boundary permits EPHA4-domain
enhancers to contact PAX3, with increased PAX3 transcription expected.

**Expression result.** PAX3 RNA-seq changes by +0.093 log2 and CAGE by +0.071
log2. Both directions agree with the paper, but neither reaches 0.25.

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

**Source.** Wang X et al. *Genome-wide detection of enhancer-hijacking events
from chromatin interaction data in rearranged genomes.* Nature Methods (2021).
[DOI: 10.1038/s41592-021-01164-w](https://doi.org/10.1038/s41592-021-01164-w).

**Expected.** The deletion forms a neo-loop that brings distal regulatory
activity to MYC, with increased MYC transcription expected.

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

**Source.** Sollier E et al. *Enhancer Hijacking Discovery in Acute Myeloid
Leukemia by Pyjacker Identifies MNX1 Activation via Deletion 7q.* Blood Cancer
Discovery (2025).
[DOI: 10.1158/2643-3230.BCD-24-0278](https://doi.org/10.1158/2643-3230.BCD-24-0278).

**Expected.** The 7q deletion joins an active myeloid regulatory domain to the
MNX1 neighborhood, with MNX1 activation expected.

**Expression result.** RNA and CAGE signal is present at MNX1 in ALT relative to
the homologous REF-right input. This case is not assigned a threshold result
because it does not have the same paired log2FC summary used for the other
cases.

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

**Source.** *Hi-C for genome-wide detection of enhancer-hijacking rearrangements
in routine lymphoid cancer biopsies.* bioRxiv (2025), preprint.
[DOI: 10.1101/2025.03.15.643352](https://doi.org/10.1101/2025.03.15.643352).

**Expected.** The T-ALL deletion joins RAG-region regulatory activity to LMO2,
with increased LMO2 transcription expected.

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

---

## Summary

Under the common expression rule, FGF9 is the only case that meets the
two-modality `|log2FC| >= 0.25` threshold. PAX3 changes in the expected direction
but remains below the threshold. MYC has discordant RNA-seq and CAGE results,
and LMO2 lacks the expected increase. MNX1 is reported separately because the
64-Mb synthetic-junction comparison is not summarized with the same paired
log2FC measurements.
