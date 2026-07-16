# AlphaGenome enhancer-hijacking core report (>1 Mb deletions)

## Scope

This condensed report compares the five deletion cases larger than 1 Mb using
three evidence classes only:

1. **RNA-seq (transcription):** does the target gene increase after deletion?
2. **H3K27ac (regulatory activity):** is the candidate hijacked enhancer active,
   and does activity increase near the target promoter?
3. **Contact map (3D structure):** does the deletion create or strengthen contact
   between the enhancer region and the target gene?

Enhancer hijacking is best supported when all three agree with the chain
`structural rewiring -> active enhancer/promoter -> target-gene activation`.
An unavailable track is recorded as `NA`, not as a negative result.

The quantitative metrics are: target gene-body RNA-seq
`log2(ALT-junction/target-containing REF)`; target-promoter H3K27ac using the
same comparison; absolute ALT-junction H3K27ac in the **contact-guided candidate
donor bin** relative to the median ALT-junction donor-side bin; and contact
between the target TSS and that same bin. The input construction and bin
selection are illustrated in Diagrams 1 and 2 below. The selected bin is an
exploratory candidate, not proof of the exact hijacked enhancer.

In each one-dimensional RNA-seq or H3K27ac figure, the left panel shows the full
1-Mb input centered on the REF breakpoint or ALT-junction. The right panel is a
target-aware zoom centered on the same position: it uses +/-100 kb when the
target gene is nearby and expands when needed so that the complete target gene
remains visible.

## Analysis design diagrams

### REF-left, REF-right, and ALT-junction inputs

**Diagram 1. Construction of the three sequence inputs.**

As shown in Diagram 1, the two REF inputs preserve the native sequence
surrounding one breakpoint at a time. ALT-junction removes the deleted interval
and joins the two retained halves at the center of a new 1-Mb sequence.

```text
Original REF chromosome

retained left DNA          deleted interval          retained right DNA
-------------------o================================o-------------------
              left breakpoint                  right breakpoint


REF-left input (~1 Mb)
[ retained left DNA -------o deleted-side DNA ------------------------ ]
                            ^
                     left breakpoint centered


REF-right input (~1 Mb)
[ ---------------- deleted-side DNA o-------- retained right DNA ----- ]
                                  ^
                           right breakpoint centered


ALT-junction input (~1 Mb)
[ retained left DNA -------o-------- retained right DNA -------------- ]
                            ^
                     new deletion junction
                     deleted interval removed
```

REF-left and REF-right are therefore separate native genomic contexts; their
two retained sides are not adjacent in either REF input. Only ALT-junction
contains the new left-right junction created by the deletion.

### Contact-guided candidate donor bin

**Diagram 2. Selection of the contact-guided candidate donor bin.**

As shown in Diagram 2, when the exact hijacked enhancer is unknown, the complete
donor half of ALT-junction is divided into consecutive 50-kb bins. Contact is
calculated between the target TSS +/-10 kb and every donor bin. The bin with the
highest ALT-junction contact is called the **contact-guided candidate donor
bin**, and donor H3K27ac is then measured in that same bin. FGF9 is shown as an
example.

```text
ALT-junction sequence

Target side                         Donor side
-----------------------|---------------------------------------------->
      FGF9 promoter   junction   bin1   bin2   ...   bin9      bin10
            o             |      0-50  50-100      400-450   450-524 kb
            |             |        |      |            |
            +-- contact --+--------+      |            |
            +-- contact --+---------------+            |
            +-- strongest contact ---------------------+
                                                        |
                                                        v
                                  contact-guided candidate donor bin
                                               +400-450 kb
                                                    |
                                            calculate H3K27ac
                                            in the same bin
```

Contact determines **which region is tested**, whereas the reported H3K27ac in
the contact-guided candidate donor bin is the H3K27ac signal itself.
Consequently, these two pieces of evidence are linked and should not be
described as fully independent.

## Selected tracks and biological context

One track was selected per case and modality before interpretation. The
biological context is the original study context; the other columns show the
tracks actually used by AlphaGenome and therefore make tissue mismatches
explicit.

| Case | Original biological context | RNA-seq track used | H3K27ac track used | Contact-map track used |
|---|---|---|---|---|
| FGF9 deletion | Developing craniofacial/ear-related tissue; project case without a formally recorded publication tissue | Embryonic skeletal muscle, `+` strand, ENCODE total RNA-seq | Adult skeletal muscle, ENCODE H3K27ac ChIP-seq | H1-hESC Micro-C, 4DN `4DNFI9GMP2J8` |
| EPHA4-PAX3 boundary deletion | Embryonic limb bud / limb malformation | Embryonic skeletal muscle, `-` strand, ENCODE total RNA-seq | Adult skeletal muscle, ENCODE H3K27ac ChIP-seq | H1-hESC Micro-C, 4DN `4DNFI9GMP2J8` |
| SK-N-MC-MYC deletion | SK-N-MC neuroepithelioma cells | Embryonic neural crest, `+` strand, ENCODE total RNA-seq | **NA -- no matching H3K27ac track selected** | H1-hESC Micro-C, 4DN `4DNFI9GMP2J8` |
| MNX1 AML-U4366 deletion | AML-U4366 acute myeloid leukemia cells | Adult common myeloid progenitor, ENCODE poly(A)+ RNA-seq | Adult common myeloid progenitor, ENCODE H3K27ac ChIP-seq | H1-hESC Micro-C, 4DN `4DNFI9GMP2J8` |
| RAG2-LMO2 TA01 deletion | TA01 T-cell acute lymphoblastic leukemia | Embryonic thymus, `-` strand, ENCODE poly(A)+ RNA-seq | Embryonic thymus, ENCODE H3K27ac ChIP-seq | H1-hESC Micro-C, 4DN `4DNFI9GMP2J8` |

The contact map is the same H1-hESC proxy in all five cases. It does not match
the disease tissue and should be interpreted as structural support rather than
tissue-specific validation.

## Case sources and coordinate provenance

1. **FGF9 deletion (EH01):** user-provided project case on hg38,
   `chr13:21,721,999-23,441,846` (1.720 Mb). The breakpoints were supplied with
   the original project case; no formal publication was recorded, so this case
   should not be described as independently literature-validated.
2. **EPHA4-PAX3 boundary deletion (EH02):** Lupiáñez et al., *Cell* (2015),
   “Disruptions of Topological Chromatin Domains Cause Pathogenic Rewiring of
   Gene-Enhancer Interactions” ([PMID 25959774](https://pubmed.ncbi.nlm.nih.gov/25959774/);
   DOI `10.1016/j.cell.2015.04.004`). The published hg19 interval
   `chr2:221,278,232-223,014,332` was lifted to hg38 as
   `chr2:220,413,510-222,149,613` (1.736 Mb).
3. **SK-N-MC-MYC deletion (EH03):** Wang et al., *Nature Methods* (2021),
   “Genome-wide detection of enhancer-hijacking events from chromatin
   interaction data in rearranged genomes”
   ([PMID 34092790](https://pubmed.ncbi.nlm.nih.gov/34092790/); DOI
   `10.1038/s41592-021-01164-w`). The hg38 interval
   `chr8:127,880,000-129,375,000` (1.495 Mb) is the official NeoLoopFinder
   SK-N-MC C16 deletion call and is resolution-limited by the Hi-C SV call.
4. **MNX1 AML-U4366 deletion (EH04):** Sollier et al., *Blood Cancer Discovery*
   (2025), “Enhancer Hijacking Discovery in Acute Myeloid Leukemia by Pyjacker
   Identifies MNX1 Activation via Deletion 7q”
   ([PMID 40162972](https://pubmed.ncbi.nlm.nih.gov/40162972/); DOI
   `10.1158/2643-3230.BCD-24-0278`). The reported hg19 interval
   `chr7:92,428,803-156,763,080` was lifted to hg38 as
   `chr7:92,799,489-156,970,386` (64.171 Mb).
5. **RAG2-LMO2 TA01 deletion (EH05):** “Hi-C for genome-wide detection of
   enhancer-hijacking rearrangements in routine lymphoid cancer biopsies,”
   *bioRxiv* (2025; DOI
   [`10.1101/2025.03.15.643352`](https://doi.org/10.1101/2025.03.15.643352)).
   The hg38 interval `chr11:34,190,000-36,600,000` (2.410 Mb) was inferred from
   Figure 3G at approximately 10-kb Hi-C resolution and is not
   nucleotide-resolved.

## Core comparison

| Case | Expected target effect | RNA-seq gene body, log2 ALT-junction/target-containing REF | H3K27ac (promoter log2 ALT-junction/target-containing REF; contact-guided candidate donor bin / donor baseline, percentile) | ALT-junction target-to-candidate-bin contact (bin from junction) | Core interpretation |
|---|---|---|---|---|---|
| FGF9 | FGF9 increase | **+1.375** | **+1.027**; **93.138 / 73.708, P81.8** | **0.965**, +400 to +450 kb | Concordant support across all three modalities |
| EPHA4-PAX3 | PAX3 increase | +0.093 | +0.069; 37.285 / 37.285, P54.5 | **1.164**, -400 to -350 kb | Strong contact, but weak expression and enhancer-activity support |
| SK-N-MC-MYC | MYC increase | +0.225 | NA | **1.733**, +150 to +200 kb | Strong contact with weak RNA support; H3K27ac unavailable |
| MNX1 AML-U4366 | MNX1 increase | **+7.184** | **+2.278**; **327.286 / 170.253, P100** | **0.909**, -200 to -150 kb | Strongest concordant support across all three modalities |
| RAG2-LMO2 TA01 | LMO2 increase | -0.070 | -0.059; **198.462 / 64.757, P90.9** | -0.281, 0 to +50 kb | Active donor candidate alone; target activation and contact are unsupported |

Only individual values meeting the exploratory strong-support thresholds are
shown in **bold**: RNA/promoter `log2(ALT-junction/target-containing REF) >= 1`, donor H3K27ac percentile
`>= 80`, or contact score `> 0.5`. This emphasis is not statistical
significance; no replicate-based p-values are available.

### How to interpret the numbers

- **What AlphaGenome returns:** according to the AlphaGenome output metadata
  documentation, RNA-seq is a **normalized read signal at 1-bp resolution**;
  H3K27ac is ChIP-seq **fold-change over control, summed within each 128-bp
  bin**; and contact maps are **log-fold contact frequency over the expectation
  for that genomic distance, at 2,048-bp resolution**. Thus, RNA and H3K27ac
  values are not raw read counts, while a contact value of zero means the
  distance-adjusted expectation, positive means above expectation, and negative
  means below expectation. Source: [AlphaGenome model output metadata](https://www.alphagenomedocs.com/exploring_model_metadata.html).
- **RNA-seq:** mean signal across the target gene body, reported as
  `log2(ALT-junction/target-containing REF)`. The underlying AlphaGenome values being averaged are
  normalized RNA-seq read signals. A positive ratio supports target-gene
  activation; zero means little change; a negative value argues against
  enhancer hijacking when the expected outcome is activation. For example,
  FGF9 `+1.375` corresponds to approximately `2^1.375 = 2.6-fold` higher
  normalized RNA signal.
- **Reference terms:** as illustrated in Diagram 1, the `target-containing REF`
  is the REF-left or REF-right input from
  the breakpoint side that contains the target gene. The `donor-containing
  REF` is the reference input from the other breakpoint side; it contains the
  DNA that becomes joined next to the target gene in ALT-junction.
- **H3K27ac:** the two values have different definitions. The target-promoter
  value is `log2(ALT-junction/target-containing REF)` and
  compares H3K27ac at the same target TSS +/-2 kb in ALT-junction and the
  target-containing REF. The donor value is the **absolute ALT-junction mean**, without
  division by REF, in the same contact-guided candidate donor bin defined in
  Diagram 2. The underlying values are predicted fold-change over ChIP control,
  summed per 128-bp bin; the reported number is their mean across the selected
  50-kb region. It asks whether that candidate region is acetylated after
  rearrangement, not whether acetylation increased. Its baseline is the median
  H3K27ac mean across all consecutive bins spanning that case's ALT-junction
  donor side
  (ten 50-kb bins plus the terminal remainder). `P81.8`, for example, means the
  candidate is at the 81.8th percentile within that donor side. This baseline
  is case- and track-specific; values should not be compared across tracks.
- **Target-to-candidate-bin contact:** following Diagram 2, the complete donor
  half of the 1-Mb ALT-junction input is divided into consecutive 50-kb bins.
  For each bin, the mean signed contact with the target TSS +/-10 kb is
  calculated. Each underlying AlphaGenome value
  is log-fold contact over the genomic-distance expectation; the table reports
  the highest ALT-junction target-to-candidate-bin mean and that bin's distance
  from the junction.
  Positive is more supportive than negative, but selecting the maximum is
  exploratory and must be combined with H3K27ac and RNA. A position-matched REF
  score and ALT-junction-minus-position-matched-REF delta are kept in the TSV
  as supplementary context, not as the core contact metric.
- For an activation-type enhancer-hijacking case, positive RNA, positive
  promoter/enhancer activity, and positive target-to-candidate-bin contact
  provide the most coherent support. A larger number is not automatically
  "better" in general;
  it is supportive only when its direction matches the proposed mechanism.

Complete REF-input, ALT-junction, delta, log2-ratio, bin-count, and track
metadata are in
[`core_modality_quantification.tsv`](results/enhancer_hijacking_selected_tracks/core_modality_quantification.tsv).
All tested donor bins are in
[`donor_bin_contact_scan.tsv`](results/enhancer_hijacking_selected_tracks/donor_bin_contact_scan.tsv).

## 1. FGF9 deletion

The deletion is expected to bring right-flank regulatory elements near FGF9.
RNA-seq increases by +1.375 log2. H3K27ac increases by +1.027 log2 at the
promoter. In the +400 to +450 kb contact-guided candidate donor bin, absolute
ALT-junction H3K27ac is 93.138 versus an ALT-junction donor-side median of
73.708 (P81.8), and target-to-candidate-bin contact is 0.965.

![FGF9 RNA-seq](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/RNA-seq_left_right_alt.png)

![FGF9 H3K27ac](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/H3K27ac_left_right_alt.png)

![FGF9 contact maps](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/CONTACT_MAPS_left_right_alt.png)

Following Diagram 1, the structural view below shows stitched REF-left and
REF-right contexts above and the continuous ALT-junction allele below. The
vertical dashed line is the deletion junction; in ALT-junction, points above
the purple V represent cross-junction contacts. The same convention is used in
all five structural views below. In each ALT-junction panel, the cyan outline
marks the exact contact-map pixels used for the reported
**target-to-candidate-bin contact**: target TSS +/-10 kb on one matrix axis and
the selected 50-kb contact-guided candidate donor bin on the other.

![FGF9 structural contact architecture](results/structural_contact_architecture/EH01_FGF9_deletion/REF_stitched_ALT_continuous_contact_architecture.png)

## 2. EPHA4-PAX3 boundary deletion

The deletion is expected to let EPHA4-domain enhancers contact and activate
PAX3. PAX3 RNA-seq increases by only +0.093 log2. H3K27ac changes by +0.069
log2 at the promoter. In the -400 to -350 kb contact-guided candidate donor
bin, absolute ALT-junction H3K27ac
is 37.285 versus an ALT-junction donor-side median of 37.285 (P54.5), and
target-to-candidate-bin contact is 1.164, but target activation remains weak.

![PAX3 RNA-seq](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/RNA-seq_left_right_alt.png)

![PAX3 H3K27ac](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/H3K27ac_left_right_alt.png)

![PAX3 contact maps](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/CONTACT_MAPS_left_right_alt.png)

![PAX3 structural contact architecture](results/structural_contact_architecture/EH02_EPHA4_PAX3_boundary_deletion/REF_stitched_ALT_continuous_contact_architecture.png)

## 3. SK-N-MC-MYC deletion

The deletion is expected to create a neo-loop that activates MYC. RNA-seq
increases by +0.225 log2 and target-to-candidate-bin contact is 1.733 in the
+150 to +200 kb contact-guided candidate donor bin,
but no matching H3K27ac track was selected. The missing H3K27ac result is `NA`,
not evidence of absent enhancer activity. MYC lies approximately 137-145 kb to
the left of the junction, so the right RNA-seq panel is expanded to +/-165 kb.

![MYC RNA-seq](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/RNA-seq_left_right_alt.png)

**H3K27ac: NA -- unavailable for the selected tissue criteria.**

![MYC contact maps](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CONTACT_MAPS_left_right_alt.png)

![MYC structural contact architecture](results/structural_contact_architecture/EH03_SK_N_MC_MYC_deletion/REF_stitched_ALT_continuous_contact_architecture.png)

## 4. MNX1 AML-U4366 deletion

The 7q deletion is expected to bring an active myeloid enhancer domain into the
MNX1 neighborhood. RNA-seq increases by +7.184 log2; H3K27ac increases by
+2.278 log2 at the promoter. In the -200 to -150 kb contact-guided candidate
donor bin, absolute ALT-junction H3K27ac is 327.286 versus an ALT-junction
donor-side median of 170.253 (P100), and target-to-candidate-bin contact is
0.909.
Interpretation remains limited by proxy tracks and representation of the 64-Mb
deletion as a local junction.

![MNX1 RNA-seq](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/RNA-seq_left_right_alt.png)

![MNX1 H3K27ac](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/H3K27ac_left_right_alt.png)

![MNX1 contact maps](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/CONTACT_MAPS_left_right_alt.png)

![MNX1 structural contact architecture](results/structural_contact_architecture/EH04_MNX1_AML_U4366_deletion/REF_stitched_ALT_continuous_contact_architecture.png)

## 5. RAG2-LMO2 TA01 deletion

The deletion is expected to hijack RAG-region regulatory activity and activate
LMO2. RNA-seq changes by -0.070 log2 and promoter H3K27ac by -0.059 log2. In
the 0 to +50 kb contact-guided candidate donor bin, absolute ALT-junction
H3K27ac is 198.462 versus an ALT-junction donor-side median of 64.757 (P90.9),
while target-to-candidate-bin contact remains negative (-0.281).
Donor acetylation without target contact or activation is insufficient to call
enhancer hijacking.
LMO2 lies approximately 299-331 kb to the left of the junction, so the right
RNA-seq panel is expanded to +/-351 kb.

![LMO2 RNA-seq](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/RNA-seq_left_right_alt.png)

![LMO2 H3K27ac](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/H3K27ac_left_right_alt.png)

![LMO2 contact maps](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/CONTACT_MAPS_left_right_alt.png)

![LMO2 structural contact architecture](results/structural_contact_architecture/EH05_RAG2_LMO2_TA01_deletion/REF_stitched_ALT_continuous_contact_architecture.png)

## Conclusion

FGF9 and MNX1 show concordant RNA/promoter H3K27ac increases and positive
target-to-candidate-bin contacts. EPHA4-PAX3 has a positive
target-to-candidate-bin contact but weak
target activation. SK-N-MC-MYC remains incomplete because H3K27ac is
unavailable, and RAG2-LMO2 lacks target activation and a positive
target-to-candidate-bin contact. Across all cases, the shared H1-hESC contact
map is a major proxy limitation.
