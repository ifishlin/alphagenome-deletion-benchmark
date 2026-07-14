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

The quantitative metrics are: mean RNA-seq signal across the target gene body;
mean H3K27ac signal at the target TSS and on the donor side of the junction; and
mean contact score between the target TSS and the donor-side junction window.
RNA-seq and H3K27ac are reported as
`log2((ALT + 1e-6)/(REF + 1e-6))`. Contact-map scores can be negative, so they
are reported as `ALT - REF`, not as log2 ratios. The donor-side window is a
common regulatory proxy and is not assumed to be the exact hijacked enhancer.

In each figure, the left panel shows the full 1-Mb input centered on the
breakpoint or ALT junction. The right panel is a target-aware zoom centered on
the same position: it uses +/-100 kb when the target gene is nearby and expands
when needed so that the complete target gene remains visible.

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

## Core comparison

| Case | Expected target effect | RNA-seq gene body, log2 ALT/REF | H3K27ac (promoter log2 ALT/REF; candidate / donor baseline, percentile) | Strongest ALT promoter-donor-bin contact (bin from junction) | Core interpretation |
|---|---|---|---|---|---|
| FGF9 | FGF9 increase | <span style="color:#1a7f37"><strong>+1.375</strong></span> | <span style="color:#1a7f37"><strong>+1.027</strong></span>; <span style="color:#1a7f37"><strong>93.138 / 73.708, P81.8</strong></span> | <span style="color:#1a7f37"><strong>0.965</strong></span>, +400 to +450 kb | Concordant support across all three modalities |
| EPHA4-PAX3 | PAX3 increase | <span style="color:#9a6700"><strong>+0.093</strong></span> | <span style="color:#9a6700"><strong>+0.069</strong></span>; <span style="color:#9a6700"><strong>37.285 / 37.285, P54.5</strong></span> | <span style="color:#1a7f37"><strong>1.164</strong></span>, -400 to -350 kb | Strong contact, but weak expression and enhancer-activity support |
| SK-N-MC-MYC | MYC increase | <span style="color:#9a6700"><strong>+0.225</strong></span> | <span style="color:#656d76"><strong>NA</strong></span> | <span style="color:#1a7f37"><strong>1.733</strong></span>, +150 to +200 kb | Strong contact with weak RNA support; H3K27ac unavailable |
| MNX1 AML-U4366 | MNX1 increase | <span style="color:#1a7f37"><strong>+7.184</strong></span> | <span style="color:#1a7f37"><strong>+2.278</strong></span>; <span style="color:#1a7f37"><strong>327.286 / 170.253, P100</strong></span> | <span style="color:#1a7f37"><strong>0.909</strong></span>, -200 to -150 kb | Strongest concordant support across all three modalities |
| RAG2-LMO2 TA01 | LMO2 increase | <span style="color:#cf222e"><strong>-0.070</strong></span> | <span style="color:#cf222e"><strong>-0.059</strong></span>; <span style="color:#1a7f37"><strong>198.462 / 64.757, P90.9</strong></span> | <span style="color:#cf222e"><strong>-0.281</strong></span>, 0 to +50 kb | Active donor candidate alone; target activation and contact are unsupported |

Color is applied to **individual numerical results only** and indicates
exploratory support strength, not statistical significance:
<span style="color:#1a7f37"><strong>green</strong></span> = strong/supportive;
<span style="color:#9a6700"><strong>amber</strong></span> = weak, borderline, or incomplete;
<span style="color:#cf222e"><strong>red</strong></span> = opposite to the expected
activation mechanism; <span style="color:#656d76"><strong>gray</strong></span> =
unavailable. The labels combine effect
direction and within-case baselines; no replicate-based p-values are available.
For reproducibility, green was assigned to RNA/promoter `log2(ALT/REF) >= 1`,
donor H3K27ac percentile `>= 80`, or contact score `> 0.5`; smaller positive
RNA/promoter effects and donor percentiles below 80 are yellow; values at or
below zero are red when activation is expected.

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
  `log2(ALT/REF)`. The underlying AlphaGenome values being averaged are
  normalized RNA-seq read signals. A positive ratio supports target-gene
  activation; zero means little change; a negative value argues against
  enhancer hijacking when the expected outcome is activation. For example,
  FGF9 `+1.375` corresponds to approximately `2^1.375 = 2.6-fold` higher
  normalized RNA signal.
- **Reference terms:** the `target-containing REF` is the reference input from
  the breakpoint side that contains the target gene. The `donor-containing
  REF` is the reference input from the other breakpoint side; it contains the
  DNA that becomes joined next to the target gene in ALT.
- **H3K27ac:** the two values have different definitions. The target-promoter
  value is `log2(ALT/REF)` and
  compares H3K27ac at the same target TSS +/-2 kb in ALT and the
  target-containing REF. The donor value is the **absolute ALT mean**, without
  division by REF, in the same 50-kb donor bin selected by maximum target
  contact. The underlying values are predicted fold-change over ChIP control,
  summed per 128-bp bin; the reported number is their mean across the selected
  50-kb region. It asks whether that candidate region is acetylated after
  rearrangement, not whether acetylation increased. Its baseline is the median
  H3K27ac mean across all consecutive bins spanning that case's ALT donor side
  (ten 50-kb bins plus the terminal remainder). `P81.8`, for example, means the
  candidate is at the 81.8th percentile within that donor side. This baseline
  is case- and track-specific; values should not be compared across tracks.
- **Promoter-to-donor contact:** the complete donor half of the 1-Mb ALT input
  is divided into consecutive 50-kb bins. For each bin, the mean signed contact
  with the target TSS +/-10 kb is calculated. Each underlying AlphaGenome value
  is log-fold contact over the genomic-distance expectation; the table reports
  the highest ALT target-to-bin mean and that bin's distance from the junction.
  Positive is more supportive than negative, but selecting the maximum is
  exploratory and must be combined with H3K27ac and RNA. A position-matched REF
  score and ALT-REF delta are kept in the TSV as supplementary context, not as
  the core contact metric.
- For an activation-type enhancer-hijacking case, positive RNA, positive
  promoter/enhancer activity, and positive contact change provide the most
  coherent support. A larger number is not automatically "better" in general;
  it is supportive only when its direction matches the proposed mechanism.

Complete REF, ALT, delta, log2-ratio, bin-count, and track metadata are in
[`core_modality_quantification.tsv`](results/enhancer_hijacking_selected_tracks/core_modality_quantification.tsv).
All tested donor bins are in
[`donor_bin_contact_scan.tsv`](results/enhancer_hijacking_selected_tracks/donor_bin_contact_scan.tsv).

## 1. FGF9 deletion

The deletion is expected to bring right-flank regulatory elements near FGF9.
RNA-seq increases by +1.375 log2. H3K27ac increases by +1.027 log2 at the
promoter. In the +400 to +450 kb donor bin, absolute ALT H3K27ac is 93.138
versus a donor-side median of 73.708 (P81.8), and contact is 0.965.

![FGF9 RNA-seq](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/RNA-seq_left_right_alt.png)

![FGF9 H3K27ac](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/H3K27ac_left_right_alt.png)

![FGF9 contact maps](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/CONTACT_MAPS_left_right_alt.png)

## 2. EPHA4-PAX3 boundary deletion

The deletion is expected to let EPHA4-domain enhancers contact and activate
PAX3. PAX3 RNA-seq increases by only +0.093 log2. H3K27ac changes by +0.069
log2 at the promoter. In the -400 to -350 kb donor bin, absolute ALT H3K27ac
is 37.285 versus a donor-side median of 37.285 (P54.5), and contact is 1.164,
but target activation remains weak.

![PAX3 RNA-seq](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/RNA-seq_left_right_alt.png)

![PAX3 H3K27ac](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/H3K27ac_left_right_alt.png)

![PAX3 contact maps](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/CONTACT_MAPS_left_right_alt.png)

## 3. SK-N-MC-MYC deletion

The deletion is expected to create a neo-loop that activates MYC. RNA-seq
increases by +0.225 log2 and the strongest promoter-to-right-donor-bin contact
is 1.733 at +150 to +200 kb,
but no matching H3K27ac track was selected. The missing H3K27ac result is `NA`,
not evidence of absent enhancer activity. MYC lies approximately 137-145 kb to
the left of the junction, so the right RNA-seq panel is expanded to +/-165 kb.

![MYC RNA-seq](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/RNA-seq_left_right_alt.png)

**H3K27ac: NA -- unavailable for the selected tissue criteria.**

![MYC contact maps](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CONTACT_MAPS_left_right_alt.png)

## 4. MNX1 AML-U4366 deletion

The 7q deletion is expected to bring an active myeloid enhancer domain into the
MNX1 neighborhood. RNA-seq increases by +7.184 log2; H3K27ac increases by
+2.278 log2 at the promoter. In the -200 to -150 kb donor bin, absolute ALT
H3K27ac is 327.286 versus a donor-side median of 170.253 (P100), and contact
is 0.909.
Interpretation remains limited by proxy tracks and representation of the 64-Mb
deletion as a local junction.

![MNX1 RNA-seq](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/RNA-seq_left_right_alt.png)

![MNX1 H3K27ac](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/H3K27ac_left_right_alt.png)

![MNX1 contact maps](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/CONTACT_MAPS_left_right_alt.png)

## 5. RAG2-LMO2 TA01 deletion

The deletion is expected to hijack RAG-region regulatory activity and activate
LMO2. RNA-seq changes by -0.070 log2 and promoter H3K27ac by -0.059 log2, while
absolute ALT H3K27ac in the selected 0 to +50 kb donor bin is 198.462 versus a
donor-side median of 64.757 (P90.9). Its contact is still negative (-0.281).
Donor acetylation without target contact or activation is insufficient to call
enhancer hijacking.
LMO2 lies approximately 299-331 kb to the left of the junction, so the right
RNA-seq panel is expanded to +/-351 kb.

![LMO2 RNA-seq](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/RNA-seq_left_right_alt.png)

![LMO2 H3K27ac](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/H3K27ac_left_right_alt.png)

![LMO2 contact maps](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/CONTACT_MAPS_left_right_alt.png)

## Conclusion

FGF9 and MNX1 show concordant RNA/promoter H3K27ac increases and positive
distal donor-bin contacts. EPHA4-PAX3 has a positive distal contact but weak
target activation. SK-N-MC-MYC remains incomplete because H3K27ac is
unavailable, and RAG2-LMO2 lacks target activation and a positive donor-bin
contact. Across all cases, the shared H1-hESC contact map is a major proxy
limitation.
