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

| Case | Expected target effect | RNA-seq gene body, log2 ALT/REF | H3K27ac, log2 ALT/REF (promoter; junction proxy) | Promoter-junction contact, ALT-REF | Core interpretation |
|---|---|---|---|---|---|
| FGF9 | FGF9 increase | **+1.375** | **+1.027; -0.213** | -0.0843 | Strong RNA/promoter activation, but donor H3K27ac and the selected contact summary do not increase |
| EPHA4-PAX3 | PAX3 increase | **+0.093** | **+0.069; +0.018** | -0.3098 | Weak RNA/promoter/donor changes and decreased contact; not convincing in the core metrics |
| SK-N-MC-MYC | MYC increase | **+0.225** | **NA** | -0.2504 | Weak RNA increase; enhancer activity cannot be evaluated with H3K27ac |
| MNX1 AML-U4366 | MNX1 increase | **+7.184** | **+2.278; -1.158** | -0.0283 | Strong RNA/promoter activation, but donor H3K27ac decreases and contact is nearly unchanged |
| RAG2-LMO2 TA01 | LMO2 increase | **-0.070** | **-0.059; -1.140** | +0.3109 | Increased contact without LMO2 RNA, promoter activation, or maintained donor H3K27ac; not convincingly detected |

### How to interpret the numbers

- **RNA-seq:** mean signal across the target gene body, reported as
  `log2(ALT/REF)`. A positive value supports target-gene activation; zero means
  little change; a negative value argues against enhancer hijacking when the
  expected outcome is activation. For example, FGF9 `+1.375` corresponds to
  approximately `2^1.375 = 2.6-fold` higher RNA signal.
- **Reference terms:** the `target-containing REF` is the reference input from
  the breakpoint side that contains the target gene. The `donor-containing
  REF` is the reference input from the other breakpoint side; it contains the
  DNA that becomes joined next to the target gene in ALT.
- **H3K27ac:** two `log2(ALT/REF)` values are shown as
  `target promoter; donor-side junction proxy`. The target-promoter value
  compares H3K27ac at the same target TSS +/-2 kb in ALT and the
  target-containing REF. The donor value compares the same 50-kb donor DNA
  segment in ALT and the donor-containing REF. This segment is the first 50 kb
  of donor sequence immediately next to the junction; position 0 is the joined
  breakpoint in ALT. Positive promoter signal supports target-promoter
  activation. For the donor segment, a positive value means increased H3K27ac
  after rearrangement and a negative value means decreased H3K27ac. Enhancer
  hijacking does not require an increase if the donor enhancer was already
  active, and this 50-kb segment is only a proxy unless the exact enhancer is
  known. FGF9 `+1.027; -0.213` means approximately 2.0-fold promoter increase
  and 0.86-fold donor-side signal.
- **Promoter-to-donor contact:** mean signed contact-map score between target
  TSS +/-10 kb and the same case-specific donor-side 50-kb interval defined
  above. Because target and donor are not together in either REF 1-Mb input,
  ALT is compared with the position-matched local window in the target-containing
  REF, not with the same target-donor pair. The reported value is `ALT - REF`:
  positive means stronger than this local baseline, zero means unchanged, and
  negative means weaker. It is not a log2 fold change or a direct pre/post
  measurement of the identical pair. FGF9 `-0.0843` indicates weaker predicted
  contact than this baseline.
- For an activation-type enhancer-hijacking case, positive RNA, positive
  promoter/enhancer activity, and positive contact change provide the most
  coherent support. A larger number is not automatically "better" in general;
  it is supportive only when its direction matches the proposed mechanism.

Complete REF, ALT, delta, log2-ratio, bin-count, and track metadata are in
[`core_modality_quantification.tsv`](results/enhancer_hijacking_selected_tracks/core_modality_quantification.tsv).

## 1. FGF9 deletion

The deletion is expected to bring right-flank regulatory elements near FGF9.
RNA-seq increases by +1.375 log2. H3K27ac increases by +1.027 log2 at the
promoter and changes by -0.213 log2 in the right-side donor proxy
(`0 to +50 kb`, compared with REF-right), while
the promoter-to-donor contact summary changes by -0.0843.

![FGF9 RNA-seq](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/RNA-seq_left_right_alt.png)

![FGF9 H3K27ac](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/H3K27ac_left_right_alt.png)

![FGF9 contact maps](results/enhancer_hijacking_selected_tracks/EH01_FGF9_deletion/CONTACT_MAPS_left_right_alt.png)

## 2. EPHA4-PAX3 boundary deletion

The deletion is expected to let EPHA4-domain enhancers contact and activate
PAX3. PAX3 RNA-seq increases by only +0.093 log2. H3K27ac changes by +0.069
log2 at the promoter and +0.018 log2 in the left-side donor proxy
(`-50 to 0 kb`, compared with REF-left); the promoter-to-donor contact summary
changes by -0.3098.
These core metrics do not show convincing activation.

![PAX3 RNA-seq](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/RNA-seq_left_right_alt.png)

![PAX3 H3K27ac](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/H3K27ac_left_right_alt.png)

![PAX3 contact maps](results/enhancer_hijacking_selected_tracks/EH02_EPHA4_PAX3_boundary_deletion/CONTACT_MAPS_left_right_alt.png)

## 3. SK-N-MC-MYC deletion

The deletion is expected to create a neo-loop that activates MYC. RNA-seq
increases by +0.225 log2 and the promoter-to-right-donor (`0 to +50 kb`)
contact summary changes by -0.2504,
but no matching H3K27ac track was selected. The missing H3K27ac result is `NA`,
not evidence of absent enhancer activity. MYC lies approximately 137-145 kb to
the left of the junction, so the right RNA-seq panel is expanded to +/-165 kb.

![MYC RNA-seq](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/RNA-seq_left_right_alt.png)

**H3K27ac: NA -- unavailable for the selected tissue criteria.**

![MYC contact maps](results/enhancer_hijacking_selected_tracks/EH03_SK_N_MC_MYC_deletion/CONTACT_MAPS_left_right_alt.png)

## 4. MNX1 AML-U4366 deletion

The 7q deletion is expected to bring an active myeloid enhancer domain into the
MNX1 neighborhood. RNA-seq increases by +7.184 log2; H3K27ac increases by
+2.278 log2 at the promoter and changes by -1.158 log2 in the left-side donor
proxy (`-50 to 0 kb`, compared with REF-left). The promoter-to-donor contact
summary changes by -0.0283.
Interpretation remains limited by proxy tracks and representation of the 64-Mb
deletion as a local junction.

![MNX1 RNA-seq](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/RNA-seq_left_right_alt.png)

![MNX1 H3K27ac](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/H3K27ac_left_right_alt.png)

![MNX1 contact maps](results/enhancer_hijacking_selected_tracks/EH04_MNX1_AML_U4366_deletion/CONTACT_MAPS_left_right_alt.png)

## 5. RAG2-LMO2 TA01 deletion

The deletion is expected to hijack RAG-region regulatory activity and activate
LMO2. RNA-seq changes by -0.070 log2 and promoter H3K27ac by -0.059 log2, while
right-side donor-proxy (`0 to +50 kb`, compared with REF-right) H3K27ac changes
by -1.140 log2 and the promoter-to-donor contact summary by +0.3109. Contact
change without target activation is insufficient to call enhancer hijacking.
LMO2 lies approximately 299-331 kb to the left of the junction, so the right
RNA-seq panel is expanded to +/-351 kb.

![LMO2 RNA-seq](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/RNA-seq_left_right_alt.png)

![LMO2 H3K27ac](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/H3K27ac_left_right_alt.png)

![LMO2 contact maps](results/enhancer_hijacking_selected_tracks/EH05_RAG2_LMO2_TA01_deletion/CONTACT_MAPS_left_right_alt.png)

## Conclusion

FGF9 and MNX1 show concordant RNA and promoter H3K27ac increases, although
neither has increased donor-side H3K27ac or an increased value in the selected
promoter-to-donor contact summary.
EPHA4-PAX3 is weak, SK-N-MC-MYC remains incomplete because H3K27ac is
unavailable, and RAG2-LMO2 lacks target activation. Across all cases, the
shared H1-hESC contact map is a major proxy limitation.
