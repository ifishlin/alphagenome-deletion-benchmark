# Initial AlphaGenome Interpretation Report

## Deletion and Analysis Design

This analysis examines an hg38 chr13 deletion:

```text
chr13:21,721,999-23,441,846
Deletion length: approximately 1.72 Mb
```

Because AlphaGenome can only process fixed input lengths up to `1,048,576 bp`, the full deletion cannot be submitted as one sequence. We therefore designed a local breakpoint-junction comparison.

The current analysis used three sequences:

### REF-left

```text
chr13:21,197,711-22,246,287
```

This sequence is centered on the left breakpoint, with 524,288 bp on each side.

### REF-right

```text
chr13:22,917,558-23,966,134
```

This sequence is centered on the right breakpoint, with 524,288 bp on each side.

### ALT-junction

```text
chr13:21,197,711-21,721,999
+
chr13:23,441,846-23,966,134
```

This sequence simulates the deletion allele, where the intervening 1.72 Mb region is removed and the left flank is directly joined to the right flank.

## FGF9 Position

FGF9 lies within 524 kb upstream of the left breakpoint:

```text
FGF9: chr13:21,671,073-21,704,498
Left breakpoint: chr13:21,721,999
```

Thus, FGF9 is approximately 17.5 kb upstream of the left breakpoint. FGF9 should therefore appear in `REF-left` and `ALT-junction`, but not in `REF-right`.

## Track-Level Interpretation

## Output Figures

The original five-panel comparison plots are located in:

```text
results/plots/
```

These include:

```text
RNA_SEQ_all_tracks.png
CAGE_all_tracks.png
PROCAP_all_tracks.png
ATAC_all_tracks.png
DNASE_all_tracks.png
CHIP_HISTONE_H3K27ac.png
CHIP_TF_CTCF.png
CONTACT_MAPS_all_tracks.png
```

The FGF9-focused three-panel plots are located in:

```text
results/plots/fgf9_focused/
```

These include:

```text
RNA_SEQ_all_tracks.png
CAGE_all_tracks.png
PROCAP_all_tracks.png
ATAC_all_tracks.png
DNASE_all_tracks.png
CHIP_HISTONE_H3K27ac.png
CHIP_TF_CTCF.png
```

| Profile | What It Measures | Current Interpretation |
|---|---|---|
| RNA_SEQ | Predicted RNA signal across the FGF9 gene body | No obvious ALT-specific increase in FGF9 RNA signal. |
| CAGE | Promoter / TSS-associated activity near FGF9 | No strong, consistent promoter activation is apparent. |
| PROCAP | Nascent transcription initiation near the promoter / TSS | No clear evidence of increased transcription initiation. |
| H3K27ac | Active enhancer / promoter-associated chromatin mark | Some strong signal is present on the REF-right side and remains visible in the right half of ALT-junction. |
| ATAC | Chromatin accessibility | Open chromatin signal from the right-side sequence remains visible in ALT-junction. |
| DNASE | Chromatin accessibility | Similar to ATAC, accessibility signal is present in the right-side sequence. |
| CTCF | CTCF binding / possible boundary-associated signal | Should be interpreted carefully in relation to possible boundary or insulation changes. |
| CONTACT_MAPS | Predicted chromatin contact enrichment | No obvious large-scale new TAD-like structure is apparent from the current plot, although local contact enrichment changes are visible. |

## Initial Interpretation

Across the all-track summary plots, the RNA-associated outputs do not strongly support increased FGF9 expression in the ALT allele. RNA_SEQ, CAGE, and PROCAP do not show a consistent, strong ALT-specific increase near FGF9, so this analysis does not currently support a clear FGF9 transcriptional activation signal.

The clearest observation is that the REF-right sequence contains regulatory-like signals, including H3K27ac, ATAC, and DNASE peaks, and some of these signals remain present in the right half of the ALT-junction sequence. This suggests that the deletion may bring right-side regulatory context closer to FGF9, but this alone does not prove enhancer hijacking.

For CONTACT_MAPS, the output should be interpreted as normalized contact enrichment rather than raw contact frequency. Based on the current plot, there is no strong evidence for a clear new TAD or major contact-domain restructuring, although local contact enrichment differences between ALT and REF are present.

## Limitations

This analysis is limited to `1,048,576 bp` AlphaGenome input sequences, whereas the deletion itself is approximately 1.72 Mb. Therefore, the full regulatory context of the deletion cannot be represented in one model input.

The ALT-junction sequence is an artificial linear sequence that joins the left and right deletion breakpoints. It is useful for modeling the local sequence context created by the deletion junction, but it does not fully represent the original three-dimensional genome organization.

This first-pass analysis used all available tracks summarized together. It is therefore best interpreted as a broad trend rather than a tissue- or cell-type-specific conclusion. A more phenotype-relevant analysis should focus on selected tissue or cell-type-specific tracks.

Finally, any inference about TADs, enhancer hijacking, or altered chromatin contacts remains in silico. Experimental validation with 3C, 4C, Hi-C, Capture-C, or related assays would be required to confirm chromatin-structure changes.
