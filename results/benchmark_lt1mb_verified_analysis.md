# AlphaGenome analysis of six verified deletions below 1 Mb

## Interpretation rule

Enhancer hijacking/adoption requires concordant evidence that the rearrangement
creates a new regulatory context and increases the adopted target.  A deletion
that removes a known enhancer and lowers its normal target is enhancer loss,
not enhancer hijacking.  Expression direction (RNA/CAGE/PRO-cap) is primary;
chromatin and contact maps are mechanistic support.  Contact predictions are
reported cautiously because most selected contact tracks are H1-hESC Micro-C
proxies rather than disease-matched tissues.

## Results

| Case | Published mechanism | Expression result (ALT vs REF) | Regulatory/contact result | AlphaGenome conclusion |
|---|---|---|---|---|
| LMNB1 upstream deletion | enhancer adoption after boundary deletion | Brain RNA +0.046 log2; CAGE +0.239, both expected but below 0.25 threshold | DNase and CTCF at LMNB1 increase slightly; contact structure is strongly remodeled | Weak/partial support for enhancer adoption; direction is correct but expression effect is small |
| PAX6 downstream deletion | loss of downstream PAX6 enhancers | Brain RNA +0.041; CAGE +0.087, opposite to expected decrease | Eye/brain DNase and CTCF near PAX6 increase slightly; contact structure changes | Not detected; this is enhancer loss rather than hijacking and expression direction is wrong |
| FOXF1 enhancer deletion | loss of lung enhancer | Lung RNA +0.014 to +0.021; CAGE +0.007, opposite to expected decrease | ATAC/DNase decrease minimally; H3K27ac increases minimally; contact change is small | Not detected; no support for FOXF1 enhancer-loss effect or hijacking |
| DYNC1I1 enhancer deletion | loss of exonic enhancers controlling DLX5/6 | DLX5 RNA −0.330 and CAGE −0.267; DLX6 RNA −0.020 and CAGE −0.075 | DLX5 H3K27ac/CTCF decrease and contact architecture changes; DLX6 effect is weak | Detected strongly for DLX5 and weakly for DLX6; mechanism is enhancer loss, not hijacking |
| STIL–TAL1 deletion | STIL promoter adoption / fusion activating TAL1 | Thymus TAL1 RNA +2.46 to +2.62 log2 | TAL1-overlapping splice junction signal +1.48 log2 and contact structure changes | Strongly detected; best enhancer/promoter-hijacking positive case |
| FOXL2 upstream deletion | loss of FOXL2 cis-regulatory elements | Ovary RNA −0.004 to −0.010; gonad CAGE −0.003 | ATAC, DNase, H3K27ac and CTCF all decrease only minimally; contact map nearly unchanged | Directionally concordant but biologically tiny; enhancer loss not convincingly detected |

## Track handling

- Average plots use all eligible tracks after ontology, modality/marker and
  strand filtering.  Tracks from different modalities are never averaged.
- Selected plots use one track chosen before inspecting effect size: exact
  ontology first, then tissue keyword, correct H3K27ac/CTCF marker and target
  strand.  `track_selection.tsv` records the candidate count and full metadata.
- When only one eligible tissue-matched track exists, average and selected plots
  are intentionally identical.  Contact averages include 28 available tracks;
  the selected contact track is a tissue proxy and is not treated as decisive.
- PRO-cap and other absent tissue/ontology combinations are marked unavailable,
  not replaced by unrelated tissue averages.  STIL–TAL1 splice modalities are
  retained in the text summaries; only splice junctions overlapping TAL1 yielded
  a directly comparable REF/ALT endpoint.

## Output locations

- Per-track numeric summaries and REF/ALT comparisons:
  `results/benchmark_lt1mb_verified_text/`
- Aggregate result:
  `results/benchmark_lt1mb_verified_text/benchmark_summary.tsv`
- Average and selected plots plus selection records:
  `results/benchmark_lt1mb_verified_plots/case_*/`
- Reproducible plotting program:
  `scripts/plot_lt1mb_average_and_selected.py`
