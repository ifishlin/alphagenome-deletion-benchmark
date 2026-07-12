# AlphaGenome deletion benchmark

This repository evaluates whether AlphaGenome recapitulates experimentally
reported regulatory effects of structural deletions, with emphasis on enhancer
hijacking, promoter adoption, TAD-boundary disruption, and enhancer loss.

## Benchmark scope

- Five enhancer-hijacking deletions larger than 1 Mb are modeled with
  breakpoint-centered synthetic junctions.
- Six sequence-resolved deletions below 1 Mb use verified patient/family
  alleles and target-preserving REF/ALT designs.
- RNA-seq and CAGE are the primary target-gene endpoints. Available ATAC,
  DNase, H3K27ac, CTCF, contact-map, PRO-cap, and splicing outputs provide
  mechanistic support.
- Both ontology-filtered eligible-track averages and one pre-rule-selected
  track are reported. Track-selection metadata are stored with the figures.

## Main results

- [Full illustrated report](ALPHAGENOME_DELETION_REPORT.md)
- [All-case summary](results/all_deletion_cases_summary.md)
- [Verified <1-Mb analysis](results/benchmark_lt1mb_verified_analysis.md)
- [Final >1-Mb track-selection rules](config/enhancer_hijacking_final_track_selection.md)
- [Window-design methods](notes_window_design_strategies.md)

The clearest positive predictions are FGF9 enhancer hijacking, MNX1 enhancer
hijacking, and STIL-TAL1 promoter adoption. Structural changes without a
paper-concordant target-gene expression effect are not called successful
enhancer hijacking.

## Reproducible inputs

- `config/enhancer_hijacking_gt1mb_inputs.tsv`: five >1-Mb deletion alleles.
- `config/benchmark_lt1mb_verified_inputs.tsv`: six verified <1-Mb alleles.
- `config/benchmark_alphagenome_cases.json`: executable benchmark definition.
- All genomic intervals are hg38, 0-based, half-open unless a source field
  explicitly records the publication's original assembly.

## Programs

- `scripts/run_alphagenome_benchmark.py`: validate DNA inputs, query all
  configured modalities, and write per-track numeric summaries.
- `scripts/plot_lt1mb_average_and_selected.py`: create average-track and
  selected-track figures for verified <1-Mb deletions.
- `scripts/plot_hijacking_selected_tracks.py`: create selected-track figures
  for >1-Mb enhancer-hijacking cases.
- AlphaGenome credentials must be supplied only through the
  `ALPHA_GENOME_API_KEY` environment variable and are never committed.

## Result directories

- `results/enhancer_hijacking_selected_tracks/`: >1-Mb selected-track figures.
- `results/enhancer_hijacking_gt1mb_plots/`: >1-Mb average-track figures.
- `results/benchmark_lt1mb_verified_plots/`: <1-Mb average and selected figures.
- `results/benchmark_lt1mb_verified_text/`: numeric REF/ALT comparisons.

Large raw prediction tensors and regenerable FASTA inputs are intentionally
excluded from Git.
