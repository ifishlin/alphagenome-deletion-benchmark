# chr13 deletion AlphaGenome comparison

This workspace contains the first AlphaGenome comparison design for the hg38
chr13 deletion:

```text
chr13:21,721,999-23,441,846
deletion length: 1,719,847 bp
```

The pipeline uses 0-based, half-open intervals internally and prepares three
AlphaGenome 1MB input sequences. AlphaGenome's supported "1MB" length is
`2^20 = 1,048,576` bp, not exactly 1,000,000 bp.

```text
REF-left     chr13:21,197,711-22,246,287
REF-right    chr13:22,917,558-23,966,134
ALT-junction chr13:21,197,711-21,721,999 + chr13:23,441,846-23,966,134
```

## Files

```text
config/chr13_deletion_alpha_genome.json
scripts/run_chr13_deletion_alphagenome.py
results/sequences/chr13_deletion_inputs.fa
results/sequences/sequence_manifest.tsv
results/annotations/genes_of_interest.tsv
results/annotations/sequence_relative_annotations.tsv
```

## Prepared Inputs

Preparation has already been run. It produced:

- `REF-left`: 1,048,576 bp
- `REF-right`: 1,048,576 bp
- `ALT-junction`: 1,048,576 bp
- GENCODE annotations for `FGF9` and `TNFRSF19`

The ALT-junction sequence was sanity checked:

- ALT first 524,288 bp matches REF-left upstream flank.
- ALT second 524,288 bp matches REF-right downstream flank.

## Run Predictions

After setting the API key:

```bash
export ALPHA_GENOME_API_KEY="..."
/Users/fish/alphagenome-env/bin/python scripts/run_chr13_deletion_alphagenome.py run
```

This writes:

```text
results/predictions/chr13_deletion_predictions.pkl
```

## Plot Results

After predictions are available:

```bash
MPLCONFIGDIR=/Volumes/Fish/Alphagenome_ear/.mplconfig \
  /Users/fish/alphagenome-env/bin/python scripts/run_chr13_deletion_alphagenome.py plot
```

Plots will be written to:

```text
results/plots/
```

Each available output track is plotted as:

1. `REF-left`
2. `REF-right`
3. `ALT-junction`
4. `ALT-junction minus REF-left`
5. `ALT-junction minus REF-right`

The plotted focus region is centered on the aligned breakpoint or artificial
ALT junction, +/- 100 kb.

## Optional Annotation Inputs

The config has placeholders for optional BED files:

```json
"optional_beds": {
  "tad_boundaries": null,
  "candidate_enhancers": null,
  "facial_morphology_snps": null
}
```

Set any of these to a BED path and rerun `prepare` before plotting.
