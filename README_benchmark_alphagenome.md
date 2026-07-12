# Text-only AlphaGenome benchmark runner

The benchmark runner reads `config/benchmark_alphagenome_cases.json`, builds
the configured GRCh38 REF/ALT sequences, queries AlphaGenome, and writes TSV and
plain-text summaries. It does not draw plots or save the full prediction arrays.

## 1. Validate all DNA inputs without using the API

```bash
/Users/fish/alphagenome-env/bin/python \
  scripts/run_alphagenome_benchmark.py validate
```

The validation manifest is written to:

```text
results/benchmark_text/validated_inputs.tsv
```

## 2. Run the APOL4 positive control first

```bash
export ALPHA_GENOME_API_KEY="..."
/Users/fish/alphagenome-env/bin/python \
  scripts/run_alphagenome_benchmark.py run \
  --cases 9 \
  --outputs RNA_SEQ CAGE SPLICE_SITES SPLICE_SITE_USAGE SPLICE_JUNCTIONS
```

## 3. Run cases with exact or lifted-exact coordinates

Without opt-in flags, the runner executes cases 1, 4, 5, and 9 and skips cases
whose coordinates are marked operational or synthetic.

```bash
/Users/fish/alphagenome-env/bin/python \
  scripts/run_alphagenome_benchmark.py run
```

## 4. Include provisional operational cases

```bash
/Users/fish/alphagenome-env/bin/python \
  scripts/run_alphagenome_benchmark.py run \
  --allow-operational
```

The synthetic STIL-TAL1 interval requires the separate `--allow-synthetic`
flag. It must not be counted as a literature-validated benchmark allele until
it is replaced by sequence-resolved patient breakpoints.

## Text outputs

Each case receives a directory under `results/benchmark_text/` containing:

- `per_input_track_summary.tsv`: REF and ALT values per target and track.
- `ref_alt_comparison.tsv`: ALT minus REF, log2 ratio, observed direction, and
  whether the direction agrees with the paper.
- `run_report.txt`: coordinate status, requested ontology/output types,
  missing outputs, and a compact direction-match count.
- `*.summary.json`: resumable text checkpoints. Existing checkpoints prevent
  repeated API calls; use `--force` only when a deliberate rerun is needed.

By default the program requests expression, promoter, accessibility, histone,
CTCF, and contact-map outputs. Use `--outputs` for a smaller first pass.
