# Enhancer-hijacking deletions over 1 Mb

`enhancer_hijacking_gt1mb_inputs.tsv` uses GRCh38/hg38 and zero-based, half-open intervals.

Each case defines three 1,048,576-bp AlphaGenome inputs:

- `REF-left`: `chrom:ref_left_start-ref_left_end`
- `REF-right`: `chrom:ref_right_start-ref_right_end`
- `ALT-junction`: concatenate `chrom:alt_left_start-alt_left_end` and `chrom:alt_right_start-alt_right_end`

The deletion interval is `[deletion_start, deletion_end)`. `coordinate_confidence` must be retained in downstream reports: MYC and LMO2 are Hi-C-resolution operational breakpoints, while PAX3 and MNX1 were lifted from hg19 with the UCSC `hg19ToHg38.over.chain.gz` chain.

Source fields distinguish the biological claim from the coordinate derivation:

- `primary_citation`, `pmid_or_doi`, and `primary_source_url`: publication supporting the enhancer-hijacking mechanism.
- `coordinate_provenance` and `coordinate_source_url`: exact origin and conversion of the breakpoints used by the program.
- EH01/FGF9 remains marked `user-provided` because its formal publication was not recorded in the project materials reviewed here.
