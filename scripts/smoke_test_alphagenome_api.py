#!/usr/bin/env python3
"""Minimal AlphaGenome API smoke test.

Uses a synthetic 16,384 bp sequence and requests RNA_SEQ only. The API key is
read from ALPHA_GENOME_API_KEY and is never printed.
"""

from __future__ import annotations

import os

from alphagenome.models import dna_client


def main() -> None:
    api_key = os.environ.get("ALPHA_GENOME_API_KEY")
    if not api_key:
        raise SystemExit("Missing ALPHA_GENOME_API_KEY")

    model = dna_client.create(api_key)
    sequence = "ACGT" * 4096
    output = model.predict_sequence(
        sequence,
        requested_outputs=[dna_client.OutputType.RNA_SEQ],
        ontology_terms=None,
    )
    if output.rna_seq is None:
        raise SystemExit("RNA_SEQ was not returned")
    print("AlphaGenome API smoke test OK")
    print(f"RNA_SEQ values shape: {output.rna_seq.values.shape}")
    print(f"RNA_SEQ resolution: {output.rna_seq.resolution}")
    print(f"RNA_SEQ tracks: {len(output.rna_seq.metadata)}")


if __name__ == "__main__":
    main()
