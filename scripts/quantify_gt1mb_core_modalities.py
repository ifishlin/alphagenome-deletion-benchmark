#!/usr/bin/env python3
"""Quantify RNA, H3K27ac, and promoter-to-junction contact for EH01-EH05."""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_new_hijacking_cases_complete as base
import plot_hijacking_selected_tracks as selected
from run_alphagenome_benchmark import API_KEY_ENV, build_input, import_alphagenome, read_fai


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "config/enhancer_hijacking_gt1mb_inputs.tsv"
OUT = ROOT / "results/enhancer_hijacking_selected_tracks/core_modality_quantification.tsv"
REF_INPUT = {
    "EH01": "REF-left",
    "EH02": "REF-right",
    "EH03": "REF-left",
    "EH04": "REF-right",
    "EH05": "REF-left",
}
DONOR_SIDE = {
    "EH01": "right",
    "EH02": "left",
    "EH03": "right",
    "EH04": "left",
    "EH05": "right",
}
DONOR_REF_INPUT = {
    "EH01": "REF-right",
    "EH02": "REF-left",
    "EH03": "REF-right",
    "EH04": "REF-left",
    "EH05": "REF-right",
}
PSEUDOCOUNT = 1e-6


def projected_interval(spec: dict, chrom: str, start: int, end: int) -> tuple[int, int] | None:
    """Project a genomic half-open interval fully contained in one input segment."""
    a = base.project(spec, chrom, start)
    b = base.project(spec, chrom, end - 1)
    if a is None or b is None:
        return None
    return min(a, b), max(a, b) + 1


def vector_mean(signal: np.ndarray, resolution: int, interval: tuple[int, int]) -> tuple[float, int]:
    lo = max(0, interval[0] // resolution)
    hi = min(signal.shape[0], math.ceil(interval[1] / resolution))
    values = signal[lo:hi]
    return float(np.nanmean(values)), int(values.size)


def matrix_rect_mean(
    matrix: np.ndarray,
    resolution: int,
    rows: tuple[int, int],
    cols: tuple[int, int],
) -> tuple[float, int]:
    r0 = max(0, rows[0] // resolution)
    r1 = min(matrix.shape[0], math.ceil(rows[1] / resolution))
    c0 = max(0, cols[0] // resolution)
    c1 = min(matrix.shape[1], math.ceil(cols[1] / resolution))
    values = matrix[r0:r1, c0:c1]
    return float(np.nanmean(values)), int(values.size)


def add_comparison(rows: list[dict], case: dict, modality: str, metric: str,
                   ref_input: str, ref_value: float, alt_value: float,
                   n_ref: int, n_alt: int, track: str, region_definition: str) -> None:
    log2_ratio = ""
    if modality != "Contact map":
        log2_ratio = math.log2((alt_value + PSEUDOCOUNT) / (ref_value + PSEUDOCOUNT))
    rows.append({
        "case_id": case["case_id"],
        "case": case["case_name"],
        "target": case["target_gene"],
        "modality": modality,
        "metric": metric,
        "region_definition": region_definition,
        "ref_input": ref_input,
        "alt_input": "ALT-junction",
        "ref_mean": ref_value,
        "alt_mean": alt_value,
        "delta_mean": alt_value - ref_value,
        "log2_ratio_mean": log2_ratio,
        "n_values_ref": n_ref,
        "n_values_alt": n_alt,
        "track": track,
    })


def main() -> None:
    key = os.environ.get(API_KEY_ENV)
    if not key:
        raise SystemExit(f"Missing {API_KEY_ENV}")
    cases = list(csv.DictReader(INPUT.open(), delimiter="\t"))
    fai = read_fai(Path(str(base.FASTA) + ".fai"))
    _, dc = import_alphagenome()
    model = dc.create(key)
    output_rows: list[dict] = []

    for case in cases:
        cid = case["case_id"]
        specs = {name: base.spec(case, name) for name in ("REF-left", "REF-right", "ALT-junction")}
        ref_name = REF_INPUT[cid]
        donor_ref_name = DONOR_REF_INPUT[cid]
        needed = ("REF-left", "REF-right", "ALT-junction")
        sequences = {name: build_input(specs[name], base.FASTA, fai) for name in needed}
        terms = selected.DETAIL[cid]["ontology"]

        predictions = {}
        for name in needed:
            print(cid, "RNA/H3K27ac", name, flush=True)
            predictions[name] = model.predict_sequence(
                sequences[name],
                requested_outputs=[dc.OutputType.RNA_SEQ, dc.OutputType.CHIP_HISTONE],
                ontology_terms=terms,
            )

        # Select exactly the same tissue/strand tracks as the plotting workflow.
        rna_ref = predictions[ref_name].get(dc.OutputType.RNA_SEQ)
        rna_selection = selected.choose(rna_ref, cid, "RNA_SEQ")
        if rna_selection is None:
            raise RuntimeError(f"{cid}: RNA-seq track unavailable")
        rna_values = {}
        for name in (ref_name, "ALT-junction"):
            data = predictions[name].get(dc.OutputType.RNA_SEQ)
            signal, resolution, _ = selected.signal(data, rna_selection)
            gene_start, gene_end = selected.DETAIL[cid]["gene_span"]
            interval = projected_interval(specs[name], case["chrom"], gene_start, gene_end)
            if interval is None:
                raise RuntimeError(f"{cid}: target is not fully present in {name}")
            rna_values[name] = vector_mean(signal, resolution, interval)
        add_comparison(
            output_rows, case, "RNA-seq", "target_gene_body_mean", ref_name,
            rna_values[ref_name][0], rna_values["ALT-junction"][0],
            rna_values[ref_name][1], rna_values["ALT-junction"][1],
            rna_selection["metadata"],
            "mean selected-track signal across the full target gene body",
        )

        h3_ref = predictions[ref_name].get(dc.OutputType.CHIP_HISTONE)
        h3_selection = selected.choose(h3_ref, cid, "CHIP_HISTONE")
        if h3_selection is not None:
            donor_interval = ((524_288, 524_288 + 50_000) if DONOR_SIDE[cid] == "right"
                              else (524_288 - 50_000, 524_288))
            promoter_values = {}
            for name in (ref_name, "ALT-junction"):
                data = predictions[name].get(dc.OutputType.CHIP_HISTONE)
                signal, resolution, _ = selected.signal(data, h3_selection)
                detail = selected.DETAIL[cid]
                tss_genomic = detail["gene_span"][0] if detail["strand"] == "+" else detail["gene_span"][1] - 1
                tss = base.project(specs[name], case["chrom"], tss_genomic)
                if tss is None:
                    raise RuntimeError(f"{cid}: TSS is not present in {name}")
                promoter_values[name] = vector_mean(signal, resolution, (tss - 2_000, tss + 2_001))
            add_comparison(
                output_rows, case, "H3K27ac", "target_promoter_plusminus2kb_mean", ref_name,
                promoter_values[ref_name][0], promoter_values["ALT-junction"][0],
                promoter_values[ref_name][1], promoter_values["ALT-junction"][1],
                h3_selection["metadata"],
                "mean selected-track H3K27ac at target TSS +/-2 kb; ALT compared with target-containing REF",
            )

            donor_values = {}
            for name in (donor_ref_name, "ALT-junction"):
                data = predictions[name].get(dc.OutputType.CHIP_HISTONE)
                signal, resolution, _ = selected.signal(data, h3_selection)
                donor_values[name] = vector_mean(signal, resolution, donor_interval)
            add_comparison(
                output_rows, case, "H3K27ac",
                f"donor_{DONOR_SIDE[cid]}_junction_0to50kb_mean", donor_ref_name,
                donor_values[donor_ref_name][0], donor_values["ALT-junction"][0],
                donor_values[donor_ref_name][1], donor_values["ALT-junction"][1],
                h3_selection["metadata"],
                f"mean selected-track H3K27ac for the same donor genomic flank in donor-containing REF and ALT; "
                + ("junction 0 to +50 kb" if DONOR_SIDE[cid] == "right" else "junction -50 to 0 kb"),
            )

        contacts = {}
        contact_selection = None
        for name in (ref_name, "ALT-junction"):
            print(cid, "contact", name, flush=True)
            result = model.predict_sequence(
                sequences[name], requested_outputs=[dc.OutputType.CONTACT_MAPS], ontology_terms=None
            ).get(dc.OutputType.CONTACT_MAPS)
            if contact_selection is None:
                contact_selection = selected.choose(result, cid, "CONTACT_MAPS")
            matrix = np.asarray(result.values[..., contact_selection["index"]], dtype=float)
            while matrix.ndim > 2:
                matrix = np.nanmean(matrix, axis=-1)
            contacts[name] = (matrix, int(result.resolution))

        contact_values = {}
        donor_interval = ((524_288, 524_288 + 50_000) if DONOR_SIDE[cid] == "right"
                          else (524_288 - 50_000, 524_288))
        for name in (ref_name, "ALT-junction"):
            detail = selected.DETAIL[cid]
            tss_genomic = detail["gene_span"][0] if detail["strand"] == "+" else detail["gene_span"][1] - 1
            tss = base.project(specs[name], case["chrom"], tss_genomic)
            matrix, resolution = contacts[name]
            contact_values[name] = matrix_rect_mean(
                matrix, resolution,
                (tss - 10_000, tss + 10_001),
                donor_interval,
            )
        add_comparison(
            output_rows, case, "Contact map",
            f"target_promoter_plusminus10kb_to_donor_{DONOR_SIDE[cid]}_junction_0to50kb_mean",
            ref_name, contact_values[ref_name][0], contact_values["ALT-junction"][0],
            contact_values[ref_name][1], contact_values["ALT-junction"][1],
            contact_selection["metadata"],
            "mean signed contact score between target TSS +/-10 kb and junction "
            + ("right side 0 to +50 kb" if DONOR_SIDE[cid] == "right" else "left side -50 to 0 kb")
            + "; ALT is compared with a position-matched local window in target-containing REF because target and donor are not together in either REF 1-Mb input",
        )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fields = list(output_rows[0])
    with OUT.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(output_rows)
    print(OUT, flush=True)


if __name__ == "__main__":
    main()
