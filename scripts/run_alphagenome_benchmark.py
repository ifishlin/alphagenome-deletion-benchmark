#!/usr/bin/env python3
"""Run text-only AlphaGenome predictions for configured regulatory benchmarks.

Commands:
  validate   Build every configured DNA input and verify coordinates/bases.
  run        Query AlphaGenome and write per-track TSV summaries (no plots).
  all        Validate, then run.
  aggregate  Combine completed case TSV files into cross-case text summaries.

The script deliberately refuses synthetic or operational coordinates unless
the corresponding opt-in flag is supplied.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import gc
import gzip
import json
import math
import os
from pathlib import Path
import re
from typing import Any, Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "config" / "benchmark_alphagenome_cases.json"
DEFAULT_OUTDIR = ROOT / "results" / "benchmark_text"
API_KEY_ENV = "ALPHA_GENOME_API_KEY"


@dataclasses.dataclass(frozen=True)
class FaiRecord:
    name: str
    length: int
    offset: int
    line_bases: int
    line_width: int


def import_alphagenome() -> tuple[Any, Any]:
    try:
        from alphagenome.data import genome
        from alphagenome.models import dna_client
    except ImportError as exc:
        raise SystemExit(
            "Cannot import alphagenome. Use /Users/fish/alphagenome-env/bin/python."
        ) from exc
    return genome, dna_client


def load_config(path: Path) -> dict[str, Any]:
    with path.open() as handle:
        return json.load(handle)


def read_fai(path: Path) -> dict[str, FaiRecord]:
    records: dict[str, FaiRecord] = {}
    with path.open() as handle:
        for line in handle:
            name, length, offset, line_bases, line_width, *_ = line.rstrip().split("\t")
            records[name] = FaiRecord(
                name, int(length), int(offset), int(line_bases), int(line_width)
            )
    return records


def fetch_region(fasta: Path, record: FaiRecord, start: int, end: int) -> str:
    if start < 0 or end <= start or end > record.length:
        raise ValueError(f"Invalid FASTA interval {record.name}:{start}-{end}")
    parts: list[str] = []
    pos, remaining = start, end - start
    with fasta.open("rb") as handle:
        while remaining:
            line_index, line_offset = divmod(pos, record.line_bases)
            size = min(remaining, record.line_bases - line_offset)
            handle.seek(record.offset + line_index * record.line_width + line_offset)
            parts.append(handle.read(size).decode("ascii").upper())
            pos += size
            remaining -= size
    return "".join(parts)


def build_input(
    input_spec: dict[str, Any], fasta: Path, fai: dict[str, FaiRecord]
) -> str:
    pieces = []
    relative_segments = []
    offset = 0
    for chrom, start, end in input_spec["segments"]:
        sequence = fetch_region(fasta, fai[chrom], int(start), int(end))
        pieces.append(sequence)
        relative_segments.append((chrom, int(start), int(end), offset))
        offset += len(sequence)
    result = list("".join(pieces))
    for substitution in input_spec.get("substitutions", []):
        chrom = substitution["chrom"]
        position = int(substitution["position"])
        matches = [
            rel + position - start
            for seg_chrom, start, end, rel in relative_segments
            if seg_chrom == chrom and start <= position < end
        ]
        if len(matches) != 1:
            raise ValueError(
                f"{input_spec['id']}: substitution {chrom}:{position} maps {len(matches)} times"
            )
        index = matches[0]
        expected = substitution["ref"].upper()
        if result[index] != expected:
            raise ValueError(
                f"{input_spec['id']}: expected {expected} at {chrom}:{position}, "
                f"found {result[index]}"
            )
        result[index] = substitution["alt"].upper()
    return "".join(result)


def selected_cases(config: dict[str, Any], requested: list[str] | None) -> list[dict[str, Any]]:
    cases = config["cases"]
    if not requested:
        return cases
    wanted = set(requested)
    chosen = [case for case in cases if case["id"] in wanted or case["name"] in wanted]
    found = {case["id"] for case in chosen} | {case["name"] for case in chosen}
    missing = [item for item in requested if item not in found]
    if missing:
        raise SystemExit(f"Unknown cases: {', '.join(missing)}")
    return chosen


def confidence_allowed(case: dict[str, Any], args: argparse.Namespace) -> bool:
    confidence = case["coordinate_confidence"]
    if confidence == "synthetic":
        return bool(args.allow_synthetic)
    if confidence == "operational":
        return bool(args.allow_operational)
    return True


def segment_text(input_spec: dict[str, Any]) -> str:
    return " + ".join(f"{c}:{s}-{e}" for c, s, e in input_spec["segments"])


def project_position(input_spec: dict[str, Any], chrom: str, position: int) -> int | None:
    offset = 0
    for seg_chrom, start, end in input_spec["segments"]:
        if seg_chrom == chrom and start <= position < end:
            return offset + position - start
        offset += end - start
    return None


def project_interval(
    input_spec: dict[str, Any], chrom: str, start: int, end: int
) -> list[tuple[int, int]]:
    projected = []
    offset = 0
    for seg_chrom, seg_start, seg_end in input_spec["segments"]:
        if seg_chrom == chrom:
            ov_start, ov_end = max(start, seg_start), min(end, seg_end)
            if ov_start < ov_end:
                projected.append(
                    (offset + ov_start - seg_start, offset + ov_end - seg_start)
                )
        offset += seg_end - seg_start
    return projected


def validate(config: dict[str, Any], cases: list[dict[str, Any]], outdir: Path) -> None:
    fasta = Path(config["reference_fasta"])
    fai_path = Path(str(fasta) + ".fai")
    if not fasta.exists() or not fai_path.exists():
        raise FileNotFoundError(f"Missing FASTA or index: {fasta}, {fai_path}")
    fai = read_fai(fai_path)
    expected_length = int(config["sequence_length"])
    outdir.mkdir(parents=True, exist_ok=True)
    manifest_path = outdir / "validated_inputs.tsv"
    fields = [
        "case_id", "case", "coordinate_confidence", "input_id", "kind",
        "segments", "length_bp", "n_count", "targets_present", "status",
    ]
    with manifest_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for case in cases:
            for input_spec in case["inputs"]:
                sequence = build_input(input_spec, fasta, fai)
                if len(sequence) != expected_length:
                    raise ValueError(
                        f"{case['id']} {input_spec['id']}: {len(sequence)} != {expected_length}"
                    )
                invalid = set(sequence) - set("ACGTN")
                if invalid:
                    raise ValueError(f"Invalid bases in {case['id']} {input_spec['id']}: {invalid}")
                targets_present = []
                for target in case["targets"]:
                    intervals = project_interval(
                        input_spec, target["chrom"], target["start"], target["end"]
                    )
                    covered = sum(end - start for start, end in intervals)
                    targets_present.append(
                        f"{target['name']}:{covered}/{target['end']-target['start']}bp"
                    )
                writer.writerow({
                    "case_id": case["id"], "case": case["name"],
                    "coordinate_confidence": case["coordinate_confidence"],
                    "input_id": input_spec["id"], "kind": input_spec["kind"],
                    "segments": segment_text(input_spec), "length_bp": len(sequence),
                    "n_count": sequence.count("N"),
                    "targets_present": ";".join(targets_present), "status": "OK",
                })
    print(f"Validated DNA inputs: {manifest_path}")


def metadata_text(metadata: Any, index: int) -> dict[str, str]:
    if metadata is None or len(metadata) <= index:
        return {"track_name": f"track_{index}", "ontology_curie": "", "biosample": "", "strand": ""}
    row = metadata.iloc[index]
    def first(*names: str) -> str:
        for name in names:
            if name in row.index and not (isinstance(row[name], float) and math.isnan(row[name])):
                return str(row[name])
        return ""
    return {
        "track_name": first("name", "track_name", "Assay title") or f"track_{index}",
        "ontology_curie": first("ontology_curie"),
        "biosample": first("biosample_name", "gtex_tissue", "biosample_type"),
        "strand": first("strand"),
        "assay": first("Assay title", "assay_title"),
    }


def track_selected(output_name: str, meta: dict[str, str]) -> bool:
    text = " ".join(meta.values()).lower()
    if output_name == "CHIP_HISTONE":
        return "h3k27ac" in text
    if output_name == "CHIP_TF":
        return "ctcf" in text
    return True


def bins_for_intervals(
    intervals: Iterable[tuple[int, int]], resolution: int, length: int
) -> np.ndarray:
    chunks = []
    for start, end in intervals:
        a = max(0, start // resolution)
        b = min(length, int(math.ceil(end / resolution)))
        if a < b:
            chunks.append(np.arange(a, b, dtype=int))
    return np.unique(np.concatenate(chunks)) if chunks else np.array([], dtype=int)


def summarize_track_data(
    case: dict[str, Any], input_spec: dict[str, Any], output_name: str, tdata: Any
) -> list[dict[str, Any]]:
    values = np.asarray(tdata.values, dtype=float)
    is_junction_data = hasattr(tdata, "junctions")
    resolution = 1 if is_junction_data else int(tdata.resolution)
    metadata = getattr(tdata, "metadata", None)
    rows: list[dict[str, Any]] = []
    if values.ndim < 2:
        return rows
    n_tracks = values.shape[-1]
    for track_index in range(n_tracks):
        meta = metadata_text(metadata, track_index)
        if not track_selected(output_name, meta):
            continue
        for target in case["targets"]:
            if (
                output_name in {"RNA_SEQ", "CAGE", "PROCAP", "SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS"}
                and meta["strand"] in {"+", "-"}
                and meta["strand"] != target["strand"]
            ):
                continue
            if is_junction_data:
                regions = project_interval(
                    input_spec, target["chrom"], target["start"], target["end"]
                )
                mask = []
                for junction in tdata.junctions:
                    overlaps = any(
                        int(junction.start) < end and int(junction.end) > start
                        for start, end in regions
                    )
                    mask.append(overlaps and junction.strand == target["strand"])
                selected = values[np.asarray(mask, dtype=bool), track_index]
                if selected.size == 0:
                    continue
                metric = "target_overlapping_splice_junctions"
                mean_value = float(np.nanmean(selected))
                sum_value = float(np.nansum(selected))
                n_values = int(selected.size)
            elif output_name != "CONTACT_MAPS":
                if output_name == "RNA_SEQ":
                    regions = project_interval(
                        input_spec, target["chrom"], target["start"], target["end"]
                    )
                    metric = "gene_body"
                else:
                    tss = target["start"] if target["strand"] == "+" else target["end"] - 1
                    rel = project_position(input_spec, target["chrom"], tss)
                    regions = [] if rel is None else [(rel - 250, rel + 251)]
                    metric = "tss_501bp"
                bins = bins_for_intervals(regions, resolution, values.shape[0])
                if bins.size == 0:
                    continue
                selected = values[bins, ..., track_index]
                mean_value = float(np.nanmean(selected))
                sum_value = float(np.nansum(selected))
                n_values = int(selected.size)
            else:
                tss = target["start"] if target["strand"] == "+" else target["end"] - 1
                rel = project_position(input_spec, target["chrom"], tss)
                if rel is None:
                    continue
                center = min(values.shape[0] - 1, max(0, rel // resolution))
                radius = max(1, 50_000 // resolution)
                a, b = max(0, center - radius), min(values.shape[0], center + radius + 1)
                selected = values[a:b, :, track_index]
                metric = "promoter_contact_plusminus50kb_rows"
                mean_value = float(np.nanmean(selected))
                sum_value = float(np.nansum(selected))
                n_values = int(selected.size)
            rows.append({
                "case_id": case["id"], "case": case["name"],
                "input_id": input_spec["id"], "input_kind": input_spec["kind"],
                "target": target["name"], "expected_direction": case["expected_direction"],
                "output_type": output_name, "metric": metric,
                "track_name": meta["track_name"], "ontology_curie": meta["ontology_curie"],
                "biosample": meta["biosample"], "strand": meta["strand"],
                "assay": meta.get("assay", ""), "resolution": resolution,
                "mean": mean_value, "sum": sum_value, "n_values": n_values,
            })
    return rows


SUMMARY_FIELDS = [
    "case_id", "case", "input_id", "input_kind", "target", "expected_direction",
    "output_type", "metric", "track_name", "ontology_curie", "biosample", "strand",
    "assay", "resolution", "mean", "sum", "n_values",
]
COMPARISON_FIELDS = [
    "case_id", "case", "target", "expected_direction", "output_type", "metric",
    "track_name", "ontology_curie", "biosample", "strand", "ref_input", "alt_input",
    "ref_mean", "alt_mean", "delta_mean", "log2_ratio_mean", "observed_direction",
    "direction_matches_expected",
]


def compare_rows(case: dict[str, Any], rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    keys = ["target", "output_type", "metric", "track_name", "ontology_curie", "biosample", "strand"]
    indexed: dict[tuple[Any, ...], dict[str, dict[str, Any]]] = {}
    for row in rows:
        key = tuple(row[name] for name in keys)
        indexed.setdefault(key, {})[row["input_id"]] = row
    comparisons = []
    pseudocount = 1e-6
    for key, by_input in indexed.items():
        if case["ref_input"] not in by_input or case["alt_input"] not in by_input:
            continue
        ref, alt = by_input[case["ref_input"]], by_input[case["alt_input"]]
        delta = alt["mean"] - ref["mean"]
        direction = "up" if delta > 0 else "down" if delta < 0 else "unchanged"
        comparisons.append({
            "case_id": case["id"], "case": case["name"], "target": key[0],
            "expected_direction": case["expected_direction"], "output_type": key[1],
            "metric": key[2], "track_name": key[3], "ontology_curie": key[4],
            "biosample": key[5], "strand": key[6], "ref_input": case["ref_input"],
            "alt_input": case["alt_input"], "ref_mean": ref["mean"],
            "alt_mean": alt["mean"], "delta_mean": delta,
            "log2_ratio_mean": math.log2((alt["mean"] + pseudocount) / (ref["mean"] + pseudocount)),
            "observed_direction": direction,
            "direction_matches_expected": direction == case["expected_direction"],
        })
    return comparisons


def write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def aggregate_results(outdir: Path) -> None:
    rows: list[dict[str, Any]] = []
    for path in sorted(outdir.glob("case_*/ref_alt_comparison.tsv")):
        with path.open() as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise SystemExit(f"No completed comparison TSV files found in {outdir}")
    write_tsv(outdir / "all_cases_ref_alt_comparison.tsv", rows, COMPARISON_FIELDS)
    summary_fields = [
        "case_id", "case", "expected_direction", "expression_comparisons",
        "expression_direction_matches", "rna_seq_comparisons", "rna_seq_matches",
        "cage_comparisons", "cage_matches", "strong_direction_matches_log2_ge_0.25",
        "interpretation",
    ]
    grouped: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    for row in rows:
        key = (row["case_id"], row["case"], row["expected_direction"])
        grouped.setdefault(key, []).append(row)
    summaries = []
    for (case_id, case_name, expected), case_rows in sorted(grouped.items(), key=lambda x: int(x[0][0])):
        expression = [r for r in case_rows if r["output_type"] in {"RNA_SEQ", "CAGE", "PROCAP"}]
        rna = [r for r in expression if r["output_type"] == "RNA_SEQ"]
        cage = [r for r in expression if r["output_type"] == "CAGE"]
        matches = lambda values: sum(str(r["direction_matches_expected"]).lower() == "true" for r in values)
        n_match = matches(expression)
        strong_matches = sum(
            str(r["direction_matches_expected"]).lower() == "true"
            and abs(float(r["log2_ratio_mean"])) >= 0.25
            for r in expression
        )
        if not expression:
            interpretation = "not_evaluable_no_expression_tracks"
        elif strong_matches >= 2:
            interpretation = "detected_expected_direction_at_predeclared_effect_threshold"
        elif n_match == len(expression):
            interpretation = "sign_matches_but_effect_below_predeclared_threshold"
        elif n_match == 0:
            interpretation = "no_expression_tracks_match_expected_direction"
        else:
            interpretation = "mixed_expression_direction"
        summaries.append({
            "case_id": case_id, "case": case_name, "expected_direction": expected,
            "expression_comparisons": len(expression), "expression_direction_matches": n_match,
            "rna_seq_comparisons": len(rna), "rna_seq_matches": matches(rna),
            "cage_comparisons": len(cage), "cage_matches": matches(cage),
            "strong_direction_matches_log2_ge_0.25": strong_matches,
            "interpretation": interpretation,
        })
    write_tsv(outdir / "benchmark_summary.tsv", summaries, summary_fields)
    print(f"Wrote aggregate comparison: {outdir / 'all_cases_ref_alt_comparison.tsv'}")
    print(f"Wrote benchmark summary: {outdir / 'benchmark_summary.tsv'}")


def run_case(
    model: Any, dna_client: Any, config: dict[str, Any], case: dict[str, Any],
    outputs_override: list[str] | None, outdir: Path, force: bool,
) -> None:
    fasta = Path(config["reference_fasta"])
    fai = read_fai(Path(str(fasta) + ".fai"))
    output_names = outputs_override or list(config["default_outputs"])
    for extra in case.get("extra_outputs", []):
        if extra not in output_names:
            output_names.append(extra)
    output_types = [getattr(dna_client.OutputType, name) for name in output_names]
    checkpoint_tag = "_".join(output_names)
    case_dir = outdir / f"case_{case['id']}_{case['name']}"
    case_dir.mkdir(parents=True, exist_ok=True)
    all_rows: list[dict[str, Any]] = []
    notes = [
        f"case_id\t{case['id']}", f"case\t{case['name']}",
        f"coordinate_confidence\t{case['coordinate_confidence']}",
        f"ontology_terms\t{','.join(case['ontology_terms'])}",
        f"outputs\t{','.join(output_names)}",
    ]
    for input_spec in case["inputs"]:
        checkpoint = case_dir / f"{input_spec['id']}.{checkpoint_tag}.summary.json"
        if checkpoint.exists() and not force:
            cached_rows = json.loads(checkpoint.read_text())
            all_rows.extend(cached_rows)
            notes.append(f"loaded_checkpoint\t{input_spec['id']}\t{len(cached_rows)}")
            print(f"[{case['id']}] Loaded checkpoint for {input_spec['id']}")
            continue
        sequence = build_input(input_spec, fasta, fai)
        print(f"[{case['id']}] Predicting {input_spec['id']} ({', '.join(output_names)})")
        output = model.predict_sequence(
            sequence,
            requested_outputs=output_types,
            ontology_terms=case["ontology_terms"],
        )
        input_rows: list[dict[str, Any]] = []
        for output_type in output_types:
            data = output.get(output_type)
            if data is None:
                notes.append(f"missing\t{input_spec['id']}\t{output_type.name}")
                continue
            input_rows.extend(summarize_track_data(case, input_spec, output_type.name, data))
        checkpoint.write_text(json.dumps(input_rows, ensure_ascii=False, indent=2) + "\n")
        all_rows.extend(input_rows)
        del output
        gc.collect()
    comparisons = compare_rows(case, all_rows)
    write_tsv(case_dir / "per_input_track_summary.tsv", all_rows, SUMMARY_FIELDS)
    write_tsv(case_dir / "ref_alt_comparison.tsv", comparisons, COMPARISON_FIELDS)
    primary = [r for r in comparisons if r["output_type"] in {"RNA_SEQ", "CAGE", "PROCAP"}]
    matches = sum(bool(r["direction_matches_expected"]) for r in primary)
    notes.extend([
        f"summary_rows\t{len(all_rows)}", f"comparison_rows\t{len(comparisons)}",
        f"primary_direction_matches\t{matches}/{len(primary)}",
    ])
    (case_dir / "run_report.txt").write_text("\n".join(notes) + "\n")
    print(f"[{case['id']}] Wrote text results to {case_dir}")


def run_predictions(
    config: dict[str, Any], cases: list[dict[str, Any]], args: argparse.Namespace
) -> None:
    api_key = os.environ.get(API_KEY_ENV)
    if not api_key:
        raise SystemExit(f"Missing {API_KEY_ENV}")
    _, dna_client = import_alphagenome()
    model = dna_client.create(api_key)
    metadata = model.output_metadata().concatenate()
    supported_ontologies = set(metadata["ontology_curie"].dropna().astype(str))
    args.outdir.mkdir(parents=True, exist_ok=True)
    skipped = []
    for case in cases:
        if not confidence_allowed(case, args):
            skipped.append(f"{case['id']}:{case['name']} ({case['coordinate_confidence']})")
            continue
        unsupported = sorted(set(case["ontology_terms"]) - supported_ontologies)
        if unsupported:
            raise SystemExit(
                f"Case {case['id']} has unsupported AlphaGenome ontology terms: "
                f"{', '.join(unsupported)}"
            )
        run_case(model, dna_client, config, case, args.outputs, args.outdir, args.force)
    if skipped:
        print("Skipped cases requiring explicit opt-in:")
        for item in skipped:
            print(f"  {item}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["validate", "run", "all", "aggregate"])
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument("--cases", nargs="+", help="Case IDs or exact case names")
    parser.add_argument("--outputs", nargs="+", help="Override default output types")
    parser.add_argument("--allow-operational", action="store_true")
    parser.add_argument("--allow-synthetic", action="store_true")
    parser.add_argument("--force", action="store_true", help="Ignore text checkpoints and rerun API calls")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = load_config(args.config)
    cases = selected_cases(config, args.cases)
    if args.command in {"validate", "all"}:
        validate(config, cases, args.outdir)
    if args.command in {"run", "all"}:
        run_predictions(config, cases, args)
    if args.command == "aggregate":
        aggregate_results(args.outdir)


if __name__ == "__main__":
    main()
