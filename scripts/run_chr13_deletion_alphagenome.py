#!/usr/bin/env python3
"""AlphaGenome chr13 deletion junction comparison pipeline.

This pipeline prepares and optionally runs the first AlphaGenome comparison for
the hg38 chr13 deletion chr13:21,721,999-23,441,846.

Coordinate convention:
  All internal intervals are 0-based, half-open [start, end). The deletion
  length is right_breakpoint - left_breakpoint.

Design:
  REF-left:
    chr13:21,197,711-22,246,287
  REF-right:
    chr13:22,917,558-23,966,134
  ALT-junction:
    chr13:21,197,711-21,721,999 + chr13:23,441,846-23,966,134

The ALT sequence is artificial and is plotted in sequence-relative coordinates
with the junction at 524,288 bp.
"""

from __future__ import annotations

import argparse
import dataclasses
import gc
import gzip
import json
import os
from pathlib import Path
import pickle
import re
from typing import Any

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "chr13_deletion_alpha_genome.json"
DEFAULT_OUTDIR = PROJECT_ROOT / "results"
API_KEY_ENV = "ALPHA_GENOME_API_KEY"


@dataclasses.dataclass(frozen=True)
class FaiRecord:
    name: str
    length: int
    offset: int
    line_bases: int
    line_width: int


@dataclasses.dataclass(frozen=True)
class SequenceSpec:
    name: str
    chrom: str
    segments: tuple[tuple[int, int], ...]
    center_label: str

    @property
    def length(self) -> int:
        return sum(end - start for start, end in self.segments)

    @property
    def center(self) -> int:
        return self.length // 2

    @property
    def interval_for_output(self) -> Any:
        genome, _ = import_alphagenome()
        start = self.segments[0][0]
        return genome.Interval(self.chrom, start, start + self.length, name=self.name)


def import_alphagenome() -> tuple[Any, Any]:
    try:
        from alphagenome.data import genome
        from alphagenome.models import dna_client
    except ImportError as exc:  # pragma: no cover - runtime environment check.
        raise SystemExit(
            "Cannot import alphagenome. Run with /Users/fish/alphagenome-env/bin/python "
            "or install the alphagenome package in the active environment."
        ) from exc
    return genome, dna_client


def load_config(path: Path) -> dict[str, Any]:
    with path.open() as handle:
        config = json.load(handle)
    return config


def read_fai(fai_path: Path) -> dict[str, FaiRecord]:
    records: dict[str, FaiRecord] = {}
    with fai_path.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                raise ValueError(f"Malformed .fai line {line_number}: {line!r}")
            name, length, offset, line_bases, line_width = fields[:5]
            records[name] = FaiRecord(
                name=name,
                length=int(length),
                offset=int(offset),
                line_bases=int(line_bases),
                line_width=int(line_width),
            )
    return records


def fetch_fasta_region(
    fasta_path: Path, fai_record: FaiRecord, start: int, end: int
) -> str:
    """Fetch a 0-based, half-open FASTA interval."""
    if start < 0:
        raise ValueError(f"Region start is negative: {start:,}")
    if end < start:
        raise ValueError(f"Region end < start: {start:,}-{end:,}")
    if end > fai_record.length:
        raise ValueError(
            f"Region end {end:,} exceeds {fai_record.name} length "
            f"{fai_record.length:,}"
        )

    parts: list[str] = []
    position = start
    remaining = end - start
    with fasta_path.open("rb") as fasta:
        while remaining:
            line_index = position // fai_record.line_bases
            line_offset = position % fai_record.line_bases
            chunk_size = min(remaining, fai_record.line_bases - line_offset)
            byte_offset = (
                fai_record.offset
                + line_index * fai_record.line_width
                + line_offset
            )
            fasta.seek(byte_offset)
            parts.append(fasta.read(chunk_size).decode("ascii").upper())
            position += chunk_size
            remaining -= chunk_size
    return "".join(parts)


def wrap_fasta(sequence: str, width: int = 80) -> str:
    return "\n".join(
        sequence[index : index + width] for index in range(0, len(sequence), width)
    )


def write_fasta(records: dict[str, str], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w") as handle:
        for name, sequence in records.items():
            handle.write(f">{name}\n{wrap_fasta(sequence)}\n")


def validate_config(config: dict[str, Any], fai_records: dict[str, FaiRecord]) -> None:
    chrom = config["chrom"]
    left = int(config["left_breakpoint"])
    right = int(config["right_breakpoint"])
    sequence_length = int(config["sequence_length"])
    expected_deletion_length = int(config["deletion_length"])

    if chrom not in fai_records:
        raise ValueError(f"{chrom!r} is not present in the FASTA index.")
    if sequence_length <= 0 or sequence_length % 2:
        raise ValueError("sequence_length must be a positive even integer.")
    if right <= left:
        raise ValueError("right_breakpoint must be greater than left_breakpoint.")
    if right - left != expected_deletion_length:
        raise ValueError(
            "Configured deletion length does not match breakpoints: "
            f"{right-left:,} != {expected_deletion_length:,}"
        )

    half = sequence_length // 2
    chrom_length = fai_records[chrom].length
    intervals = {
        "REF-left": (left - half, left + half),
        "REF-right": (right - half, right + half),
        "ALT-left-flank": (left - half, left),
        "ALT-right-flank": (right, right + half),
    }
    for name, (start, end) in intervals.items():
        if end - start not in {half, sequence_length}:
            raise ValueError(f"{name} has unexpected width {end-start:,}")
        if start < 0 or end > chrom_length:
            raise ValueError(
                f"{name} interval outside {chrom}:0-{chrom_length:,}: "
                f"{chrom}:{start:,}-{end:,}"
            )


def build_sequence_specs(config: dict[str, Any]) -> list[SequenceSpec]:
    chrom = config["chrom"]
    left = int(config["left_breakpoint"])
    right = int(config["right_breakpoint"])
    half = int(config["sequence_length"]) // 2
    return [
        SequenceSpec("REF-left", chrom, ((left - half, left + half),), "left_breakpoint"),
        SequenceSpec("REF-right", chrom, ((right - half, right + half),), "right_breakpoint"),
        SequenceSpec(
            "ALT-junction",
            chrom,
            ((left - half, left), (right, right + half)),
            "artificial_ALT_junction",
        ),
    ]


def build_sequences(config: dict[str, Any]) -> dict[str, str]:
    fasta_path = Path(config["reference_fasta"])
    fai_path = fasta_path.with_suffix(fasta_path.suffix + ".fai")
    if not fasta_path.exists():
        raise FileNotFoundError(f"Missing reference FASTA: {fasta_path}")
    if not fai_path.exists():
        raise FileNotFoundError(f"Missing FASTA index: {fai_path}")

    fai_records = read_fai(fai_path)
    validate_config(config, fai_records)
    chrom_record = fai_records[config["chrom"]]

    sequences: dict[str, str] = {}
    for spec in build_sequence_specs(config):
        pieces = [
            fetch_fasta_region(fasta_path, chrom_record, start, end)
            for start, end in spec.segments
        ]
        sequence = "".join(pieces)
        if len(sequence) != int(config["sequence_length"]):
            raise RuntimeError(f"{spec.name} length is {len(sequence):,}, not 1 Mb.")
        if set(sequence) - set("ACGTN"):
            bad = "".join(sorted(set(sequence) - set("ACGTN")))
            raise ValueError(f"{spec.name} contains non-ACGTN bases: {bad}")
        sequences[spec.name] = sequence
    return sequences


def parse_gtf_attributes(attributes: str) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for key, value in re.findall(r'([A-Za-z0-9_]+) "([^"]*)"', attributes):
        parsed[key] = value
    return parsed


def extract_gene_annotations(config: dict[str, Any]) -> pd.DataFrame:
    gtf_path = Path(config["gene_gtf"])
    wanted = set(config.get("genes_to_annotate", []))
    if not gtf_path.exists():
        raise FileNotFoundError(f"Missing GTF: {gtf_path}")

    rows: list[dict[str, Any]] = []
    opener = gzip.open if gtf_path.suffix == ".gz" else open
    with opener(gtf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = parse_gtf_attributes(fields[8])
            gene_name = attrs.get("gene_name")
            if gene_name not in wanted:
                continue
            rows.append(
                {
                    "chrom": fields[0],
                    "start_0based": int(fields[3]) - 1,
                    "end_0based": int(fields[4]),
                    "strand": fields[6],
                    "gene_id": attrs.get("gene_id"),
                    "gene_name": gene_name,
                    "gene_type": attrs.get("gene_type"),
                }
            )
    if not rows:
        raise ValueError(f"No requested genes found in {gtf_path}")
    return pd.DataFrame(rows).sort_values(["chrom", "start_0based", "gene_name"])


def load_optional_bed(path: str | None, label: str) -> pd.DataFrame:
    if not path:
        return pd.DataFrame(columns=["chrom", "start_0based", "end_0based", "name", "source"])
    bed_path = Path(path)
    if not bed_path.exists():
        raise FileNotFoundError(f"Configured {label} BED does not exist: {bed_path}")
    rows: list[dict[str, Any]] = []
    with bed_path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            rows.append(
                {
                    "chrom": fields[0],
                    "start_0based": int(fields[1]),
                    "end_0based": int(fields[2]),
                    "name": fields[3] if len(fields) > 3 else label,
                    "source": label,
                }
            )
    return pd.DataFrame(rows)


def interval_overlaps(start: int, end: int, region_start: int, region_end: int) -> bool:
    return start < region_end and end > region_start


def project_annotations_to_sequences(
    config: dict[str, Any], genes: pd.DataFrame
) -> pd.DataFrame:
    specs = build_sequence_specs(config)
    optional_frames = []
    for label, path in config.get("optional_beds", {}).items():
        optional_frames.append(load_optional_bed(path, label))
    optional = (
        pd.concat(optional_frames, ignore_index=True)
        if optional_frames
        else pd.DataFrame(columns=["chrom", "start_0based", "end_0based", "name", "source"])
    )

    rows: list[dict[str, Any]] = []
    chrom = config["chrom"]
    for spec in specs:
        offset = 0
        for seg_start, seg_end in spec.segments:
            for _, gene_row in genes.iterrows():
                if gene_row["chrom"] != chrom:
                    continue
                if not interval_overlaps(
                    int(gene_row["start_0based"]),
                    int(gene_row["end_0based"]),
                    seg_start,
                    seg_end,
                ):
                    continue
                rows.append(
                    {
                        "sequence": spec.name,
                        "kind": "gene",
                        "name": gene_row["gene_name"],
                        "source": "GENCODE",
                        "genomic_start_0based": int(gene_row["start_0based"]),
                        "genomic_end_0based": int(gene_row["end_0based"]),
                        "relative_start": max(int(gene_row["start_0based"]), seg_start) - seg_start + offset,
                        "relative_end": min(int(gene_row["end_0based"]), seg_end) - seg_start + offset,
                    }
                )
            for _, bed_row in optional.iterrows():
                if bed_row["chrom"] != chrom:
                    continue
                if not interval_overlaps(
                    int(bed_row["start_0based"]),
                    int(bed_row["end_0based"]),
                    seg_start,
                    seg_end,
                ):
                    continue
                rows.append(
                    {
                        "sequence": spec.name,
                        "kind": bed_row["source"],
                        "name": bed_row["name"],
                        "source": bed_row["source"],
                        "genomic_start_0based": int(bed_row["start_0based"]),
                        "genomic_end_0based": int(bed_row["end_0based"]),
                        "relative_start": max(int(bed_row["start_0based"]), seg_start) - seg_start + offset,
                        "relative_end": min(int(bed_row["end_0based"]), seg_end) - seg_start + offset,
                    }
                )
            offset += seg_end - seg_start

    return pd.DataFrame(rows)


def write_manifest(config: dict[str, Any], sequences: dict[str, str], outdir: Path) -> None:
    specs = build_sequence_specs(config)
    rows = []
    for spec in specs:
        rows.append(
            {
                "name": spec.name,
                "chrom": spec.chrom,
                "segments_0based_half_open": ";".join(
                    f"{spec.chrom}:{start}-{end}" for start, end in spec.segments
                ),
                "length_bp": len(sequences[spec.name]),
                "center_bp": spec.center,
                "center_label": spec.center_label,
            }
        )
    pd.DataFrame(rows).to_csv(outdir / "sequences" / "sequence_manifest.tsv", sep="\t", index=False)


def prepare(config: dict[str, Any], outdir: Path) -> None:
    for subdir in ["sequences", "annotations", "predictions", "plots"]:
        (outdir / subdir).mkdir(parents=True, exist_ok=True)

    sequences = build_sequences(config)
    write_fasta(sequences, outdir / "sequences" / "chr13_deletion_inputs.fa")
    write_manifest(config, sequences, outdir)

    genes = extract_gene_annotations(config)
    genes.to_csv(outdir / "annotations" / "genes_of_interest.tsv", sep="\t", index=False)
    projected = project_annotations_to_sequences(config, genes)
    projected.to_csv(
        outdir / "annotations" / "sequence_relative_annotations.tsv",
        sep="\t",
        index=False,
    )

    print("Prepared input sequences and annotations.")
    for name, sequence in sequences.items():
        print(f"  {name}: {len(sequence):,} bp")
    print(f"  genes: {len(genes)} records")
    print(f"  projected annotations: {len(projected)} records")


def output_types_from_config(config: dict[str, Any]) -> list[Any]:
    _, dna_client = import_alphagenome()
    output_types = []
    for name in config["requested_outputs"]:
        try:
            output_types.append(getattr(dna_client.OutputType, name))
        except AttributeError as exc:
            raise ValueError(f"Unknown AlphaGenome output type: {name}") from exc
    return output_types


def sequence_prediction_path(outdir: Path, sequence_name: str) -> Path:
    safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", sequence_name)
    return outdir / "predictions" / "by_sequence" / f"{safe_name}.pkl"


def load_sequence_prediction(outdir: Path, sequence_name: str) -> Any | None:
    path = sequence_prediction_path(outdir, sequence_name)
    if not path.exists():
        return None
    with path.open("rb") as handle:
        return pickle.load(handle)


def save_sequence_prediction(outdir: Path, sequence_name: str, output: Any) -> None:
    path = sequence_prediction_path(outdir, sequence_name)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as handle:
        pickle.dump(output, handle)


def run_predictions(config: dict[str, Any], outdir: Path) -> None:
    _, dna_client = import_alphagenome()
    api_key = os.environ.get(API_KEY_ENV)
    if not api_key:
        raise SystemExit(f"Missing {API_KEY_ENV}. Export it before running predictions.")

    sequences = build_sequences(config)
    specs = build_sequence_specs(config)
    model = dna_client.create(api_key)
    (outdir / "predictions").mkdir(parents=True, exist_ok=True)

    requested_outputs = output_types_from_config(config)
    requested_names = {output.name for output in requested_outputs}
    for spec in specs:
        existing = load_sequence_prediction(outdir, spec.name)
        if existing is not None:
            existing_names = {
                output.name
                for output in requested_outputs
                if existing.get(output) is not None
            }
            if requested_names.issubset(existing_names):
                print(f"Skipping {spec.name}: requested outputs already present.")
                continue

        print(f"Running {spec.name} for outputs: {', '.join(sorted(requested_names))}")
        new_output = model.predict_sequence(
            sequences[spec.name],
            requested_outputs=requested_outputs,
            ontology_terms=config.get("ontology_terms"),
            interval=spec.interval_for_output,
        )
        if existing is not None:
            merged = {}
            for field in dataclasses.fields(existing):
                new_value = getattr(new_output, field.name)
                merged[field.name] = (
                    new_value if new_value is not None else getattr(existing, field.name)
                )
            save_sequence_prediction(outdir, spec.name, type(existing)(**merged))
        else:
            save_sequence_prediction(outdir, spec.name, new_output)
        print(f"Saved partial predictions after {spec.name}.")
    print(f"Wrote split predictions to {outdir / 'predictions' / 'by_sequence'}")


def load_predictions(outdir: Path) -> dict[str, Any]:
    split_dir = outdir / "predictions" / "by_sequence"
    if split_dir.exists():
        predictions = {}
        for name in ["REF-left", "REF-right", "ALT-junction"]:
            output = load_sequence_prediction(outdir, name)
            if output is not None:
                predictions[name] = output
        if predictions:
            return predictions

    pred_path = outdir / "predictions" / "chr13_deletion_predictions.pkl"
    if pred_path.exists():
        with pred_path.open("rb") as handle:
            return pickle.load(handle)
    raise FileNotFoundError(f"Missing predictions in {split_dir} or {pred_path}")


def get_track_data(output: Any, output_type: Any) -> Any:
    return output.get(output_type)


def track_mask(metadata: pd.DataFrame, filters: list[str] | None) -> np.ndarray:
    if not filters:
        return np.ones(len(metadata), dtype=bool)
    combined = np.zeros(len(metadata), dtype=bool)
    haystack = metadata.astype(str).agg(" ".join, axis=1).str.lower()
    for needle in filters:
        combined |= haystack.str.contains(re.escape(needle.lower()), regex=True).to_numpy()
    return combined


def summarize_track(tdata: Any, filters: list[str] | None = None) -> tuple[np.ndarray, int, str]:
    """Return a 1D signal, resolution, and summary label for TrackData."""
    metadata = tdata.metadata
    mask = track_mask(metadata, filters)
    label = "all tracks"
    if filters:
        label = "/".join(filters)
        if not mask.any():
            mask = np.ones(len(metadata), dtype=bool)
            label = f"{label} not found; all tracks"

    values = np.asarray(tdata.values[..., mask], dtype=float)
    if values.ndim == 2:
        signal = np.empty(values.shape[0], dtype=np.float32)
        chunk_size = 16_384
        for start in range(0, values.shape[0], chunk_size):
            end = min(start + chunk_size, values.shape[0])
            signal[start:end] = np.nanmean(values[start:end], axis=-1)
    elif values.ndim == 3:
        signal = np.nanmean(values, axis=-1)
    else:
        signal = np.ravel(values)
    return signal, int(tdata.resolution), label


def diff_signal(signal_a: np.ndarray, signal_b: np.ndarray) -> np.ndarray:
    if signal_a.shape != signal_b.shape:
        raise ValueError(f"Cannot subtract arrays with shapes {signal_a.shape} and {signal_b.shape}")
    return signal_a - signal_b


def focus_slice(length_bp: int, resolution: int, center_bp: int, half_width_bp: int) -> slice:
    start_bp = max(0, center_bp - half_width_bp)
    end_bp = min(length_bp, center_bp + half_width_bp)
    return slice(start_bp // resolution, int(np.ceil(end_bp / resolution)))


def plot_1d_track(
    output_type_name: str,
    signals: dict[str, np.ndarray],
    resolution: int,
    config: dict[str, Any],
    annotations: pd.DataFrame,
    outpath: Path,
    summary_label: str,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    center_bp = int(config["sequence_length"]) // 2
    half_width = int(config["focus_half_width"])
    sl = focus_slice(int(config["sequence_length"]), resolution, center_bp, half_width)
    x = np.arange(sl.start, sl.stop) * resolution - center_bp

    fig, axes = plt.subplots(5, 1, figsize=(13, 10), sharex=True, constrained_layout=True)
    panel_names = [
        "REF-left",
        "REF-right",
        "ALT-junction",
        "ALT-junction minus REF-left",
        "ALT-junction minus REF-right",
    ]
    center_labels = {
        "REF-left": "left breakpoint",
        "REF-right": "right breakpoint",
        "ALT-junction": "artificial ALT junction",
        "ALT-junction minus REF-left": "aligned center",
        "ALT-junction minus REF-right": "aligned center",
    }
    colors = ["#4a5568", "#2b6cb0", "#c53030", "#805ad5", "#dd6b20"]
    for axis, panel, color in zip(axes, panel_names, colors, strict=True):
        y = signals[panel][sl]
        axis.plot(x, y, color=color, linewidth=1.0)
        axis.axvline(0, color="black", linestyle="--", linewidth=0.9)
        axis.text(
            0,
            0.92,
            center_labels[panel],
            transform=axis.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=8,
            color="black",
            backgroundcolor="white",
        )
        axis.set_ylabel(panel, fontsize=9)
        axis.grid(alpha=0.18)
        if y.ndim == 2:
            axis.imshow(
                y,
                origin="lower",
                aspect="auto",
                extent=(x[0], x[-1], x[0], x[-1]),
                cmap="coolwarm" if "minus" in panel else "viridis",
            )

    panel_sequences = {
        "REF-left": "REF-left",
        "REF-right": "REF-right",
        "ALT-junction": "ALT-junction",
    }
    for axis, panel in zip(axes[:3], panel_names[:3], strict=True):
        sequence_annotations = annotations[
            annotations["sequence"] == panel_sequences[panel]
        ]
        visible = sequence_annotations[
            (sequence_annotations["relative_start"] < center_bp + half_width)
            & (sequence_annotations["relative_end"] > center_bp - half_width)
        ]
        off_window = sequence_annotations[
            (sequence_annotations["kind"] == "gene")
            & (
                (sequence_annotations["relative_start"] >= center_bp + half_width)
                | (sequence_annotations["relative_end"] <= center_bp - half_width)
            )
        ]
        for _, row in visible.iterrows():
            rel_center = (
                float(row["relative_start"]) + float(row["relative_end"])
            ) / 2 - center_bp
            if abs(rel_center) > half_width:
                continue
            axis.axvspan(
                float(row["relative_start"]) - center_bp,
                float(row["relative_end"]) - center_bp,
                color="#38a169" if row["kind"] == "gene" else "#d69e2e",
                alpha=0.12,
            )
            axis.text(
                rel_center,
                0.98,
                str(row["name"]),
                transform=axis.get_xaxis_transform(),
                ha="center",
                va="top",
                fontsize=8,
                rotation=90,
            )
        for _, row in off_window.iterrows():
            rel_center = (
                float(row["relative_start"]) + float(row["relative_end"])
            ) / 2 - center_bp
            if rel_center > half_width:
                x_edge = half_width * 0.98
                text = f"{row['name']} ->"
                ha = "right"
            else:
                x_edge = -half_width * 0.98
                text = f"<- {row['name']}"
                ha = "left"
            axis.text(
                x_edge,
                0.08,
                text,
                transform=axis.get_xaxis_transform(),
                ha=ha,
                va="bottom",
                fontsize=8,
                color="#2f855a",
            )

    axes[-1].set_xlabel("Position relative to aligned breakpoint / ALT junction (bp)")
    fig.suptitle(f"{output_type_name} ({summary_label}), junction-centered +/- {half_width//1000} kb")
    outpath.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_1d_track_fgf9(
    output_type_name: str,
    signals: dict[str, np.ndarray],
    resolution: int,
    config: dict[str, Any],
    annotations: pd.DataFrame,
    outpath: Path,
    summary_label: str,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    center_bp = int(config["sequence_length"]) // 2
    half_width = int(config["focus_half_width"])
    sl = focus_slice(int(config["sequence_length"]), resolution, center_bp, half_width)
    x = np.arange(sl.start, sl.stop) * resolution - center_bp

    fig, axes = plt.subplots(3, 1, figsize=(13, 7), sharex=True, constrained_layout=True)
    panel_names = ["REF-left", "ALT-junction", "ALT-junction minus REF-left"]
    colors = ["#4a5568", "#c53030", "#805ad5"]
    center_labels = {
        "REF-left": "left breakpoint",
        "ALT-junction": "artificial ALT junction",
        "ALT-junction minus REF-left": "ALT - REF-left",
    }
    for axis, panel, color in zip(axes, panel_names, colors, strict=True):
        axis.plot(x, signals[panel][sl], color=color, linewidth=1.0)
        axis.axvline(0, color="black", linestyle="--", linewidth=0.9)
        axis.text(
            0,
            0.92,
            center_labels[panel],
            transform=axis.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=8,
            color="black",
            backgroundcolor="white",
        )
        axis.set_ylabel(panel, fontsize=9)
        axis.grid(alpha=0.18)

    for axis, sequence_name in zip(axes[:2], ["REF-left", "ALT-junction"], strict=True):
        sequence_annotations = annotations[annotations["sequence"] == sequence_name]
        visible = sequence_annotations[
            (sequence_annotations["relative_start"] < center_bp + half_width)
            & (sequence_annotations["relative_end"] > center_bp - half_width)
        ]
        off_window = sequence_annotations[
            (sequence_annotations["kind"] == "gene")
            & (
                (sequence_annotations["relative_start"] >= center_bp + half_width)
                | (sequence_annotations["relative_end"] <= center_bp - half_width)
            )
        ]
        for _, row in visible.iterrows():
            rel_center = (
                float(row["relative_start"]) + float(row["relative_end"])
            ) / 2 - center_bp
            axis.axvspan(
                float(row["relative_start"]) - center_bp,
                float(row["relative_end"]) - center_bp,
                color="#38a169" if row["kind"] == "gene" else "#d69e2e",
                alpha=0.12,
            )
            axis.text(
                rel_center,
                0.98,
                str(row["name"]),
                transform=axis.get_xaxis_transform(),
                ha="center",
                va="top",
                fontsize=8,
                rotation=90,
            )
        for _, row in off_window.iterrows():
            rel_center = (
                float(row["relative_start"]) + float(row["relative_end"])
            ) / 2 - center_bp
            if rel_center > half_width:
                x_edge = half_width * 0.98
                text = f"{row['name']} ->"
                ha = "right"
            else:
                x_edge = -half_width * 0.98
                text = f"<- {row['name']}"
                ha = "left"
            axis.text(
                x_edge,
                0.08,
                text,
                transform=axis.get_xaxis_transform(),
                ha=ha,
                va="bottom",
                fontsize=8,
                color="#2f855a",
            )

    axes[-1].set_xlabel("Position relative to left breakpoint / ALT junction (bp)")
    fig.suptitle(f"FGF9-focused {output_type_name} ({summary_label}), +/- {half_width//1000} kb")
    outpath.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_contact_map(
    output_type_name: str,
    signals: dict[str, np.ndarray],
    resolution: int,
    config: dict[str, Any],
    outpath: Path,
    summary_label: str,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    center_bp = int(config["sequence_length"]) // 2
    half_width = int(config["focus_half_width"])
    sl = focus_slice(int(config["sequence_length"]), resolution, center_bp, half_width)
    extent = (
        sl.start * resolution - center_bp,
        sl.stop * resolution - center_bp,
        sl.start * resolution - center_bp,
        sl.stop * resolution - center_bp,
    )

    panel_names = [
        "REF-left",
        "REF-right",
        "ALT-junction",
        "ALT-junction minus REF-left",
        "ALT-junction minus REF-right",
    ]
    center_labels = {
        "REF-left": "left breakpoint",
        "REF-right": "right breakpoint",
        "ALT-junction": "artificial ALT junction",
        "ALT-junction minus REF-left": "aligned center",
        "ALT-junction minus REF-right": "aligned center",
    }
    fig, axes = plt.subplots(1, 5, figsize=(18, 4), constrained_layout=True)
    for axis, panel in zip(axes, panel_names, strict=True):
        matrix = signals[panel][sl, sl]
        cmap = "coolwarm" if "minus" in panel else "magma"
        vmax = np.nanpercentile(np.abs(matrix), 99) if "minus" in panel else np.nanpercentile(matrix, 99)
        vmin = -vmax if "minus" in panel else np.nanpercentile(matrix, 1)
        axis.imshow(matrix, origin="lower", extent=extent, cmap=cmap, vmin=vmin, vmax=vmax)
        axis.axvline(0, color="white", linestyle="--", linewidth=0.7)
        axis.axhline(0, color="white", linestyle="--", linewidth=0.7)
        axis.set_title(panel, fontsize=9)
        axis.text(
            0,
            extent[3] * 0.92,
            center_labels[panel],
            ha="center",
            va="top",
            fontsize=7,
            color="white",
        )
        axis.set_xlabel("bp")
    axes[0].set_ylabel("bp")
    fig.suptitle(f"{output_type_name} ({summary_label}), junction-centered +/- {half_width//1000} kb")
    outpath.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outpath, dpi=180)
    plt.close(fig)


def plot_predictions(config: dict[str, Any], outdir: Path, fgf9_only: bool = False) -> None:
    annotations_path = outdir / "annotations" / "sequence_relative_annotations.tsv"
    annotations = (
        pd.read_csv(annotations_path, sep="\t")
        if annotations_path.exists()
        else pd.DataFrame(columns=["relative_start", "relative_end", "kind", "name"])
    )

    for output_type in output_types_from_config(config):
        filters = config.get("track_filters", {}).get(output_type.name)
        summarized = {}
        resolutions = set()
        labels = set()
        missing = False
        for name in ["REF-left", "REF-right", "ALT-junction"]:
            output = load_sequence_prediction(outdir, name)
            if output is None:
                print(f"Skipping {output_type.name}: missing prediction for {name}.")
                missing = True
                break
            tdata = get_track_data(output, output_type)
            if tdata is None:
                print(f"Skipping {output_type.name}: not returned for {name}.")
                missing = True
                break
            print(f"Summarizing {output_type.name} for {name}...")
            signal, resolution, label = summarize_track(tdata, filters)
            summarized[name] = signal
            resolutions.add(resolution)
            labels.add(label)
            del tdata
            del output
            gc.collect()
        if missing:
            continue
        if len(resolutions) != 1:
            print(f"Skipping {output_type.name}: inconsistent resolutions {sorted(resolutions)}")
            continue
        resolution = resolutions.pop()
        summary_label = ", ".join(sorted(labels))

        try:
            signals = {
                "REF-left": summarized["REF-left"],
                "REF-right": summarized["REF-right"],
                "ALT-junction": summarized["ALT-junction"],
                "ALT-junction minus REF-left": diff_signal(
                    summarized["ALT-junction"], summarized["REF-left"]
                ),
                "ALT-junction minus REF-right": diff_signal(
                    summarized["ALT-junction"], summarized["REF-right"]
                ),
            }
        except ValueError as exc:
            print(f"Skipping {output_type.name}: {exc}")
            continue

        safe_label = re.sub(r"[^A-Za-z0-9_.-]+", "_", summary_label)
        plot_dir = outdir / "plots" / ("fgf9_focused" if fgf9_only else "")
        outpath = plot_dir / f"{output_type.name}_{safe_label}.png"
        if np.asarray(signals["REF-left"]).ndim == 2:
            plot_contact_map(output_type.name, signals, resolution, config, outpath, summary_label)
        else:
            if fgf9_only:
                plot_1d_track_fgf9(
                    output_type.name,
                    signals,
                    resolution,
                    config,
                    annotations,
                    outpath,
                    summary_label,
                )
            else:
                plot_1d_track(output_type.name, signals, resolution, config, annotations, outpath, summary_label)
        print(f"Wrote {outpath}")


def inspect_predictions(outdir: Path) -> None:
    predictions = load_predictions(outdir)
    _, dna_client = import_alphagenome()
    split_dir = outdir / "predictions" / "by_sequence"
    aggregate = outdir / "predictions" / "chr13_deletion_predictions.pkl"
    if split_dir.exists():
        print(f"Prediction directory: {split_dir}")
    if aggregate.exists():
        print(f"Aggregate file: {aggregate}")
        print(f"Aggregate size: {aggregate.stat().st_size / 1024**3:.2f} GiB")
    for sequence_name in ["REF-left", "REF-right", "ALT-junction"]:
        output = predictions.get(sequence_name)
        if output is None:
            print(f"{sequence_name}: missing")
            continue
        print(f"{sequence_name}:")
        for output_type in dna_client.OutputType:
            tdata = output.get(output_type)
            if tdata is None:
                continue
            values = getattr(tdata, "values", None)
            metadata = getattr(tdata, "metadata", None)
            resolution = getattr(tdata, "resolution", None)
            shape = None if values is None else values.shape
            n_tracks = None if metadata is None else len(metadata)
            print(
                f"  {output_type.name}: shape={shape}, "
                f"resolution={resolution}, tracks={n_tracks}"
            )


def split_aggregate_predictions(outdir: Path) -> None:
    aggregate = outdir / "predictions" / "chr13_deletion_predictions.pkl"
    if not aggregate.exists():
        raise FileNotFoundError(f"Missing aggregate prediction file: {aggregate}")
    with aggregate.open("rb") as handle:
        predictions = pickle.load(handle)
    for sequence_name, output in predictions.items():
        save_sequence_prediction(outdir, sequence_name, output)
        print(f"Wrote {sequence_prediction_path(outdir, sequence_name)}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command",
        choices=["prepare", "run", "plot", "inspect", "split-predictions", "all"],
        help=(
            "prepare: sequences/annotations only; run: API predictions; "
            "plot: figures; inspect: summarize prediction pickle; "
            "split-predictions: split aggregate pickle by sequence; "
            "all: prepare+run+plot"
        ),
    )
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument(
        "--outputs",
        nargs="+",
        help="Override requested output types, e.g. --outputs RNA_SEQ CAGE ATAC",
    )
    parser.add_argument(
        "--fgf9-only",
        action="store_true",
        help="For 1D tracks, plot only REF-left, ALT-junction, and ALT-minus-REF-left.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = load_config(args.config)
    if args.outputs:
        config["requested_outputs"] = args.outputs
    if args.command in {"prepare", "all"}:
        prepare(config, args.outdir)
    if args.command in {"run", "all"}:
        run_predictions(config, args.outdir)
    if args.command in {"plot", "all"}:
        plot_predictions(config, args.outdir, fgf9_only=args.fgf9_only)
    if args.command == "inspect":
        inspect_predictions(args.outdir)
    if args.command == "split-predictions":
        split_aggregate_predictions(args.outdir)


if __name__ == "__main__":
    main()
