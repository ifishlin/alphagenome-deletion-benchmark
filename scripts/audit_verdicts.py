#!/usr/bin/env python3
"""Re-derive every benchmark verdict from the per-comparison tables, and audit the rule.

`run_alphagenome_benchmark.py` summarises each case by counting expression comparisons
whose direction matches the expectation and whose |log2| reaches 0.25, and calls a case
detected at two such matches. This script recomputes that from the same tables and
checks three things the original rule does not:

1. **Target, not case.** One deletion can have more than one target gene. The
   comparison tables carry a `target` column; the original aggregation groups by case
   and drops it, so a case with two targets gets one verdict covering both.

2. **Modality independence.** Two matches from two tracks of the same assay are not two
   independent lines of evidence. The original count treats them as two.

3. **Sensitivity to the input coordinates.** Six cases were analysed twice: once with
   the original intervals, once with intervals anchored to a named published allele and
   with the analysis window redesigned to contain the target. Comparing the two says how
   much of a result came from the model and how much from the coordinates handed to it.

    python scripts/audit_verdicts.py

Writes results/verdict_audit.md. Nothing in results/ is overwritten: the audit is a
separate record, so the published numbers and the re-derivation can be compared rather
than one quietly replacing the other.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

#: Output types the benchmark counts as a primary (expression) endpoint.
PRIMARY_ENDPOINTS: frozenset[str] = frozenset({"RNA_SEQ", "CAGE", "PROCAP"})

#: The pre-declared effect size, in |log2 ratio|.
EFFECT_THRESHOLD = 0.25

#: How many matching comparisons the original rule requires to call a case detected.
STRONG_MATCH_MINIMUM = 2

#: The result trees holding per-comparison tables, newest understanding last.
#: These are not two runs of one analysis. The second uses intervals anchored to a named
#: published allele — some lifted over from hg19 — and a window redesigned to keep the
#: target gene inside it. Where they disagree, the inputs changed, not the model.
RESULT_TREES = {
    "original intervals": "results/benchmark_text/all_cases_ref_alt_comparison.tsv",
    "verified intervals": (
        "results/benchmark_lt1mb_verified_text/all_cases_ref_alt_comparison.tsv"
    ),
}


@dataclass
class Comparison:
    """One REF/ALT comparison: a case, a target gene, an assay, a track."""

    case: str
    target: str
    output_type: str
    track: str
    log2_ratio: float
    matches_expected: bool

    @property
    def is_strong(self) -> bool:
        return self.matches_expected and abs(self.log2_ratio) >= EFFECT_THRESHOLD


@dataclass
class Verdict:
    """What one target's comparisons support, under both rules."""

    case: str
    target: str
    comparisons: list[Comparison] = field(default_factory=list)

    @property
    def strong(self) -> list[Comparison]:
        return [c for c in self.comparisons if c.is_strong]

    @property
    def strong_modalities(self) -> set[str]:
        return {c.output_type for c in self.strong}

    @property
    def detected_by_count(self) -> bool:
        """The original rule: at least two strong comparisons, whatever their assay."""
        return len(self.strong) >= STRONG_MATCH_MINIMUM

    @property
    def detected_by_independent_modality(self) -> bool:
        """The stricter rule: strong matches in at least two different assays."""
        return len(self.strong_modalities) >= STRONG_MATCH_MINIMUM

    @property
    def verdict(self) -> str:
        if not self.comparisons:
            return "not evaluable"
        if self.detected_by_independent_modality:
            return "detected"
        if self.detected_by_count:
            return "detected on one assay only"
        if all(c.matches_expected for c in self.comparisons):
            return "sign matches, effect below threshold"
        if not any(c.matches_expected for c in self.comparisons):
            return "no match"
        return "mixed"


def read_comparisons(path: Path) -> list[Comparison]:
    """Primary-endpoint comparisons from one aggregate table."""
    rows = []
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["output_type"] not in PRIMARY_ENDPOINTS:
                continue
            rows.append(
                Comparison(
                    case=row["case"],
                    target=row["target"],
                    output_type=row["output_type"],
                    track=row.get("track_name", ""),
                    log2_ratio=float(row["log2_ratio_mean"]),
                    matches_expected=row["direction_matches_expected"].lower() == "true",
                )
            )
    return rows


def by_target(comparisons: list[Comparison]) -> list[Verdict]:
    """Group by (case, target) — the unit the evidence actually describes."""
    grouped: dict[tuple[str, str], Verdict] = {}
    for comparison in comparisons:
        key = (comparison.case, comparison.target)
        grouped.setdefault(key, Verdict(comparison.case, comparison.target))
        grouped[key].comparisons.append(comparison)
    return [grouped[key] for key in sorted(grouped)]


def by_case(comparisons: list[Comparison]) -> dict[str, list[Comparison]]:
    """Group by case alone, as the original aggregation does."""
    grouped: dict[str, list[Comparison]] = defaultdict(list)
    for comparison in comparisons:
        grouped[comparison.case].append(comparison)
    return grouped


def direction_stability(trees: dict[str, list[Comparison]]) -> list[tuple]:
    """Target/assay pairs whose measured direction differs between the two interval sets."""
    seen: dict[tuple[str, str, str], dict[str, float]] = defaultdict(dict)
    for run, comparisons in trees.items():
        for c in comparisons:
            seen[(c.case, c.target, c.output_type)][run] = c.log2_ratio
    unstable = []
    for key, per_run in sorted(seen.items()):
        if len(per_run) < 2:
            continue
        signs = {run: (value > 0) - (value < 0) for run, value in per_run.items()}
        if len(set(signs.values())) > 1:
            unstable.append((key, per_run))
    return unstable


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=REPO / "results" / "verdict_audit.md")
    args = parser.parse_args()

    trees = {}
    for run, rel in RESULT_TREES.items():
        path = REPO / rel
        if not path.exists():
            print(f"missing: {path}")
            return 1
        trees[run] = read_comparisons(path)

    lines = [
        "# Verdict audit",
        "",
        "Generated by `scripts/audit_verdicts.py` from the same per-comparison tables the",
        "published summaries were built from. Nothing here overwrites a published result;",
        "it is a second reading of the same evidence, so the two can be compared.",
        "",
        f"Rules: a comparison is *strong* when its direction matches the expectation and",
        f"|log2 ratio| >= {EFFECT_THRESHOLD}. The original rule calls a **case** detected at",
        f"{STRONG_MATCH_MINIMUM} strong comparisons. This audit asks instead for",
        f"{STRONG_MATCH_MINIMUM} strong comparisons in **different assays**, and reports per",
        "**target gene** rather than per case.",
        "",
    ]

    for run, comparisons in trees.items():
        verdicts = by_target(comparisons)
        cases = by_case(comparisons)
        lines += [
            f"## {run.title()}",
            "",
            f"{len(comparisons)} primary-endpoint comparisons, "
            f"{len(cases)} cases, {len(verdicts)} target genes.",
            "",
            "| case | target | comparisons | strong | assays with a strong match | verdict |",
            "| --- | --- | ---: | ---: | --- | --- |",
        ]
        for v in verdicts:
            assays = ", ".join(sorted(v.strong_modalities)) or "—"
            lines.append(
                f"| {v.case} | `{v.target}` | {len(v.comparisons)} | {len(v.strong)} | "
                f"{assays} | {v.verdict} |"
            )
        lines.append("")

        split = [c for c, items in cases.items() if len({i.target for i in items}) > 1]
        if split:
            lines += ["### Cases carrying more than one target", ""]
            for case in sorted(split):
                targets = sorted({i.target for i in cases[case]})
                per_target = {v.target: v for v in verdicts if v.case == case}
                verdict_list = ", ".join(
                    f"`{t}` {per_target[t].verdict}" for t in targets
                )
                lines += [
                    f"- **{case}** covers {len(targets)} targets. Per target: "
                    f"{verdict_list}.",
                    f"  The original aggregation groups by case, so both targets receive "
                    f"one verdict.",
                ]
            lines.append("")

        one_assay = [v for v in verdicts if v.detected_by_count
                     and not v.detected_by_independent_modality]
        if one_assay:
            lines += ["### Targets that reach the threshold on a single assay", ""]
            for v in one_assay:
                assay = sorted(v.strong_modalities)[0]
                values = ", ".join(f"{c.log2_ratio:+.3f}" for c in v.strong)
                lines += [
                    f"- **{v.case}** / `{v.target}`: {len(v.strong)} strong comparisons, "
                    f"all {assay} ({values}).",
                    f"  Counted as {len(v.strong)} independent matches by the original "
                    f"rule; they are {len(v.strong)} tracks of one assay.",
                ]
            lines.append("")

    unstable = direction_stability(trees)
    lines += ["## How much the answer depended on the input coordinates", ""]
    lines += [
        "The two tables above are not two runs of one analysis. The second set anchors",
        "every interval to a named published allele, lifts hg19 breakpoints over with the",
        "official chains, and redesigns the window so the target gene stays inside it.",
        "One case had source-ambiguous intervals replaced; another had synthetic",
        "coordinates replaced with a real patient allele.",
        "",
    ]
    if not unstable:
        lines.append("No target changed direction between the two interval sets.")
    else:
        lines += [
            "Target/assay pairs that changed direction when the intervals were corrected:",
            "",
            "| case | target | assay | "
            + " | ".join(f"log2, {run}" for run in trees)
            + " |",
            "| --- | --- | --- | " + " | ".join("---:" for _ in trees) + " |",
        ]
        for (case, target, output_type), per_run in unstable:
            cells = " | ".join(f"{per_run.get(run, float('nan')):+.3f}" for run in trees)
            lines.append(f"| {case} | `{target}` | {output_type} | {cells} |")
        crossed = [
            (key, per_run) for key, per_run in unstable
            if max(abs(v) for v in per_run.values()) >= EFFECT_THRESHOLD
        ]
        lines += [
            "",
            "Most of these sit far below the "
            f"{EFFECT_THRESHOLD} threshold on both sides, so neither value",
            "supported a directional claim to begin with. That is what the threshold is"
            " for.",
        ]
        if crossed:
            names = ", ".join(f"`{target}` {ot}" for (_, target, ot), _ in crossed)
            lines += [
                "",
                f"**{names} is the exception, and it matters.** Under the original"
                " intervals the",
                "effect was indistinguishable from zero; under the verified ones it clears"
                " the",
                "threshold. The window in the verified set was deliberately made"
                " asymmetric so that",
                "the target would fall inside the analysis context at all. The detection"
                " therefore",
                "rests on the coordinate work, not on the model being asked a harder"
                " question —",
                "which is the honest way to describe it, and the reason the input table"
                " carries a",
                "`coordinate_confidence` column.",
            ]

    endpoints_seen = {c.output_type for run in trees.values() for c in run}
    lines += [
        "",
        "## Endpoint coverage",
        "",
        f"The code counts {', '.join(sorted(PRIMARY_ENDPOINTS))} as primary endpoints.",
        f"Present in the tables: {', '.join(sorted(endpoints_seen))}.",
    ]
    missing = PRIMARY_ENDPOINTS - endpoints_seen
    if missing:
        lines += [
            "",
            f"**{', '.join(sorted(missing))} contributed no comparison in either run**, so"
            " it never",
            "affected a verdict. It remains in the primary set in code, and"
            " `benchmark_summary.tsv`",
            "breaks out only RNA-seq and CAGE columns — were it ever to contribute, the"
            " summary",
            "would not show where the matches came from.",
        ]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
