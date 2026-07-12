# Final AlphaGenome track selection for five enhancer-hijacking cases

This file records the final single-track choices used in
`results/enhancer_hijacking_selected_tracks/`. Do not replace these tracks with
cross-tissue averages without documenting a new selection rule.

## Selection rules

1. Prefer the closest available cell/tissue ontology to the experimental context.
2. Require the correct modality and marker: H3K27ac for histone ChIP-seq and CTCF for TF ChIP-seq.
3. For stranded CAGE/RNA-seq, use the target gene's annotated strand. Unstranded RNA-seq is acceptable when no stranded equivalent exists.
4. Average only biologically equivalent replicates: same modality, biosample, life stage and strand. Otherwise retain the highest-priority single track.

## Final selections

| Case | Target strand | Modality | Final track | Ontology | Biosample / life stage | Data source | Reason |
|---|---:|---|---|---|---|---|---|
| FGF9 | + | H3K27ac | `UBERON:0001134 Histone ChIP-seq H3K27ac` | UBERON:0001134 | skeletal muscle tissue / adult | ENCODE | Only matching skeletal-muscle H3K27ac track |
| FGF9 | + | CAGE | `hCAGE UBERON:0001134`, strand `+` | UBERON:0001134 | skeletal muscle tissue / unspecified | FANTOM | Matching tissue and FGF9 strand |
| FGF9 | + | RNA-seq | `UBERON:0001134 total RNA-seq`, strand `+` | UBERON:0001134 | skeletal muscle tissue / embryonic | ENCODE | Matching tissue, developmental context and FGF9 strand |
| PAX3 | - | H3K27ac | `UBERON:0001134 Histone ChIP-seq H3K27ac` | UBERON:0001134 | skeletal muscle tissue / adult | ENCODE | Only matching skeletal-muscle H3K27ac track |
| PAX3 | - | CAGE | `hCAGE UBERON:0001134`, strand `-` | UBERON:0001134 | skeletal muscle tissue / unspecified | FANTOM | Matching tissue and PAX3 strand |
| PAX3 | - | RNA-seq | `UBERON:0001134 total RNA-seq`, strand `-` | UBERON:0001134 | skeletal muscle tissue / embryonic | ENCODE | Matching tissue, developmental context and PAX3 strand |
| MYC | + | DNase | `CL:0011012 DNase-seq` | CL:0011012 | neural crest cell / embryonic | ENCODE | Neural crest preferred over generic brain proxy |
| MYC | + | CTCF | `CL:0011012 TF ChIP-seq CTCF` | CL:0011012 | neural crest cell / embryonic | ENCODE | Neural crest preferred over generic brain proxy |
| MYC | + | CAGE | `hCAGE UBERON:0000955`, strand `+` | UBERON:0000955 | brain / unspecified | FANTOM | Neural crest CAGE unavailable; brain proxy with MYC strand |
| MYC | + | RNA-seq | `CL:0011012 total RNA-seq`, strand `+` | CL:0011012 | neural crest cell / embryonic | ENCODE | Neural crest preferred over brain and matches MYC strand |
| MNX1 | - | DNase | `CL:0001059 DNase-seq` | CL:0001059 | common myeloid progenitor, CD34-positive / adult | ENCODE | Closest available myeloid proxy |
| MNX1 | - | H3K27ac | `CL:0001059 Histone ChIP-seq H3K27ac` | CL:0001059 | common myeloid progenitor, CD34-positive / adult | ENCODE | Closest available myeloid proxy |
| MNX1 | - | CAGE | `hCAGE UBERON:0000178`, strand `-` | UBERON:0000178 | blood / unspecified | FANTOM | Myeloid CAGE unavailable; blood proxy with MNX1 strand |
| MNX1 | - | RNA-seq | `CL:0001059 polyA plus RNA-seq`, unstranded | CL:0001059 | common myeloid progenitor, CD34-positive / adult | ENCODE | Closest myeloid proxy; no stranded equivalent available |
| LMO2 | - | ATAC | `CL:0000895 ATAC-seq` | CL:0000895 | naive thymus-derived CD4-positive alpha-beta T cell / adult | ENCODE | Closest available T-cell accessibility track |
| LMO2 | - | DNase | `UBERON:0002370 DNase-seq` | UBERON:0002370 | thymus / embryonic | ENCODE | Developmental thymus proxy |
| LMO2 | - | H3K27ac | `UBERON:0002370 Histone ChIP-seq H3K27ac` | UBERON:0002370 | thymus / embryonic | ENCODE | Developmental thymus proxy |
| LMO2 | - | CAGE | `hCAGE EFO:0002796`, strand `-` | EFO:0002796 | Jurkat / unspecified | FANTOM | Jurkat is the closest available T-ALL expression proxy and matches LMO2 strand |
| LMO2 | - | RNA-seq | `UBERON:0002370 polyA plus RNA-seq`, strand `-` | UBERON:0002370 | thymus / embryonic | ENCODE | Developmental thymus proxy and matching LMO2 strand |

## Contact maps

All five cases currently use the single track `4dn:4DNFI9GMP2J8`, an H1-hESC
Micro-C track from 4DNucleome (`EFO:0003042`). None of the 29 available contact
tracks directly matches the five disease/tissue ontologies, so this is a generic
structural proxy and must be interpreted cautiously.

## Unavailable relevant modalities

- FGF9 and PAX3: ATAC, DNase, CTCF and PRO-cap unavailable for the selected ontology.
- MYC: ATAC, H3K27ac and PRO-cap unavailable for the selected neural/brain ontologies.
- MNX1: ATAC, CTCF and PRO-cap unavailable for the selected myeloid/blood ontologies.
- LMO2: CTCF and PRO-cap unavailable for the selected T-cell/thymus/Jurkat ontologies.

Machine-readable per-case metadata remains in each case's `track_selection.tsv` under
`results/enhancer_hijacking_selected_tracks/`.
