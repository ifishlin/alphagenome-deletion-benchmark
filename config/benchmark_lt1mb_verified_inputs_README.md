# Verified AlphaGenome inputs for deletions below 1 Mb

This table fixes one published patient/family allele for each of the six
benchmark questions and expresses every executable interval in hg38 using
0-based, half-open coordinates.  `deletion_start` is the first removed base and
`deletion_end` is the first retained base on the distal side.

## Verification rules

1. A named patient/family allele and primary publication are required.
2. Sequence-resolved breakpoints are preferred.  Published hg19/hg18 intervals
   were converted with the official UCSC chains and both endpoints had to map.
3. Every REF and ALT input is exactly 1,048,576 bp.
4. The target gene must remain in both the selected REF and ALT inputs.  LT05 is
   the intentional exception: the biological STIL-TAL1 deletion removes 325 bp
   of the annotated TAL1 5-prime region while retaining its coding/body region.
5. Quantitative target-gene comparison uses genomic homology mapping, not naive
   bin-by-bin subtraction across the shifted ALT junction.

## Design notes

- LT01, LT02, LT03, LT05 and LT06 use a junction-centered construction because
  it retains about 524 kb from each deletion exterior and keeps the target gene.
- LT04 is asymmetric: DLX5/6 are about 0.82 Mb beyond the right breakpoint, so
  the ALT retains 20 kb left context and 1,028,576 bp right context.  This fits
  the entire 105,936 bp REF deletion plus DLX5/6 in one 1 Mb analysis context.
- LT03 replaces the previous source-ambiguous FOXF1 interval with patient 144.3.
- LT05 replaces the synthetic STIL-TAL1 coordinates with patient 186 type-d1.
  Its primary endpoint is TAL1 body transcription and STIL-TAL1 initiation/
  splicing, not preservation of every base in the reference TAL1 annotation.

## Primary evidence

- LMNB1: Giorgio et al., *Human Molecular Genetics* (2015),
  DOI `10.1093/hmg/ddu730`.
- PAX6: Li et al., *BMC Ophthalmology* (2023),
  DOI `10.1186/s12886-023-03147-1`.
- FOXF1: Szafranski et al., *Clinical Epigenetics* (2016),
  DOI `10.1186/s13148-016-0278-2`.
- DYNC1I1/DLX5/6: Tayebi et al., *Journal of Medical Genetics* (2014),
  DOI `10.1136/jmedgenet-2013-102142`.
- STIL-TAL1: Bash et al., *Blood* (1993), PMID `8255100`; patient 186 has a
  clean type-d1 junction in the published junction table.
- FOXL2: D'haene et al., *PLoS Genetics* (2009),
  DOI `10.1371/journal.pgen.1000522`.
