# AlphaGenome Window Design Strategies

## 1. Gene-Centered Window

Question:
Does a sequence context change affect FGF9 prediction?

Design:
Use a 1,048,576 bp window centered on FGF9 or the FGF9 promoter.

Limitation for this deletion:
The deletion right breakpoint is too far from FGF9 to fit inside a normal
REF gene-centered window. So a simple REF gene-centered window cannot directly
test the right-breakpoint sequence effect.

Useful variant:
ALT gene-centered / junction-aware window: keep FGF9 in the sequence and
splice in the post-deletion right-side sequence if it fits within 1,048,576 bp.

## 2. Junction-Centered Window

Question:
After deletion, does the new breakpoint junction create a new regulatory
context near FGF9?

Design:
Compare:

```text
ALT-junction vs REF-left
```

Where:

```text
REF-left =
normal hg38 sequence around the left breakpoint, containing FGF9

ALT-junction =
left-side sequence containing FGF9
+
right-side sequence brought next to it after deletion
```

This is the current first experiment.

## 3. TAD-Centered Window

Question:
Does the deletion alter the regulatory domain around FGF9, consistent with a
neo-TAD or enhancer-hijacking mechanism?

Design:
First identify TAD boundaries, especially the TAD containing FGF9.

Then build matched REF and ALT windows around the most relevant TAD/domain:

```text
ALT-TAD-window vs REF-TAD-window
```

Priority:
Use this once TAD boundary data are available. If TAD data are unavailable,
start with the junction-centered comparison.
