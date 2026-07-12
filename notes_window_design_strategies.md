# AlphaGenome Window Design Strategies

## 0. Deletion size and choice of modeling strategy

AlphaGenome accepts a fixed 1,048,576 bp DNA context.  The practical cutoff
is therefore not simply whether the deletion itself is smaller or larger than
1 Mb.  The deciding question is whether the deletion **plus enough sequence on
both sides to retain the target gene and relevant regulatory elements** can be
represented and compared within that context.

### Method A: complete deletion allele modeling

Also called a **variant-centered REF/ALT comparison**.

Applicable situation:

- Prefer this when the deletion and the required left/right regulatory context
  can fit within the model context, or when a native deletion-variant scoring
  workflow can construct a valid matched REF/ALT comparison.
- It is usually more feasible for deletions substantially smaller than 1 Mb,
  but `deletion < 1 Mb` alone does not guarantee that it fits.  For example, a
  400 kb deletion with 500 kb of desired context on each side spans 1.4 Mb in
  REF and cannot be fully contained in one 1 Mb REF window.

Design:

```text
REF: left flank | complete sequence that will be deleted | right flank
ALT: left flank | new junction | right flank
```

Advantages:

- Represents the whole deletion and both breakpoints in a unified analysis.
- Makes it easier to assess loss of elements inside the deletion as well as the
  new junction.
- Provides the most direct REF-versus-ALT interpretation when homologous
  sequence positions are correctly mapped.

Disadvantages:

- The deletion plus biologically necessary flanks may exceed 1,048,576 bp even
  when the deletion itself is below 1 Mb.
- REF and ALT have different sequence lengths, so padding/cropping and
  coordinate remapping must be handled carefully.
- A window chosen only to make the variant fit may omit the target promoter,
  enhancer, or TAD boundary needed to answer the biological question.

### Method B: breakpoint-centered synthetic junction modeling

Also called a **junction-aware allele reconstruction**.

Applicable situation:

- Use this when the two breakpoints and required context cannot coexist in one
  normal REF window; this is the standard practical strategy for the >1 Mb
  deletions studied in this project.
- It specifically tests whether deletion creates a new local neighborhood, for
  example bringing a distal enhancer close to FGF9.

Design for a 1,048,576 bp input:

```text
REF-left:  524,288 bp before left breakpoint + 524,288 bp after it
REF-right: 524,288 bp before right breakpoint + 524,288 bp after it
ALT:       524,288 bp outside the left breakpoint
           + 524,288 bp outside the right breakpoint
           (joined at the center)
```

Advantages:

- Reconstructs the actual novel adjacency created by a deletion larger than
  the model context.
- Places the target gene and the hijacked regulatory sequence in the same ALT
  input, enabling predictions of expression and local regulatory rewiring.
- The separate REF-left and REF-right inputs document the original contexts of
  both sides.

Disadvantages:

- It is a local approximation and cannot reproduce the complete chromosome-wide
  or full-TAD consequence of a very large deletion.
- ALT coordinates do not have one continuous hg38 coordinate system after the
  junction.
- Only compare a target gene quantitatively with the REF input containing the
  homologous gene sequence: FGF9 uses `ALT vs REF-left`; a target on the right
  side would use `ALT vs REF-right`.  The other REF is contextual evidence and
  must not be subtracted bin-by-bin as if its coordinates were homologous.

### Summary

| Situation | Preferred strategy | Main question answered |
|---|---|---|
| Deletion plus required flanks fits the model context | Complete deletion allele modeling | What is the combined effect of losing the interval and forming the junction? |
| Two breakpoints plus required context do not fit | Breakpoint-centered synthetic junction | What new local regulatory interaction is created at the junction? |
| Full TAD is larger than the input in either design | Multiple complementary windows and cautious interpretation | Is there convergent local evidence for domain rewiring? |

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
