# Draft email to the collaborators: sampling and handling questions

*Drafted 2026-12-20. Not sent. Recipients and the greeting are left blank.*

**Subject:** IPNV methylation results — one question that decides how we read them

---

Hi [names],

The methylation analysis of the 18 head kidney samples is finished, including
a second sequencing run that tripled the depth. A short summary of where it
landed, and then one question I need your help with.

**What we found.** Infected fish are about 0.6 percentage points more
methylated than controls across the whole genome — the same on all 29
chromosomes, in gene bodies, in promoters, everywhere we look. It is small but
very consistent, and it survived every check we ran. What we did *not* find,
at either sequencing depth, is any specific gene or region that differs
between groups. Once that genome-wide shift is accounted for, nothing stands
out above what random relabelling of the fish produces, including in a
pre-specified list of 335 antiviral genes. Genetic background turned out to be
the largest source of variation between fish, about ten times larger than any
infection effect.

**The question.** A uniform shift like this has two very different
explanations, and our data cannot tell them apart:

1. **Biology** — infection changes the mix of cell types in head kidney, and
   different cell types have different methylation levels. This would be a
   real and interesting result.
2. **Handling** — if control and infected fish were sampled, dissected,
   frozen, extracted or prepared at different times or in different batches,
   that alone can produce a small uniform offset.

So: **were the control fish and the infected fish handled separately at any
stage?** Specifically —

- Were they sampled on the same day, in the same session, by the same person?
- Were the groups dissected or frozen in separate batches, or in a consistent
  order?
- Were DNA extractions and library preparations done in group order or in
  mixed batches, and did DNA yield, integrity (fragmentation) or input mass
  differ across groups? (G2 libraries show higher PCR duplication — ~21% vs
  ~17% in G1 and G6 — and mapping rate tracks overall methylation slightly.
  Fragment lengths in the sequenced libraries do not differ by group, so we
  have ruled out fragmentation, but not input mass or extraction batch.)
  If you have the extraction dates, QC metrics or plate layouts, those would
  settle it directly.

Even "we did them in group order, one group at a time" is a useful answer. We
are not looking for a problem — we are trying to work out which of the two
explanations to put in the paper, and the answer changes what we can claim.

**A few smaller things**, whenever convenient:

- **Tank per group.** Was each group in its own tank? If so, tank and
  treatment are confounded, which is worth stating in the methods.
- **Family structure.** The fish fall into two genetic groups of nine, which
  we called from the sequencing data. Are these two families, two strains, or
  something else? This is the biggest signal in the data and we would like to
  describe it correctly.
- **One odd sample.** `G1_HK5` (a control fish) is about 3 points less
  methylated than every other fish, consistently, in both sequencing runs. Its
  data quality is otherwise normal. Was anything different about that fish or
  that sample — size, condition, time to freezing, a repeat extraction?
- **Challenge details** for the methods: IPNV strain and dose, whether the
  controls got a mock challenge, and whether the G6 fish were still carrying
  virus before the seawater challenge.
- **Other data on the same fish.** Do RNA-seq, qPCR or viral load
  measurements exist for these 18 individuals? Expression data would let us
  test the cell-composition explanation directly, which is otherwise hard to
  do.

Happy to send the full results or walk through them on a call if that is
easier.

Best,
Steven

---

## Notes for me, not part of the email

- The batch question (including DNA yield/integrity and input mass) is the one
  that matters. The global shift is the only novel claim in the data set, and
  whether it reads as biology, handling, or a subtle library-quality gradient
  turns on the answer. Everything else is methods detail.
- Keep the framing non-accusatory: group-order processing is normal practice
  and is only a problem because the effect we are left with is small.
- If the answer is "yes, they were processed in group order", the honest
  reading is that the shift cannot be separated from handling, and the paper
  becomes the reference methylome plus a clearly hedged observation.
- If the answer is "no, fully mixed", the cell-composition explanation gets
  much stronger and the shift is worth writing up as a finding.
- RNA-seq on the same fish would be the single most valuable addition, and is
  worth asking about even though the answer is probably no.
