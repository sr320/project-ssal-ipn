# Target gene list

`target-genes.tsv` is the pre-specified gene list for the targeted
methylation tests (item C of `plan/additional-analyses.md`). It was built
from the NCBI annotation of Ssal_v3.1 by the rules in
`target-gene-patterns.tsv` (regular expressions on the gene description, and
one genomic region), and committed before any test was run on it.

The rules were written from general knowledge of the antiviral response and
of the IPNV resistance locus on ssa26; they have not been reviewed by the
project's collaborators. Change the rules, not the list, and rerun.
