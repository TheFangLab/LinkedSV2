# Bundled data (embedded in the linkedsv executable)

| file | content | source / licence |
|---|---|---|
| `hg19.2D.blacklist.gz`, `hg38.2D.blacklist.gz` | barcode-overlap blacklists of LinkedSV 1.0.1 (b37 uses the hg19 file) | LinkedSV 1.0.1 (MIT) |
| `hg19_black_list.bed`, `b37_black_list.bed`, `hg38_black_list.bed` | 1D blacklists of LinkedSV 1.0.1 | LinkedSV 1.0.1 (MIT) |
| `alternative_contigs.txt` | names of alternative / decoy contigs | LinkedSV 1.0.1 (MIT) |
| `te_consensus.fa` | 36 consensus sequences used to classify the mates of insertion candidates: Alu (8), L1 (L1.3 full length + 3 Dfam end models), SVA (6), ERV (10), satellites (8) | Dfam (https://dfam.org, CC0 1.0); L1.3: GenBank L19088.1 |

`te_consensus.fa` headers: `>family|name|source:accession|offset|full_length`; for L1 end models `offset` places the
model on the full-length element (6,059 bp) for the insertion-size estimate. `dfam_raw/` holds the Dfam API
responses and the GenBank record it was built from (2026-11-14).

Reference gaps are not bundled: they are found in the reference FASTA (runs of >= 10 N).
