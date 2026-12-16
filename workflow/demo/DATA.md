# GeneGalleon plant demo v1

Use this archive with a matching GeneGalleon checkout and its prebuilt container.
Run `bash ./dev demo verify --data PATH` or `bash ./dev demo --data PATH`,
where PATH is this extracted directory or the original .tar.gz.

The source of the plant CDS, genomic sequence and exon coordinates is
GeneGalleon workspace/input (revision a7e44aca). See docs/test-dataset.md
and workspace/input/dataset_manifest in that repository. The recipe identifies
the exact source files by SHA-256 and names the original transcripts. Locus
coordinates in truth/loci.tsv are 1-based inclusive. Each selected isoform
has its own window with up to 2 kb of flanking sequence on each side.
CDS features are in transcription order. Use the genomic base at ambiguous
source positions. The taxonomy subset comes from the repository test fixture.

Marker and Variable sequences, synteny blocks, expression, read pairs, branch
times and continuous traits are simulated. The plant names identify the real
sequences only. The two RNA libraries sample the Marker subset of the first
two expression columns, with realized fragment counts in truth/fragments.tsv.
The gene-family analysis uses the complete simulated TPM matrix. The supplied
dated tree is an input for this analysis. These small examples test software
behavior and are unsuitable for biological inference.
