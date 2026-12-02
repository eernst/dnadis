# Bundled 45S rDNA references

One 45S rDNA transcription unit per file, selected with `--rdna-ref NAME`
(`dnadis/detection/rdna.py:RDNA_REF_PRESETS`). `--rdna-ref` also takes any
FASTA file.

## `arabidopsis` (default): Arabidopsis thaliana

- **`athal-45s-ref.fa`**: the 45S ribosomal DNA repeat of *Arabidopsis
  thaliana* (Col-0), `CP002686.1:14195483-14204860` (9378 bp).
- **`athal-45s-features.tsv`**: sub-feature coordinates (18S, ITS1, 5.8S,
  ITS2, 25S), 1-based inclusive, from Gruendler et al. 1989; Unfried et al.
  1989; Unfried and Gruendler 1990; Cokus et al. 2008.
- Expected repeat unit: 5–25 kb.

The 45S locus is conserved enough for this unit to find rDNA in other
plants; a reference from a closer species finds more of it.

## `human`: Homo sapiens

- **`human-45s-ref.fa`**: positions 1–13,332 of GenBank KY962518.1, a
  complete 44,838 bp human rDNA unit from chromosome 21 (Kim et al. 2018,
  Nucleic Acids Res, PMID 29788454): 5′ETS, 18S, ITS1, 5.8S, ITS2, 28S and
  3′ETS. The intergenic spacer (positions 13,333–44,838) is left out: it
  carries Alu, L1 and HERV copies and simple repeats that occur throughout
  the genome, which would give rDNA hits outside the arrays.
- **`human-45s-features.tsv`**: the record's feature coordinates, 1-based
  inclusive.
- Expected repeat unit: 30–60 kb (human units are about 43–45 kb).

The feature TSVs place the rRNA genes on the query's rDNA consensus when
Infernal is not installed (the reference is aligned to the consensus and
each feature is carried over); with Infernal, its covariance models in
`dnadis/data/rfam/` are used instead.
