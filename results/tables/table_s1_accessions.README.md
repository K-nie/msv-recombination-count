# Supplementary Table S1: accessions of the 933 aligned genomes

`table_s1_accessions.csv` lists every genome in `data/processed/msv_935.aln.fasta`, in alignment
order, with its strain, host, country and collection year.

- Script: `scripts/74_table_s1_accessions.py` (Python 3.14.3, standard library only).
- Command, from the project root: `python3 scripts/74_table_s1_accessions.py`. The output is opened in
  exclusive-create mode, so a rerun stops instead of overwriting the table.
- Inputs: the alignment headers (`<accession>_<strain>_<clade>_<host>`) and
  `data/processed/msv_metadata.csv` (1,035 records, unique accessions), joined on accession.
- Parsing: headers are split on `_` and read from the right, because RefSeq accessions such as
  NC_075135 contain an underscore. Strain is the letter of an `MSV[A-K]` field, otherwise "unassigned".
  Host is the last field, empty where it is `NA`.
- Country is `country_raw` as recorded (one value carries a sub-region: "Spain: Gran Canaria").
  The collection year is `year`, falling back to the first four characters of `coll_date`; in this
  data the fallback filled no extra rows.
- Output (2026-12-08 run): 933 rows. Strain counts: A 760, B 66, F 38, unassigned 36, G 12, E 7, K 5, C 4,
  I 2, J 2, H 1. 847 rows have a country and 844 have a year (range 1979-2019). Hosts: maize 616,
  grass 206, none recorded 111.
- Caveat: NC_075135 (RefSeq, strain A) has no country or year in its record; its definition line reads
  "A[South Africa]", but the table keeps the recorded fields and does not infer from free text.
