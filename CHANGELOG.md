# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.3.1] - 2026-12-18

### Fixed

- `LSU` and `SSU` no longer include mitochondrial or plastid rRNA from GenBank, which uses the
  same product names as the nuclear genes. Unlabelled mitochondrial `LSU` records are recognized
  by their sequence.

## [0.3.0] - 2026-12-18

### Added

- Species that NCBI has under a different name are now found through the synonyms listed by
  iNaturalist and NCBI. Matches are printed, and the FASTA headers use the iNaturalist name. A
  match is not used when it would mix in a species that iNaturalist keeps separate.

### Fixed

- Sections, species complexes, and other ranks between species and genus now include GenBank
  records, found through the species that iNaturalist places in them. Before, GenBank was
  skipped for most of them. Where the name matched another NCBI taxon the wrong records were
  fetched: section *Amanita* gave the whole genus, and the *Trametes versicolor* complex gave
  only that species. The same species-by-species search is used for higher ranks NCBI lacks.

## [0.2.0] - 2026-12-18

### Added

- `--locus` fetches loci other than ITS: `LSU`, `SSU` (18S), `TEF1`, `RPB1`, `RPB2`, `COI`,
  and `rbcL`, each mapped to its most widely used iNaturalist observation field. Several loci
  can be fetched in one run, and each is written to its own FASTA file.
- `--list-loci` prints the built-in loci and their iNaturalist fields.
- GenBank as a second source. Each locus is also fetched from NCBI GenBank for the matching NCBI
  taxon and combined with the iNaturalist sequences in the same FASTA file. GenBank sequences are
  trimmed to the annotated locus region. GenBank records that cite an iNaturalist observation
  already in the file are dropped, and their accession is added to that observation's header.
- `--taxon-id` accepts several IDs and combines their sequences into the same FASTA file, named
  `combined_<taxon_ids>_<locus>.fasta` by default. Records shared by overlapping taxa are
  written once.
- `--source` selects `inat`, `genbank`, or both (the default).
- `--ncbi-taxid`, `--genbank-max`, `--ncbi-api-key`, and `--ncbi-email` options for GenBank.
- Retries with backoff when iNaturalist or NCBI rate-limits a request or returns a server error.
- Offline unit tests in `tests/`, run in CI.

### Changed

- Project renamed from `ITS-fetch-iNat` to `barcode-fetch-iNat`, since it now fetches more
  than ITS.
- Default output filename is now `<binomial>_<taxon_id>_<locus>.fasta` (was
  `barcodes_<taxon_id>_<binomial>.fasta`), so files sort by taxon name and loci don't
  overwrite each other. When the taxon name cannot be resolved the file is named
  `taxon_<taxon_id>_<locus>.fasta`.
- `--field-name` and `--field-id` no longer default to the ITS field. They now select a custom
  field in place of `--locus`. `--field-name` is required for a custom field, and `--field-id`
  requires it.
- `--output` can only be used when fetching a single locus.
- Python 3.10 or newer is now required. Python 3.9 is end-of-life and no longer available on
  CI runners.

### Fixed

- A taxon ID that does not exist on iNaturalist now gives a clear error instead of a traceback.
- Field-name matching is now exact (case-insensitive) instead of a substring match. Before,
  "DNA Barcode ITS" could pick up the value of "DNA Barcode ITS #2" or
  "Sequence Variant A (DNA Barcode ITS)" on the same observation.

## [0.1.0] - 2026-08-04

Initial public release.

### Added

- `fetch_barcodes.py`, a command-line tool that searches iNaturalist for all observations of a
  given taxon carrying the "DNA Barcode ITS" observation field and writes the sequences to a
  FASTA file.
- Server-side filtering on the observation field, so observations without a barcode are never
  paged through.
- Cursor-style pagination via `id_above`, with a 1-second delay between requests.
- Automatic taxon-name resolution for default output filenames
  (`barcodes_<taxon_id>_<binomial>.fasta`).
- Sequence cleaning to IUPAC nucleotide characters.
- `--taxon-id`, `--output`, `--field-id`, and `--field-name` options.
- Project documentation, MIT license, contribution guide, and GitHub Actions CI.

[Unreleased]: https://github.com/bthorson1029/barcode-fetch-iNat/compare/v0.3.1...HEAD
[0.3.1]: https://github.com/bthorson1029/barcode-fetch-iNat/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/bthorson1029/barcode-fetch-iNat/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/bthorson1029/barcode-fetch-iNat/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/bthorson1029/barcode-fetch-iNat/releases/tag/v0.1.0
