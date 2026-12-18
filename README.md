# barcode-fetch-iNat

[![CI](https://github.com/bthorson1029/barcode-fetch-iNat/actions/workflows/ci.yml/badge.svg)](https://github.com/bthorson1029/barcode-fetch-iNat/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)

Fetch **DNA barcode** sequences (ITS, LSU, TEF1, RPB1, RPB2, COI, rbcL, and more) from
[iNaturalist](https://www.inaturalist.org) observations and
[NCBI GenBank](https://www.ncbi.nlm.nih.gov/genbank/), and write them, combined, to FASTA
files.

Given one or more iNaturalist taxon IDs, the script:

1. finds every iNaturalist observation of each taxon with a barcode observation field filled in,
2. finds every GenBank record for each matching NCBI taxon that is annotated with that locus,
3. drops GenBank records that are copies of an iNaturalist observation already fetched, and
4. writes one FASTA file per locus, with all taxa and sources combined, ready for alignment, BLAST, or phylogenetic work.

## What is ITS?

The **internal transcribed spacer** (ITS) is the standard DNA barcode region for fungi. A
growing number of iNaturalist observers sequence their collections and record the result in
the community "DNA Barcode ITS" observation field (field ID `2330`). That data is public, but
there is no built-in way to export it in bulk — this tool does that, and adds the matching
published sequences from GenBank.

Many observers also record secondary loci in their own observation fields: LSU, TEF1, RPB1 and
RPB2 for multi-locus fungal phylogenies, COI for animals, rbcL for plants. ITS is the default,
and `--locus` fetches any of the others.

## Requirements

- Python 3.10 or newer
- [`requests`](https://pypi.org/project/requests/)

## Installation

```bash
git clone https://github.com/bthorson1029/barcode-fetch-iNat.git
cd barcode-fetch-iNat
pip install -r requirements.txt
```

Using a virtual environment is recommended:

```bash
python -m venv .venv && source .venv/bin/activate
```

On Windows, activate with `.venv\Scripts\activate` instead.

## Usage

Find the numeric taxon ID in the iNaturalist taxon page URL — for
`inaturalist.org/taxa/48715-Amanita-muscaria`, the ID is `48715`.

```bash
python fetch_barcodes.py --taxon-id 48715
```

Fetch a different locus, or several at once (one FASTA file each):

```bash
python fetch_barcodes.py --taxon-id 48715 --locus LSU
```

```bash
python fetch_barcodes.py --taxon-id 48715 --locus ITS LSU TEF1 RPB2
```

Combine several taxa into the same file by listing their IDs:

```bash
python fetch_barcodes.py --taxon-id 48715 1678285
```

Fetch from only one source:

```bash
python fetch_barcodes.py --taxon-id 48715 --source inat
```

```bash
python fetch_barcodes.py --taxon-id 48715 --source genbank
```

Because a taxon ID matches everything beneath it, pointing the tool at a genus (or higher)
pulls barcodes for the whole clade in one pass. For large clades, GenBank can hold far more
records than the default download cap of 5,000 per taxon and locus; raise it with `--genbank-max`.

### Loci

| Locus | iNaturalist field | Field ID | Notes |
| --- | --- | --- | --- |
| `ITS` (default) | DNA Barcode ITS | [`2330`](https://www.inaturalist.org/observation_fields/2330) | Fungal barcode |
| `LSU` | DNA Barcode LSU | [`14524`](https://www.inaturalist.org/observation_fields/14524) | Nuclear large subunit rRNA (28S) |
| `SSU` | DNA Barcode 18S | [`14900`](https://www.inaturalist.org/observation_fields/14900) | Nuclear small subunit rRNA (18S) |
| `TEF1` | DNA Barcode TEF1 | [`14901`](https://www.inaturalist.org/observation_fields/14901) | Translation elongation factor 1-alpha |
| `RPB1` | DNA Barcode RPB1 | [`16101`](https://www.inaturalist.org/observation_fields/16101) | RNA polymerase II largest subunit |
| `RPB2` | DNA Barcode RPB2 | [`14019`](https://www.inaturalist.org/observation_fields/14019) | RNA polymerase II second-largest subunit |
| `COI` | DNA Barcode COI | [`824`](https://www.inaturalist.org/observation_fields/824) | Animal barcode |
| `rbcL` | DNA Barcode Sequence (RBCL) | [`19269`](https://www.inaturalist.org/observation_fields/19269) | Plant barcode |

Locus names are case-insensitive. Run `python fetch_barcodes.py --list-loci` to print this
table.

For each locus, iNaturalist has several fields made by different users. The tool uses the
most widely used one. To fetch any other field, give its exact name with `--field-name`, and
optionally its ID with `--field-id`. Custom fields are fetched from iNaturalist only. You can
[browse barcode fields](https://www.inaturalist.org/observation_fields?q=DNA+Barcode) on
iNaturalist.

```bash
python fetch_barcodes.py --taxon-id 48715 --field-name "DNA Barcode ITS #2" --field-id 15771
```

### Options

| Flag | Required | Default | Description |
| --- | --- | --- | --- |
| `--taxon-id` | **yes** | — | One or more iNaturalist numeric taxon IDs, from the taxon page URL. Several taxa are combined into the same file. |
| `--locus` | no | `ITS` | One or more built-in loci (see above). |
| `--source` | no | `inat genbank` | Fetch from `inat`, `genbank`, or both. |
| `--output` | no | see [Output](#output) | Output FASTA filename, single locus only. Only the filename is used; see the note below. |
| `--field-name` | no | — | Exact name of any other iNaturalist observation field to fetch instead of `--locus`. |
| `--field-id` | no | — | Numeric ID of the `--field-name` field, for exact matching. |
| `--ncbi-taxid` | no | looked up | NCBI taxonomy ID to search GenBank with, one per `--taxon-id` in the same order, or `auto` to look one up; see below. |
| `--genbank-max` | no | `5000` | Maximum GenBank records to download per taxon and locus. |
| `--ncbi-api-key` | no | `$NCBI_API_KEY` | [NCBI API key](https://support.nlm.nih.gov/kbArticle/?pn=KA-05317), for faster GenBank downloads. |
| `--ncbi-email` | no | `$NCBI_EMAIL` | Contact email that NCBI asks API users to send. |
| `--list-loci` | no | — | Print the built-in loci and exit. |

## How GenBank records are chosen

- **Sections, species complexes, and similar ranks.** NCBI mostly lacks the ranks between species
  and genus, and the names can mislead: section *Amanita* has the same name as its genus. So for
  a complex, subsection, section, or subgenus, the tool takes the list of species iNaturalist
  places in it and searches GenBank for each of them. The same happens for a higher rank that
  NCBI doesn't have. Species that aren't in NCBI are listed in the output. GenBank records
  identified only to genus ("*Amanita* sp.") can't be assigned to a section, so they aren't
  included.
- **Different names for the same species.** If a species isn't in NCBI under its iNaturalist
  name, the synonyms listed by both iNaturalist and NCBI are tried, and any match is printed
  (*Phellinus everhartii* is *Meganotus everhartii* at NCBI). The FASTA header uses the
  iNaturalist name, with the GenBank accession to trace the original record. If NCBI files the species under another species that iNaturalist keeps separate,
  that match is reported but not used, because the records could belong to either one.
- **Other taxa.** The iNaturalist taxon's scientific name is looked up in the
  [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy). If the name belongs to several taxa
  (*Bacillus* is both a bacterium and a stick insect), the one whose lineage best matches the
  iNaturalist lineage is used. Provisional iNaturalist names such as
  *Amanita sp. 'pallidorubescens'* are usually not in NCBI, so GenBank is skipped with a
  message. Pass `--ncbi-taxid` to choose the NCBI taxon yourself, for example the genus. With
  several taxa, give one value per taxon in the same order, using `auto` for the ones to look
  up: `--taxon-id 48715 1678285 --ncbi-taxid auto 41955`.
- **Locus.** Records are searched by gene and product names, then each record's feature table
  is checked. Only records with a feature annotated as the locus are kept, and **each sequence
  is trimmed to that feature**: a record covering ITS1-5.8S-ITS2-LSU gives its ITS region to
  the ITS file and its LSU region to the LSU file. ITS records described only as "contains
  internal transcribed spacer…" are kept whole. Regions shorter than a minimum length (100 bp
  for ITS, 200–300 bp for the others) are dropped, so an ITS record with a short LSU tail does
  not end up in the LSU file.
- **Nuclear rRNA only.** Mitochondrial and plastid genes are often annotated with the same names
  as the nuclear `LSU` and `SSU`, but they can't be aligned with them. GenBank records labelled
  as mitochondrial or plastid are skipped for these two loci. For `LSU`, unlabelled ones are
  also recognized by their sequence.
- **Skipped records.** Records over 10,000 bp (genomes, contigs) are not downloaded. Records
  marked `UNVERIFIED` by NCBI, which carry only a "similar to…" note instead of a gene
  annotation, are skipped.
- **Duplicates.** Many iNaturalist sequences are also deposited in GenBank, and the GenBank
  record usually cites the observation (for example `isolate="OMDL iNat # 171822039"`). When a
  GenBank record cites an iNaturalist observation that is already in the file, the GenBank copy
  is dropped and its accession is added to the iNaturalist record's header. Records that are
  identical in sequence but don't cite each other are kept, because different specimens often
  share a sequence.

## Notes on behavior

- **Run it from the repository root.** The output directory `iNat-barcodes/` is resolved
  relative to your current working directory, not to the script's location.
- **`--output` takes a filename, not a path.** Anything you pass is reduced to its basename,
  so the file always lands inside `iNat-barcodes/`.
- **Existing files are overwritten** without prompting.
- The tool waits **1 second between iNaturalist requests** and keeps to NCBI's limit of
  3 requests per second (10 with an API key). Please leave those delays in place.
- No authentication is needed — the tool only reads public endpoints.

## Output

Each locus is written to its own file, `iNat-barcodes/<binomial>_<taxon_id>_<locus>.fasta`
(for example `Amanita_muscaria_48715_LSU.fasta`). Several taxa share one file named after their
IDs, `combined_<taxon_id>_<taxon_id>_<locus>.fasta`; lists of more than five IDs are shortened
to a count and a short hash, so use `--output` if you want a readable name. If the taxa overlap
(a genus and one of its species), each record is still written only once.

A custom `--field-name` uses the field name as the locus part of the filename. Within a file, iNaturalist records come first, then GenBank
records, each as one header line followed by one sequence line, with a blank line between
records. All whitespace in headers is collapsed to underscores:

| Source | Header |
| --- | --- |
| iNaturalist | `>iNat<observation_id>_<binomial>_<place>` |
| iNaturalist, also in GenBank | `>iNat<observation_id>_<accession>_<binomial>_<place>` |
| GenBank | `><accession>_<organism>_<country>` |

```
>iNat123456789_Amanita_muscaria_Example_County,_State,_US
ACGTACGTACGTNNNNACGTACGTRYSWKMACGTACGTACGT

>iNat987654321_XX000001.1_Amanita_sp._location_unknown
ACGTTTGCAACGTACGT-------ACGTACGTACGTACGTAC

>XX000002.1_Amanita_muscaria_USA:_Example_County
ACGTACGTTTGCAACGTACGTACGTACGTACGTAC
```

Sequences are uppercased and stripped down to IUPAC nucleotide characters
(`A C G T U R Y S W K M B D H V N -`); anything else is discarded. iNaturalist observations
whose barcode field is present but empty are skipped.

The `iNat-barcodes/` directory is intentionally listed in `.gitignore` — see below.

## Data, licensing, and etiquette

**The MIT license in this repository covers the code only.** It does not cover any data you
fetch with it.

Sequences and locality strings retrieved from iNaturalist are contributed by individual
observers, each of whom chooses their own license (CC0, CC-BY, CC-BY-NC, or all rights
reserved — it varies per observation). FASTA headers produced by this tool also embed each
observation's `place_guess` field verbatim, which is free text and occasionally contains a
precise address.

GenBank data is freely available, but NCBI notes that submitters may claim rights in their
sequences; see the [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/). Cite
GenBank records by accession.

If you intend to redistribute, publish, or deposit fetched sequences, you are responsible for
checking the license and locality sensitivity of each source record. Please credit the
original observers, submitters, iNaturalist, and NCBI. See the
[iNaturalist Terms of Service](https://www.inaturalist.org/pages/terms) and
[Community Guidelines](https://www.inaturalist.org/pages/community+guidelines).

For that reason, this repository ships **no fetched data** — the example output above is
fabricated. Run the tool yourself to generate your own.

## Contributing

Bug reports and pull requests are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) and the
[Code of Conduct](CODE_OF_CONDUCT.md). Run the offline tests with
`python -m unittest discover -s tests`.

## License

[MIT](LICENSE) © bthorson1029
