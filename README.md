# barcode-fetch-iNat

[![CI](https://github.com/bthorson1029/barcode-fetch-iNat/actions/workflows/ci.yml/badge.svg)](https://github.com/bthorson1029/barcode-fetch-iNat/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)

Fetch **DNA barcode** sequences (ITS, LSU, TEF1, RPB1, RPB2, COI, rbcL, and more) from
[iNaturalist](https://www.inaturalist.org) observations and write them to FASTA files.

Given a taxon ID, the script finds every iNaturalist observation of that taxon that has a
barcode observation field filled in, cleans each sequence, and writes one FASTA file per locus,
ready for alignment, BLAST, or phylogenetic work.

## What is ITS?

The **internal transcribed spacer** (ITS) is the standard DNA barcode region for fungi. A
growing number of iNaturalist observers sequence their collections and record the result in
the community "DNA Barcode ITS" observation field (field ID `2330`). That data is public, but
there is no built-in way to export it in bulk — this tool does that.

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
`inaturalist.org/taxa/1678285-Amanita-pallidorubescens`, the ID is `1678285`.

```bash
python fetch_barcodes.py --taxon-id 1678285
```

Fetch a different locus, or several at once (one FASTA file each):

```bash
python fetch_barcodes.py --taxon-id 1678285 --locus LSU
```

```bash
python fetch_barcodes.py --taxon-id 1678285 --locus ITS LSU TEF1 RPB2
```

```bash
python fetch_barcodes.py --taxon-id 1678285 --output pallidorubescens.fasta
```

Because a taxon ID matches everything beneath it, pointing the tool at a genus (or higher)
pulls barcodes for the whole clade in one pass.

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
optionally its ID with `--field-id`. You can
[browse barcode fields](https://www.inaturalist.org/observation_fields?q=DNA+Barcode) on
iNaturalist.

```bash
python fetch_barcodes.py --taxon-id 1678285 --field-name "DNA Barcode ITS #2" --field-id 15771
```

### Options

| Flag | Required | Default | Description |
| --- | --- | --- | --- |
| `--taxon-id` | **yes** | — | iNaturalist numeric taxon ID, from the taxon page URL. |
| `--locus` | no | `ITS` | One or more built-in loci (see above). |
| `--output` | no | `<binomial>_<taxon_id>_<locus>.fasta` | Output FASTA filename, single locus only. Only the filename is used; see the note below. |
| `--field-name` | no | — | Exact name of any other iNaturalist observation field to fetch instead of `--locus`. |
| `--field-id` | no | — | Numeric ID of the `--field-name` field, for exact matching. |
| `--list-loci` | no | — | Print the built-in loci and exit. |

### Notes on behavior

- **Run it from the repository root.** The output directory `iNat-barcodes/` is resolved
  relative to your current working directory, not to the script's location.
- **`--output` takes a filename, not a path.** Anything you pass is reduced to its basename,
  so the file always lands inside `iNat-barcodes/`.
- **Existing files are overwritten** without prompting.
- The tool waits **1 second between paginated API requests** to stay polite to iNaturalist's
  free public API. Please leave that delay in place.
- No authentication is needed — the tool only reads public, unauthenticated endpoints.

## Output

Each locus is written to its own file, `iNat-barcodes/<binomial>_<taxon_id>_<locus>.fasta`
(for example `Amanita_pallidorubescens_1678285_LSU.fasta`). A custom `--field-name` uses the
field name as the locus part of the filename. Within a file, records are written one header line followed by one sequence
line, with a blank line between records. Headers are built as
`>iNat<observation_id>_<binomial>_<place>`, with all whitespace collapsed to underscores:

```
>iNat123456789_Amanita_muscaria_Example_County,_State,_US
ACGTACGTACGTNNNNACGTACGTRYSWKMACGTACGTACGT

>iNat987654321_Amanita_sp._location_unknown
ACGTTTGCAACGTACGT-------ACGTACGTACGTACGTAC
```

Sequences are uppercased and stripped down to IUPAC nucleotide characters
(`A C G T U R Y S W K M B D H V N -`); anything else in the field value is discarded.
Observations whose barcode field is present but empty are skipped.

The `iNat-barcodes/` directory is intentionally listed in `.gitignore` — see below.

## Data, licensing, and etiquette

**The MIT license in this repository covers the code only.** It does not cover any data you
fetch with it.

Sequences and locality strings retrieved from iNaturalist are contributed by individual
observers, each of whom chooses their own license (CC0, CC-BY, CC-BY-NC, or all rights
reserved — it varies per observation). FASTA headers produced by this tool also embed each
observation's `place_guess` field verbatim, which is free text and occasionally contains a
precise address.

If you intend to redistribute, publish, or deposit fetched sequences, you are responsible for
checking the license and locality sensitivity of each source observation. Please credit the
original observers and iNaturalist. See the
[iNaturalist Terms of Service](https://www.inaturalist.org/pages/terms) and
[Community Guidelines](https://www.inaturalist.org/pages/community+guidelines).

For that reason, this repository ships **no fetched data** — the example output above is
fabricated. Run the tool yourself to generate your own.

## Contributing

Bug reports and pull requests are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) and the
[Code of Conduct](CODE_OF_CONDUCT.md).

## License

[MIT](LICENSE) © bthorson1029
