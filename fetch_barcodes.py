#!/usr/bin/env python3
"""
fetch_barcodes.py

Searches iNaturalist for all observations of a given taxon that have a DNA
barcode observation field filled (ITS by default, or any other locus), then
writes each barcode sequence to a FASTA file -- one file per locus.

Usage:
    python fetch_barcodes.py --taxon-id 1678285
    python fetch_barcodes.py --taxon-id 1678285 --locus LSU
    python fetch_barcodes.py --taxon-id 1678285 --locus ITS LSU TEF1 RPB2
    python fetch_barcodes.py --taxon-id 1678285 --field-name "DNA Barcode ITS #2"
    python fetch_barcodes.py --list-loci

Arguments:
    --taxon-id    (required) iNaturalist numeric taxon ID.
                  Find it in the taxon URL: inaturalist.org/taxa/<ID>
    --locus       (optional) One or more built-in loci to fetch (see
                  --list-loci). Defaults to ITS.
    --output      (optional) Output FASTA filename, only when fetching a single
                  locus. Only the filename is used; the file is always written
                  inside the iNat-barcodes/ folder.
                  Defaults to: <binomial>_<taxon_id>_<locus>.fasta
    --field-name  (optional) Fetch a custom iNaturalist observation field by its
                  exact name instead of a built-in locus.
    --field-id    (optional) Numeric ID of the custom field, used together with
                  --field-name for exact matching.
    --list-loci   Print the built-in loci and their iNaturalist fields, then exit.

Dependencies:
    pip install requests
"""

import argparse
import os
import re
import time
from typing import List, NamedTuple, Optional

import requests

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

BASE_URL      = "https://api.inaturalist.org/v1"
PER_PAGE      = 200    # max allowed by iNat v1 API
REQUEST_DELAY = 1.0    # seconds between API requests
OUTPUT_DIR    = "iNat-barcodes"


class Locus(NamedTuple):
    label:      str            # short name used on the command line and in filenames
    field_id:   Optional[int]  # iNaturalist observation field ID
    field_name: str            # exact iNaturalist observation field name
    note:       str = ""


# The most widely used iNaturalist barcode fields for each locus. Look a field
# up at https://www.inaturalist.org/observation_fields/<field_id>.
LOCI = [
    Locus("ITS",  2330,  "DNA Barcode ITS",             "Fungal barcode (ITS1-5.8S-ITS2)"),
    Locus("LSU",  14524, "DNA Barcode LSU",             "Nuclear large subunit rRNA (28S)"),
    Locus("SSU",  14900, "DNA Barcode 18S",             "Nuclear small subunit rRNA (18S)"),
    Locus("TEF1", 14901, "DNA Barcode TEF1",            "Translation elongation factor 1-alpha"),
    Locus("RPB1", 16101, "DNA Barcode RPB1",            "RNA polymerase II largest subunit"),
    Locus("RPB2", 14019, "DNA Barcode RPB2",            "RNA polymerase II second-largest subunit"),
    Locus("COI",  824,   "DNA Barcode COI",             "Animal barcode (cytochrome c oxidase I)"),
    Locus("rbcL", 19269, "DNA Barcode Sequence (RBCL)", "Plant barcode (RuBisCO large subunit)"),
]
LOCI_BY_KEY = {locus.label.lower(): locus for locus in LOCI}

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------

def parse_locus(value: str) -> Locus:
    try:
        return LOCI_BY_KEY[value.lower()]
    except KeyError:
        raise argparse.ArgumentTypeError(
            f"unknown locus {value!r} (choose from: "
            f"{', '.join(locus.label for locus in LOCI)}; "
            "or use --field-name for any other iNaturalist field)"
        ) from None


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Fetch DNA barcode sequences (ITS, LSU, TEF1, COI, ...) from "
                    "iNaturalist and write them to FASTA, one file per locus.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python fetch_barcodes.py --taxon-id 1678285\n"
            "  python fetch_barcodes.py --taxon-id 1678285 --locus LSU\n"
            "  python fetch_barcodes.py --taxon-id 1678285 --locus ITS LSU TEF1 RPB2\n"
            "  python fetch_barcodes.py --taxon-id 1678285 --output pallidorubescens.fasta\n"
            '  python fetch_barcodes.py --taxon-id 47219 --field-name "DNA Barcode ITS #2"\n'
            "  python fetch_barcodes.py --list-loci\n"
        ),
    )
    parser.add_argument(
        "--taxon-id",
        type=int,
        help="iNaturalist numeric taxon ID (found in the taxon page URL). Required.",
    )
    parser.add_argument(
        "--locus",
        type=parse_locus,
        nargs="+",
        metavar="LOCUS",
        default=None,
        help="One or more built-in loci to fetch, case-insensitive "
             f"({', '.join(locus.label for locus in LOCI)}). Default: ITS.",
    )
    parser.add_argument(
        "--output",
        type=str,
        default=None,
        help="Output FASTA filename (written inside iNat-barcodes/); only valid "
             "with a single locus. Defaults to <binomial>_<taxon_id>_<locus>.fasta.",
    )
    parser.add_argument(
        "--field-name",
        type=str,
        default=None,
        help="Fetch a custom iNaturalist observation field by its exact name, "
             "instead of a built-in locus.",
    )
    parser.add_argument(
        "--field-id",
        type=int,
        default=None,
        help="Numeric ID of the custom field; requires --field-name.",
    )
    parser.add_argument(
        "--list-loci",
        action="store_true",
        help="List the built-in loci and their iNaturalist fields, then exit.",
    )
    return parser


def resolve_loci(args: argparse.Namespace, parser: argparse.ArgumentParser) -> List[Locus]:
    """Turn the parsed arguments into the list of loci to fetch."""
    if args.field_id is not None and not args.field_name:
        parser.error("--field-id requires --field-name (the exact iNaturalist field name).")

    if args.field_name:
        if args.locus:
            parser.error("use either --locus or --field-name, not both.")
        field_name = args.field_name.strip()
        label = sanitize_for_filename(field_name) or "custom"
        return [Locus(label, args.field_id, field_name)]

    loci = []
    for locus in args.locus or [LOCI_BY_KEY["its"]]:
        if locus not in loci:
            loci.append(locus)
    return loci


def print_loci() -> None:
    print("Built-in loci (use with --locus):\n")
    print(f"  {'Locus':<6} {'Field ID':>8}  {'iNaturalist field':<29} Description")
    for locus in LOCI:
        print(f"  {locus.label:<6} {locus.field_id:>8}  {locus.field_name:<29} {locus.note}")
    print(
        "\nFor any other iNaturalist observation field, pass its exact name with\n"
        "--field-name (and optionally its numeric ID with --field-id). Browse fields at\n"
        "https://www.inaturalist.org/observation_fields?q=DNA+Barcode"
    )

# ---------------------------------------------------------------------------
# API helpers
# ---------------------------------------------------------------------------

def fetch_page(
    taxon_id: int,
    field_name: str,
    id_above: Optional[int] = None,
    page: int = 1,
) -> dict:
    """
    Fetch one page of observations for the given taxon, filtered server-side
    to only those that have the named observation field set (any value).
    Uses cursor-style pagination via id_above after the first page.
    """
    params = {
        "taxon_id": taxon_id,
        "per_page": PER_PAGE,
        "order_by": "id",
        "order":    "asc",
        # Empty value => "has this field with any value". This filters on the
        # server so we never page through observations that lack a barcode.
        f"field:{field_name}": "",
    }
    if id_above is not None:
        params["id_above"] = id_above
    else:
        params["page"] = page

    resp = requests.get(
        f"{BASE_URL}/observations",
        params=params,
        timeout=30,
        headers={"Accept": "application/json"},
    )
    resp.raise_for_status()
    return resp.json()


def fetch_observations(taxon_id: int, field_name: str) -> List[dict]:
    """Fetch every observation of the taxon that has the named field set."""
    print("Fetching page 1 ...", end=" ", flush=True)
    data = fetch_page(taxon_id, field_name, page=1)

    total_results = data.get("total_results", 0)
    print(f"{total_results} observations with the {field_name!r} field.")

    all_observations = data.get("results", [])
    last_id = all_observations[-1]["id"] if all_observations else None

    while len(all_observations) < total_results and last_id is not None:
        time.sleep(REQUEST_DELAY)
        fetched_so_far = len(all_observations)
        upper = min(fetched_so_far + PER_PAGE, total_results)
        print(
            f"Fetching observations {fetched_so_far + 1}-{upper} "
            f"(id_above={last_id}) ...",
            end=" ", flush=True,
        )
        data    = fetch_page(taxon_id, field_name, id_above=last_id)
        results = data.get("results", [])
        print(f"got {len(results)} records.")

        if not results:
            break

        all_observations.extend(results)
        last_id = results[-1]["id"]

    return all_observations


def fetch_taxon_name(taxon_id: int) -> Optional[str]:
    """
    Return the scientific name (binomial) for a taxon ID, or None if it
    cannot be resolved.
    """
    resp = requests.get(
        f"{BASE_URL}/taxa/{taxon_id}",
        timeout=30,
        headers={"Accept": "application/json"},
    )
    resp.raise_for_status()
    results = resp.json().get("results", [])
    if results:
        return (results[0].get("name") or "").strip() or None
    return None

# ---------------------------------------------------------------------------
# Sequence helpers
# ---------------------------------------------------------------------------

def extract_barcode(observation: dict, field_id: Optional[int], field_name: str) -> Optional[str]:
    """
    Return the barcode sequence from an observation's ofvs list,
    or None if the field is absent or empty.
    Matches by field ID first, then falls back to an exact (case-insensitive)
    field name match, so that e.g. "DNA Barcode ITS" never picks up
    "DNA Barcode ITS #2".
    """
    ofvs = observation.get("ofvs", [])
    match = None
    if field_id is not None:
        match = next((o for o in ofvs if o.get("field_id") == field_id), None)
    if match is None:
        wanted = field_name.strip().lower()
        match = next(
            (o for o in ofvs if (o.get("name") or "").strip().lower() == wanted),
            None,
        )
    if match is None:
        return None
    value = (match.get("value") or "").strip()
    return value if value else None


def clean_sequence(seq: str) -> str:
    """
    Strip whitespace and non-IUPAC characters, then uppercase.
    Valid characters: A C G T U R Y S W K M B D H V N -
    """
    seq = re.sub(r"\s+", "", seq).upper()
    seq = re.sub(r"[^ACGTURYSWKMBDHVN\-]", "", seq)
    return seq


def get_binomial(obs: dict) -> str:
    """
    Return the scientific name (binomial) recorded on an observation,
    or "sp." if the taxon is missing.
    """
    taxon = obs.get("taxon") or {}
    return (taxon.get("name") or "").strip() or "sp."


def make_fasta_header(obs: dict) -> str:
    """
    Build a FASTA header with underscores between every word:
    >iNat<obs_id>_<binomial>_<place>
    """
    obs_id    = obs.get("id", "unknown")
    binomial  = get_binomial(obs)
    place     = obs.get("place_guess") or "location_unknown"
    title     = f"iNat{obs_id} {binomial} {place}"
    title     = re.sub(r"\s+", "_", title.strip())
    return f">{title}"


def sanitize_for_filename(name: str) -> str:
    """
    Make a string safe for use in a filename: collapse whitespace to
    underscores and drop characters that are awkward across filesystems.
    """
    name = re.sub(r"\s+", "_", name.strip())
    name = re.sub(r"[^A-Za-z0-9._-]", "", name)
    return name

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def fetch_locus(taxon_id: int, locus: Locus, output: str) -> int:
    """Fetch one locus and write it to `output`. Returns the record count."""
    id_text = f"ID {locus.field_id}" if locus.field_id is not None else "ID not given"
    print(f"=== {locus.label} ===")
    print(f"Field:        {locus.field_name!r} ({id_text})")
    print(f"Output file:  {output}\n")

    all_observations = fetch_observations(taxon_id, locus.field_name)

    if not all_observations:
        print(
            f"\nNo observations with the {locus.field_name!r} field. Suggestions:\n"
            "  - Confirm the taxon ID is correct at: "
            f"https://www.inaturalist.org/taxa/{taxon_id}\n"
            "  - For a custom --field-name, it must match the iNaturalist\n"
            "    observation field name exactly.\n"
            "  - The taxon may be inactive or merged, or nobody has recorded\n"
            "    this locus for it yet."
        )
        return 0

    print(f"\nRetrieved {len(all_observations)} observations total.")

    records = []
    for obs in all_observations:
        barcode = extract_barcode(obs, locus.field_id, locus.field_name)
        if barcode:
            seq = clean_sequence(barcode)
            if seq:
                records.append((obs, seq))

    print(f"Observations with a non-empty barcode: {len(records)}")

    if not records:
        print(
            "\nNo barcode sequences found. Possible causes:\n"
            "  - The field ID does not match the field name.\n"
            "  - Observations have the field but the value is blank."
        )
        return 0

    with open(output, "w", encoding="utf-8") as fh:
        for obs, seq in records:
            fh.write(make_fasta_header(obs) + "\n")
            fh.write(seq + "\n")
            fh.write("\n")

    print(f"\nWrote {len(records)} FASTA records to: {output}")
    return len(records)


def main():
    parser = build_parser()
    args = parser.parse_args()

    if args.list_loci:
        print_loci()
        return

    if args.taxon_id is None:
        parser.error("--taxon-id is required.")

    loci = resolve_loci(args, parser)
    if args.output and len(loci) > 1:
        parser.error("--output can only be used with a single locus.")

    taxon_id = args.taxon_id

    # Resolve the taxon's binomial for filename/record keeping.
    print("Resolving taxon name ...", end=" ", flush=True)
    try:
        binomial = fetch_taxon_name(taxon_id)
    except requests.RequestException as exc:
        binomial = None
        print(f"could not resolve ({exc}).")
    else:
        print(binomial or "not found.")

    print(f"Taxon ID:     {taxon_id}")
    print(f"Taxon name:   {binomial or 'unknown'}")
    print(f"Loci:         {', '.join(locus.label for locus in loci)}\n")

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    prefix = f"{sanitize_for_filename(binomial)}_" if binomial else "taxon_"

    summary = []
    for i, locus in enumerate(loci):
        if i:
            time.sleep(REQUEST_DELAY)
            print()
        if args.output:
            filename = os.path.basename(args.output)
        else:
            # <iNat-barcodes>/<binomial>_<taxon_id>_<locus>.fasta
            filename = f"{prefix}{taxon_id}_{locus.label}.fasta"
        output = os.path.join(OUTPUT_DIR, filename)
        summary.append((locus, fetch_locus(taxon_id, locus, output), output))

    if len(loci) > 1:
        print("\nSummary:")
        for locus, count, output in summary:
            where = output if count else "(no file written)"
            print(f"  {locus.label:<6} {count:>6} sequences  {where}")
    print("Done.")


if __name__ == "__main__":
    main()
