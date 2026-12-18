#!/usr/bin/env python3
"""
fetch_barcodes.py

Fetches DNA barcode sequences for one or more taxa from iNaturalist and NCBI
GenBank and writes them, combined, to one FASTA file per locus (ITS by default).

- iNaturalist: every observation of the taxon with the locus's barcode
  observation field filled in.
- GenBank: every nucleotide record for the matching NCBI taxon (or, for a
  section or species complex, its member species) that is annotated with the
  locus. Only the annotated locus region is kept, so a record that also covers
  neighbouring genes is trimmed to the locus.

A GenBank record that cites an iNaturalist observation already in the output
is treated as a duplicate: the iNaturalist record is kept and the GenBank
accession is added to its header.

Usage:
    python fetch_barcodes.py --taxon-id 1678285
    python fetch_barcodes.py --taxon-id 48715 1678285
    python fetch_barcodes.py --taxon-id 1678285 --locus ITS LSU TEF1 RPB2
    python fetch_barcodes.py --taxon-id 1678285 --source inat
    python fetch_barcodes.py --taxon-id 1678285 --field-name "DNA Barcode ITS #2"
    python fetch_barcodes.py --list-loci

Run with --help for every option.

Dependencies:
    pip install requests
"""

import argparse
import hashlib
import os
import re
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from typing import NamedTuple

import requests

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

BASE_URL      = "https://api.inaturalist.org/v1"
PER_PAGE      = 200    # max allowed by iNat v1 API
REQUEST_DELAY = 1.0    # seconds between iNaturalist requests
OUTPUT_DIR    = "iNat-barcodes"

NCBI_URL            = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
NCBI_TOOL           = "barcode-fetch-iNat"
NCBI_BATCH          = 200      # GenBank records per efetch request
NCBI_MAX_RECORD_LEN = 10000    # skip longer records (genomes, contigs)
DEFAULT_GENBANK_MAX = 5000     # default cap on GenBank records per taxon and locus

# iNaturalist rank levels. Ranks strictly between species and genus (species
# complex, subsection, section, subgenus) are rarely in the NCBI taxonomy, and
# often share their name with a different taxon there: section Amanita with the
# genus, or the Trametes versicolor complex with the species.
SPECIES_LEVEL = 10
GENUS_LEVEL   = 20
NCBI_NAMES_PER_SEARCH = 200    # species names per NCBI taxonomy search
MAX_SPECIES           = 5000   # largest taxon to search species by species

MAX_IDS_IN_FILENAME = 5        # longer taxon lists are shortened to a count and hash

SOURCES = ("inat", "genbank")


class Locus(NamedTuple):
    label:      str            # short name used on the command line and in filenames
    field_id:   int | None     # iNaturalist observation field ID
    field_name: str            # exact iNaturalist observation field name
    note:       str = ""
    # GenBank: Entrez search term, a regex that a feature's gene/product name
    # must match, whether to also match the feature's /note, and the minimum
    # length of the extracted region.
    genbank_term:     str | None = None
    genbank_feature:  str | None = None
    genbank_use_note: bool = False
    genbank_min_len:  int = 0
    # Nuclear rRNA loci share their GenBank names with the mitochondrial and
    # plastid genes, so records of those are skipped. Many are not labelled as
    # such: organelle_motif matches sequence found only in the organelle gene.
    nuclear_only:     bool = False
    organelle_motif:  str | None = None


def _any(*terms: str) -> str:
    return "(" + " OR ".join(terms) + ")"


# The most widely used iNaturalist barcode fields for each locus. Look a field
# up at https://www.inaturalist.org/observation_fields/<field_id>.
LOCI = [
    Locus(
        "ITS", 2330, "DNA Barcode ITS", "Fungal barcode (ITS1-5.8S-ITS2)",
        _any('"internal transcribed spacer"[All Fields]', "ITS1[All Fields]",
             "ITS2[All Fields]"),
        # Most ITS records are a single misc_RNA described only by a note such
        # as "contains ... internal transcribed spacer 1, 5.8S ...".
        r"internal transcribed spacer|\bits ?[12]\b|\b5\.8s\b",
        genbank_use_note=True, genbank_min_len=100,
    ),
    Locus(
        "LSU", 14524, "DNA Barcode LSU", "Nuclear large subunit rRNA (28S)",
        _any('"large subunit ribosomal RNA"[All Fields]', '"28S ribosomal RNA"[All Fields]',
             '"25S ribosomal RNA"[All Fields]', '"26S ribosomal RNA"[All Fields]')
        + " AND rRNA[Feature key]",
        r"large subunit ribosomal rna|\b2[568]s (?:ribosomal rna|rrna)\b|^lsu$",
        genbank_min_len=300, nuclear_only=True,
        # Nuclear LSU has AAGGTAGCCAAAT at the first site and lacks the second.
        organelle_motif=r"AAGGTAGC[AG]AAAT|GATAGCTGGTT[CT]TC",
    ),
    Locus(
        "SSU", 14900, "DNA Barcode 18S", "Nuclear small subunit rRNA (18S)",
        _any('"small subunit ribosomal RNA"[All Fields]', '"18S ribosomal RNA"[All Fields]')
        + " AND rRNA[Feature key]",
        r"small subunit ribosomal rna|\b18s (?:ribosomal rna|rrna)\b|^ssu$",
        genbank_min_len=300, nuclear_only=True,
    ),
    Locus(
        "TEF1", 14901, "DNA Barcode TEF1", "Translation elongation factor 1-alpha",
        _any("TEF1[Gene Name]", "TEF1A[Gene Name]", "EF1A[Gene Name]",
             '"translation elongation factor 1-alpha"[All Fields]',
             '"elongation factor 1-alpha"[All Fields]',
             '"elongation factor 1 alpha"[All Fields]'),
        r"\btef-?1(?:-?a|-?alpha)?\b|\bef-?1(?:-?a|-?alpha)\b|elongation factor 1[- ]?alpha",
        genbank_min_len=200,
    ),
    Locus(
        "RPB1", 16101, "DNA Barcode RPB1", "RNA polymerase II largest subunit",
        _any("RPB1[Gene Name]", '"RNA polymerase II largest subunit"[All Fields]'),
        r"\brpb1\b|rna polymerase ii largest subunit",
        genbank_min_len=200,
    ),
    Locus(
        "RPB2", 14019, "DNA Barcode RPB2", "RNA polymerase II second-largest subunit",
        _any("RPB2[Gene Name]", '"RNA polymerase II second largest subunit"[All Fields]'),
        r"\brpb2\b|rna polymerase ii second largest subunit",
        genbank_min_len=200,
    ),
    Locus(
        "COI", 824, "DNA Barcode COI", "Animal barcode (cytochrome c oxidase I)",
        _any("COI[Gene Name]", "COX1[Gene Name]", "CO1[Gene Name]",
             '"cytochrome c oxidase subunit I"[All Fields]',
             '"cytochrome c oxidase subunit 1"[All Fields]',
             '"cytochrome oxidase subunit I"[All Fields]'),
        r"\b(?:coi|co1|cox1|coxi)\b|cytochrome (?:c )?oxidase subunit (?:i|1)\b",
        genbank_min_len=300,
    ),
    Locus(
        "rbcL", 19269, "DNA Barcode Sequence (RBCL)", "Plant barcode (RuBisCO large subunit)",
        _any("rbcL[Gene Name]",
             '"ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit"[All Fields]'),
        r"\brbcl\b|ribulose[- ]1,5[- ]bisphosphate carboxylase(?:/oxygenase)? large subunit",
        genbank_min_len=300,
    ),
]
LOCI_BY_KEY = {locus.label.lower(): locus for locus in LOCI}

# How GenBank records cite iNaturalist observations, e.g. "OMDL iNat # 171822039",
# "iNaturalist.org #171822039", "iNat:171822039",
# "inaturalist.org/observations/171822039".
INAT_REF = re.compile(
    r"\binat(?:uralist)?(?:\.org)?"
    r"(?:/observations/|\s*(?:obs(?:ervation)?\.?)?\s*(?:#|no\.?|:)?\s*)"
    r"(\d{5,12})\b",
    re.IGNORECASE,
)


@dataclass
class FastaRecord:
    seq_id:     str                    # "iNat<obs id>" or a GenBank accession.version
    name:       str
    place:      str
    seq:        str
    accessions: list = field(default_factory=list)  # GenBank duplicates of an iNat record
    inat_refs:  set = field(default_factory=set)    # iNat observations a GenBank record cites

    def header(self) -> str:
        """>id[_accession...]_name_place, with all whitespace collapsed to underscores."""
        title = " ".join([self.seq_id, *self.accessions, self.name, self.place])
        return ">" + re.sub(r"\s+", "_", title.strip())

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


def parse_source(value: str) -> str:
    value = value.lower()
    if value not in SOURCES:
        raise argparse.ArgumentTypeError(
            f"unknown source {value!r} (choose from: {', '.join(SOURCES)})"
        )
    return value


def parse_ncbi_taxid(value: str) -> int | None:
    """An NCBI taxonomy ID, or "auto" (None) to look it up from the taxon name."""
    if value.lower() == "auto":
        return None
    if not value.isdigit():
        raise argparse.ArgumentTypeError(f"{value!r} is not an NCBI taxonomy ID or 'auto'")
    return int(value)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Fetch DNA barcode sequences (ITS, LSU, TEF1, COI, ...) from "
                    "iNaturalist and GenBank and write them, combined, to FASTA, "
                    "one file per locus.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python fetch_barcodes.py --taxon-id 1678285\n"
            "  python fetch_barcodes.py --taxon-id 48715 1678285\n"
            "  python fetch_barcodes.py --taxon-id 1678285 --locus ITS LSU TEF1 RPB2\n"
            "  python fetch_barcodes.py --taxon-id 1678285 --source inat\n"
            "  python fetch_barcodes.py --taxon-id 47170 --locus LSU --genbank-max 20000\n"
            "  python fetch_barcodes.py --taxon-id 1678285 --output pallidorubescens.fasta\n"
            '  python fetch_barcodes.py --taxon-id 47219 --field-name "DNA Barcode ITS #2"\n'
            "  python fetch_barcodes.py --list-loci\n"
        ),
    )
    parser.add_argument(
        "--taxon-id",
        type=int,
        nargs="+",
        metavar="ID",
        help="One or more iNaturalist numeric taxon IDs (found in the taxon page "
             "URL). Several taxa are combined into the same file. Required.",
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
        "--source",
        type=parse_source,
        nargs="+",
        metavar="SOURCE",
        default=None,
        help="Where to fetch from: inat, genbank, or both (default: both).",
    )
    parser.add_argument(
        "--output",
        type=str,
        default=None,
        help="Output FASTA filename (written inside iNat-barcodes/); only valid "
             "with a single locus. Defaults to <binomial>_<taxon_id>_<locus>.fasta, "
             "or combined_<taxon_ids>_<locus>.fasta for several taxa.",
    )
    parser.add_argument(
        "--field-name",
        type=str,
        default=None,
        help="Fetch a custom iNaturalist observation field by its exact name, "
             "instead of a built-in locus. iNaturalist only.",
    )
    parser.add_argument(
        "--field-id",
        type=int,
        default=None,
        help="Numeric ID of the custom field; requires --field-name.",
    )
    parser.add_argument(
        "--ncbi-taxid",
        type=parse_ncbi_taxid,
        nargs="+",
        metavar="ID",
        default=None,
        help="NCBI taxonomy ID to search GenBank with, one per --taxon-id in the "
             "same order; use 'auto' to look one up. By default every ID is looked "
             "up from the iNaturalist taxon name.",
    )
    parser.add_argument(
        "--genbank-max",
        type=int,
        default=DEFAULT_GENBANK_MAX,
        help="Maximum GenBank records to download per taxon and locus "
             f"(default: {DEFAULT_GENBANK_MAX}).",
    )
    parser.add_argument(
        "--ncbi-api-key",
        type=str,
        default=os.environ.get("NCBI_API_KEY"),
        help="NCBI API key, for faster GenBank downloads "
             "(default: the NCBI_API_KEY environment variable).",
    )
    parser.add_argument(
        "--ncbi-email",
        type=str,
        default=os.environ.get("NCBI_EMAIL"),
        help="Contact email NCBI asks API users to send "
             "(default: the NCBI_EMAIL environment variable).",
    )
    parser.add_argument(
        "--list-loci",
        action="store_true",
        help="List the built-in loci and their iNaturalist fields, then exit.",
    )
    return parser


def resolve_loci(args: argparse.Namespace, parser: argparse.ArgumentParser) -> list[Locus]:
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
        "\nEvery built-in locus is fetched from both iNaturalist and GenBank.\n"
        "\nFor any other iNaturalist observation field, pass its exact name with\n"
        "--field-name (and optionally its numeric ID with --field-id). Browse fields at\n"
        "https://www.inaturalist.org/observation_fields?q=DNA+Barcode"
    )

# ---------------------------------------------------------------------------
# HTTP
# ---------------------------------------------------------------------------

def http_get(
    url: str, params: dict, retries: int = 4, method: str = "GET",
) -> requests.Response:
    """
    Request with retries on rate limiting (429), server errors and dropped
    connections. With method="POST" the parameters are sent as form data.
    """
    body = {"data": params} if method == "POST" else {"params": params}
    for attempt in range(retries + 1):
        try:
            resp = requests.request(
                method, url, timeout=60, headers={"User-Agent": NCBI_TOOL}, **body,
            )
        except (requests.ConnectionError, requests.Timeout):
            if attempt == retries:
                raise
        else:
            if resp.status_code != 429 and resp.status_code < 500:
                resp.raise_for_status()
                return resp
            if attempt == retries:
                resp.raise_for_status()
        time.sleep(2 ** attempt)
    raise AssertionError("unreachable")

# ---------------------------------------------------------------------------
# iNaturalist
# ---------------------------------------------------------------------------

def fetch_page(
    taxon_id: int,
    field_name: str,
    id_above: int | None = None,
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
    return http_get(f"{BASE_URL}/observations", params).json()


def fetch_observations(taxon_id: int, field_name: str) -> list[dict]:
    """Fetch every observation of the taxon that has the named field set."""
    print("  Fetching page 1 ...", end=" ", flush=True)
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
            f"  Fetching observations {fetched_so_far + 1}-{upper} "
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


class InatTaxon(NamedTuple):
    name:       str
    lineage:    list[str]        # names of the ancestors
    rank:       str = "species"
    rank_level: float = SPECIES_LEVEL
    synonyms:   list[str] = []   # other scientific names iNaturalist lists

    def between_species_and_genus(self) -> bool:
        return SPECIES_LEVEL < self.rank_level < GENUS_LEVEL


def scientific_synonyms(taxon: dict) -> list[str]:
    """The other scientific names iNaturalist lists for a taxon (needs all_names=true)."""
    names = [
        (n.get("name") or "").strip() for n in taxon.get("names") or []
        if n.get("lexicon") == "scientific-names"
    ]
    # A one-word name is a genus or higher, never another name for a species.
    return [n for n in dict.fromkeys(names) if " " in n and n != taxon.get("name")]


def fetch_taxon(taxon_id: int) -> InatTaxon | None:
    """Return an iNaturalist taxon, or None if there is no such ID."""
    results = http_get(f"{BASE_URL}/taxa/{taxon_id}", {"all_names": "true"}).json().get("results", [])
    if not results:
        return None
    taxon = results[0]
    return InatTaxon(
        name=taxon["name"].strip(),
        lineage=[a["name"] for a in taxon.get("ancestors", []) if a.get("name")],
        rank=taxon.get("rank") or "unranked",
        rank_level=taxon.get("rank_level") or 0,
        synonyms=scientific_synonyms(taxon),
    )


def fetch_species(taxon_id: int) -> dict[str, list[str]]:
    """
    Return every active species iNaturalist places under a taxon, as a dict of
    its name to its other scientific names.
    """
    species: dict[str, list[str]] = {}
    page = 1
    while True:
        data = http_get(f"{BASE_URL}/taxa", {
            "taxon_id": taxon_id, "rank": "species", "is_active": "true",
            "all_names": "true",
            "per_page": PER_PAGE, "page": page, "order_by": "id", "order": "asc",
        }).json()
        total = data.get("total_results", 0)
        if total > MAX_SPECIES:
            raise ValueError(f"{total} species are too many to look up one by one")
        results = data.get("results", [])
        for taxon in results:
            species[taxon["name"].strip()] = scientific_synonyms(taxon)
        if not results or page * PER_PAGE >= total:
            return species
        page += 1
        time.sleep(REQUEST_DELAY)


def is_active_species(name: str) -> bool:
    """Whether iNaturalist currently recognizes a species with exactly this name."""
    time.sleep(REQUEST_DELAY)
    results = http_get(f"{BASE_URL}/taxa", {
        "q": name, "rank": "species", "is_active": "true", "per_page": 30,
    }).json().get("results", [])
    return any((t.get("name") or "").lower() == name.lower() for t in results)


def extract_barcode(observation: dict, field_id: int | None, field_name: str) -> str | None:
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


def get_binomial(obs: dict) -> str:
    """
    Return the scientific name (binomial) recorded on an observation,
    or "sp." if the taxon is missing.
    """
    taxon = obs.get("taxon") or {}
    return (taxon.get("name") or "").strip() or "sp."


def inat_records(taxon_id: int, locus: Locus) -> list[FastaRecord]:
    """Fetch a locus from iNaturalist as FASTA records."""
    observations = fetch_observations(taxon_id, locus.field_name)
    records = []
    for obs in observations:
        seq = clean_sequence(extract_barcode(obs, locus.field_id, locus.field_name) or "")
        if seq:
            records.append(FastaRecord(
                seq_id=f"iNat{obs.get('id', 'unknown')}",
                name=get_binomial(obs),
                place=obs.get("place_guess") or "location_unknown",
                seq=seq,
            ))
    blank = len(observations) - len(records)
    if blank:
        print(f"  Skipped {blank} observations whose barcode field is blank.")
    return records

# ---------------------------------------------------------------------------
# NCBI / GenBank
# ---------------------------------------------------------------------------

class Ncbi:
    """Minimal NCBI E-utilities client that keeps to NCBI's request-rate limits."""

    def __init__(self, api_key: str | None = None, email: str | None = None):
        self.base_params = {"tool": NCBI_TOOL}
        if api_key:
            self.base_params["api_key"] = api_key
        if email:
            self.base_params["email"] = email
        # NCBI allows 3 requests/second without an API key and 10 with one.
        self.delay = 0.11 if api_key else 0.34
        self._last = 0.0

    def get(self, endpoint: str, **params) -> requests.Response:
        wait = self._last + self.delay - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        try:
            # POST, because a search for every species in a section is too long for a URL.
            return http_get(
                f"{NCBI_URL}/{endpoint}", {**self.base_params, **params}, method="POST",
            )
        finally:
            self._last = time.monotonic()

    def search(self, db: str, term: str, **params) -> dict:
        resp = self.get("esearch.fcgi", db=db, term=term, retmode="json", **params)
        return resp.json()["esearchresult"]


def resolve_ncbi_taxid(
    ncbi: Ncbi, name: str, inat_lineage: list[str],
) -> tuple[int | None, str]:
    """
    Look up the NCBI taxonomy ID for a scientific name. When the name is shared
    by several taxa (e.g. "Bacillus", a bacterium and a stick insect), pick the
    one whose NCBI lineage shares the most names with the iNaturalist lineage.
    Returns (taxid, description) or (None, reason).
    """
    ids = ncbi.search("taxonomy", f'"{name}"[Scientific Name]').get("idlist", [])
    if not ids:
        return None, f"{name!r} is not in the NCBI taxonomy"
    if len(ids) == 1:
        return int(ids[0]), f"{name} (NCBI taxid {ids[0]})"

    root = ET.fromstring(ncbi.get("efetch.fcgi", db="taxonomy", id=",".join(ids)).content)
    wanted = {n.lower() for n in inat_lineage}
    scored = []
    for taxon in root.findall("Taxon"):
        lineage = {n.strip().lower() for n in (taxon.findtext("Lineage") or "").split(";")}
        scored.append((len(lineage & wanted), taxon.findtext("TaxId"),
                       taxon.findtext("Lineage") or ""))
    scored.sort(reverse=True)
    if scored and scored[0][0] > 0 and (len(scored) == 1 or scored[0][0] > scored[1][0]):
        return int(scored[0][1]), f"{name} (NCBI taxid {scored[0][1]})"
    candidates = "; ".join(f"{taxid} ({lineage[-60:]})" for _, taxid, lineage in scored)
    return None, f"{name!r} matches several NCBI taxa: {candidates}"


def resolve_species_taxids(ncbi: Ncbi, names: list[str]) -> dict[str, int]:
    """
    Look up many species names in the NCBI taxonomy at once. Returns the NCBI
    taxonomy ID of each name that was found.
    """
    found: dict[str, int] = {}
    wanted = {name.lower(): name for name in names}
    for start in range(0, len(names), NCBI_NAMES_PER_SEARCH):
        batch = names[start:start + NCBI_NAMES_PER_SEARCH]
        term = " OR ".join(f'"{name}"[Scientific Name]' for name in batch)
        ids = ncbi.search("taxonomy", term, retmax=10 * len(batch)).get("idlist", [])
        if not ids:
            continue
        root = ET.fromstring(ncbi.get("efetch.fcgi", db="taxonomy", id=",".join(ids)).content)
        for taxon in root.findall("Taxon"):
            name = wanted.get((taxon.findtext("ScientificName") or "").lower())
            if name:
                found[name] = int(taxon.findtext("TaxId"))
    return found


def _other_names(taxon: ET.Element) -> set[str]:
    """
    The names, in lower case, that NCBI treats as equal to a taxon's scientific
    name. Leaves out common names and "includes" names (parts of the taxon).
    """
    other = taxon.find("OtherNames")
    if other is None:
        return set()
    names = [
        e.text for e in other
        if e.tag in ("Synonym", "GenbankSynonym", "EquivalentName", "Misspelling")
    ] + [
        e.findtext("DispName") for e in other.findall("Name")
        if e.findtext("ClassCDE") in ("unpublished name", "misspelling")
    ]
    return {n.strip().lower() for n in names if n}


def resolve_synonyms(
    ncbi: Ncbi, species: dict[str, list[str]], group: set[str],
) -> tuple[dict[str, dict[int, str]], dict[str, str]]:
    """
    Find species that NCBI doesn't have under their iNaturalist name by the
    other names that either side lists for them. `species` maps each name to its
    iNaturalist synonyms; `group` holds all species names in the requested taxon.

    When the NCBI name is itself a current iNaturalist species, NCBI has merged
    two species that iNaturalist keeps apart. Its records could belong to either,
    so it is not used. Returns ({species: {taxid: NCBI name}}, {species: NCBI
    name of the merged species}).
    """
    wanted: dict[str, set[str]] = {}
    for name, synonyms in species.items():
        for alias in (name, *synonyms):
            wanted.setdefault(alias.lower(), set()).add(name)

    found: dict[str, dict[int, str]] = {}
    merged: dict[str, str] = {}
    current = {name.lower(): True for name in group}
    aliases = list(wanted)
    for start in range(0, len(aliases), NCBI_NAMES_PER_SEARCH):
        batch = aliases[start:start + NCBI_NAMES_PER_SEARCH]
        term = " OR ".join(f'"{alias}"[All Names]' for alias in batch)
        ids = ncbi.search("taxonomy", term, retmax=10 * len(batch)).get("idlist", [])
        if not ids:
            continue
        root = ET.fromstring(ncbi.get("efetch.fcgi", db="taxonomy", id=",".join(ids)).content)
        for taxon in root.findall("Taxon"):
            ncbi_name = (taxon.findtext("ScientificName") or "").strip()
            key = ncbi_name.lower()
            matches = set().union(
                *(wanted.get(n, set()) for n in _other_names(taxon) | {key})
            )
            if not matches:
                continue
            if key not in current:
                current[key] = is_active_species(ncbi_name)
            for name in matches:
                if key == name.lower():
                    continue    # an ambiguous exact name, not a synonym
                if current[key]:
                    merged[name] = ncbi_name
                else:
                    found.setdefault(name, {})[int(taxon.findtext("TaxId"))] = ncbi_name
    return found, {name: other for name, other in merged.items() if name not in found}


def _qualifiers(feature: ET.Element) -> dict[str, list[str]]:
    quals: dict[str, list[str]] = {}
    for q in feature.iter("GBQualifier"):
        quals.setdefault(q.findtext("GBQualifier_name") or "", []).append(
            q.findtext("GBQualifier_value") or ""
        )
    return quals


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans(
        "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
        "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
    ))[::-1]


def extract_region(gbseq: ET.Element, locus: Locus) -> str | None:
    """
    Return the part of a GenBank record annotated as the locus: the span from
    the first to the last base of every feature whose gene/product name (and,
    for some loci, note) matches. None if no feature matches.
    """
    seq = gbseq.findtext("GBSeq_sequence") or ""
    if not seq or not locus.genbank_feature:
        return None
    pattern = re.compile(locus.genbank_feature, re.IGNORECASE)
    names = ("gene", "product", "standard_name", "gene_synonym")
    if locus.genbank_use_note:
        names += ("note",)

    starts, ends, minus = [], [], []
    for feature in gbseq.iter("GBFeature"):
        if feature.findtext("GBFeature_key") == "source":
            continue
        quals = _qualifiers(feature)
        if not any(pattern.search(v) for n in names for v in quals.get(n, [])):
            continue
        for interval in feature.iter("GBInterval"):
            start = interval.findtext("GBInterval_from")
            end = interval.findtext("GBInterval_to")
            if start is None or end is None:
                continue
            start, end = int(start), int(end)
            starts.append(min(start, end))
            ends.append(max(start, end))
            minus.append(start > end)

    if not starts:
        return None
    region = seq[min(starts) - 1:max(ends)]
    if minus and all(minus):
        region = reverse_complement(region)
    return region


def is_organellar(gbseq: ET.Element, locus: Locus) -> bool:
    """
    True if the locus is nuclear but the record holds the mitochondrial or
    plastid gene of the same name, judged by its labels and its sequence.
    """
    if not locus.nuclear_only:
        return False
    for feature in gbseq.iter("GBFeature"):
        if feature.findtext("GBFeature_key") == "source" and _qualifiers(feature).get("organelle"):
            return True
    definition = gbseq.findtext("GBSeq_definition") or ""
    if re.search(r"\b(?:mitochondri(?:al|on)|chloroplast|plastid)\b", definition, re.IGNORECASE):
        return True
    # Bacteria and archaea have the organelle-type gene as their own.
    lineage = gbseq.findtext("GBSeq_taxonomy") or ""
    if not locus.organelle_motif or lineage.startswith(("Bacteria", "Archaea")):
        return False
    region = clean_sequence(extract_region(gbseq, locus) or "")
    return re.search(locus.organelle_motif, region) is not None


def parse_gbseq(gbseq: ET.Element, locus: Locus) -> FastaRecord | None:
    """Turn one GBSeq element into a FASTA record, or None if it lacks the locus."""
    region = extract_region(gbseq, locus)
    seq = clean_sequence(region or "")
    if len(seq) < max(locus.genbank_min_len, 1):
        return None

    source = next(
        (f for f in gbseq.iter("GBFeature") if f.findtext("GBFeature_key") == "source"),
        None,
    )
    quals = _qualifiers(source) if source is not None else {}
    place = (quals.get("geo_loc_name") or quals.get("country") or ["location_unknown"])[0]
    # iNat references can sit in the definition, the comment, or any feature's
    # qualifiers (isolate, specimen_voucher, note, ...).
    refs_text = " ".join(
        [gbseq.findtext("GBSeq_definition") or "", gbseq.findtext("GBSeq_comment") or ""]
        + [q.findtext("GBQualifier_value") or "" for q in gbseq.iter("GBQualifier")]
    )
    return FastaRecord(
        seq_id=gbseq.findtext("GBSeq_accession-version")
        or gbseq.findtext("GBSeq_primary-accession") or "unknown",
        name=(gbseq.findtext("GBSeq_organism") or "").strip() or "sp.",
        place=place,
        seq=seq,
        inat_refs={int(m) for m in INAT_REF.findall(refs_text)},
    )


def genbank_records(
    ncbi: Ncbi, taxids: list[int], locus: Locus, limit: int,
) -> list[FastaRecord]:
    """Fetch a locus from GenBank as FASTA records, trimmed to the locus region."""
    organisms = _any(*(f"txid{taxid}[Organism:exp]" for taxid in taxids))
    term = (
        f"{organisms} AND {locus.genbank_term} "
        f"AND 1:{NCBI_MAX_RECORD_LEN}[SLEN]"
    )
    result = ncbi.search("nucleotide", term, usehistory="y", retmax=0)
    total = int(result.get("count", 0))
    print(f"  Searching GenBank ... {total} candidate records.")
    if total > limit:
        print(f"  Downloading only the first {limit} (raise --genbank-max for more).")
    wanted = min(total, limit)

    records, skipped, organellar = [], 0, 0
    for start in range(0, wanted, NCBI_BATCH):
        count = min(NCBI_BATCH, wanted - start)
        print(f"  Fetching GenBank records {start + 1}-{start + count} ...", end=" ", flush=True)
        resp = ncbi.get(
            "efetch.fcgi", db="nucleotide", rettype="gb", retmode="xml",
            WebEnv=result["webenv"], query_key=result["querykey"],
            retstart=start, retmax=count,
        )
        batch = ET.fromstring(resp.content).findall("GBSeq")
        wanted_gene = [g for g in batch if not is_organellar(g, locus)]
        kept = [r for r in (parse_gbseq(g, locus) for g in wanted_gene) if r]
        organellar += len(batch) - len(wanted_gene)
        skipped += len(wanted_gene) - len(kept)
        records.extend(kept)
        print(f"kept {len(kept)} of {len(batch)}.")

    if organellar:
        print(
            f"  Skipped {organellar} mitochondrial or plastid GenBank records "
            f"({locus.label} is the nuclear gene)."
        )
    if skipped:
        print(
            f"  Skipped {skipped} GenBank records with no {locus.label} feature of at "
            f"least {locus.genbank_min_len} bp (e.g. records that only mention it)."
        )
    return records


def merge_records(
    inat: list[FastaRecord], genbank: list[FastaRecord],
) -> tuple[list[FastaRecord], int]:
    """
    Combine iNaturalist and GenBank records. A GenBank record that cites an
    iNaturalist observation already present is dropped, and its accession is
    added to that observation's record. Returns (records, duplicates dropped).
    """
    by_obs = {}
    for record in inat:
        obs_id = record.seq_id.removeprefix("iNat")
        if obs_id.isdigit():
            by_obs[int(obs_id)] = record

    kept, duplicates = [], 0
    for record in genbank:
        matches = [by_obs[i] for i in sorted(record.inat_refs) if i in by_obs]
        if matches:
            duplicates += 1
            for match in matches:
                match.accessions.append(record.seq_id)
        else:
            kept.append(record)
    return inat + kept, duplicates

# ---------------------------------------------------------------------------
# Sequence helpers
# ---------------------------------------------------------------------------

def clean_sequence(seq: str) -> str:
    """
    Strip whitespace and non-IUPAC characters, then uppercase.
    Valid characters: A C G T U R Y S W K M B D H V N -
    """
    seq = re.sub(r"\s+", "", seq).upper()
    seq = re.sub(r"[^ACGTURYSWKMBDHVN\-]", "", seq)
    return seq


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

@dataclass
class Taxon:
    inat_id:     int
    name:        str | None = None
    ncbi_taxids: list[int] = field(default_factory=list)
    # NCBI name (lower case) -> iNaturalist name, for species matched by synonym.
    renames:     dict[str, str] = field(default_factory=dict)
    exists:      bool = True    # False once iNaturalist says there is no such ID

    def label(self) -> str:
        return f"{self.name or 'unknown taxon'} ({self.inat_id})"


@dataclass
class LocusResult:
    locus:      Locus
    output:     str
    inat:       int = 0
    genbank:    int = 0
    duplicates: int = 0
    written:    int = 0


def inat_names(found: dict[str, dict[int, str]]) -> dict[str, str]:
    """
    Map each NCBI name to the iNaturalist name it was matched to. NCBI names
    matched to several iNaturalist species are left out, as either could apply.
    """
    names: dict[str, set[str]] = {}
    for inat_name, matches in found.items():
        for ncbi_name in matches.values():
            names.setdefault(ncbi_name.lower(), set()).add(inat_name)
    return {ncbi: next(iter(inat)) for ncbi, inat in names.items() if len(inat) == 1}


def print_synonyms(found: dict[str, dict[int, str]], merged: dict[str, str]) -> None:
    """Report species matched under another name, and those deliberately not matched."""
    if found:
        pairs = (f"{name} = {' + '.join(ncbi.values())}" for name, ncbi in found.items())
        print(f"  Matched under another name at NCBI: {', '.join(pairs)}")
    if merged:
        pairs = (f"{name} (in {other})" for name, other in merged.items())
        print(
            "  NCBI files these under a species that iNaturalist keeps separate, so "
            f"that species was not used for them: {', '.join(pairs)}"
        )


def resolve_genbank_taxa(taxon: Taxon, info: InatTaxon, ncbi: Ncbi) -> str:
    """
    Set the NCBI taxa to search for an iNaturalist taxon. Sections, species
    complexes and other ranks between species and genus are searched through the
    species that iNaturalist places in them, as is any higher rank that NCBI
    doesn't have. Species are matched by synonyms if their name isn't in NCBI.
    Returns a description, or the reason if nothing was found.
    """
    text = ""
    if not info.between_species_and_genus():
        print("  Resolving NCBI taxon ...", end=" ", flush=True)
        taxid, text = resolve_ncbi_taxid(ncbi, info.name, info.lineage)
        print(text if taxid else "not found.")
        if taxid:
            taxon.ncbi_taxids = [taxid]
            return text
        if info.rank_level == SPECIES_LEVEL:
            found, merged = resolve_synonyms(ncbi, {info.name: info.synonyms}, {info.name})
            print_synonyms(found, merged)
            taxon.ncbi_taxids = sorted(found.get(info.name, {}))
            taxon.renames = inat_names(found)
            return text
        if info.rank_level < GENUS_LEVEL:
            return text

    print(f"  Looking up the species in this {info.rank} at NCBI ...", end=" ", flush=True)
    time.sleep(REQUEST_DELAY)
    species = fetch_species(taxon.inat_id)
    exact = resolve_species_taxids(ncbi, list(species))
    unmatched = {name: syns for name, syns in species.items() if name not in exact}
    renamed, merged = resolve_synonyms(ncbi, unmatched, set(species))
    taxon.ncbi_taxids = sorted(
        set(exact.values()).union(*(taxids for taxids in renamed.values()))
    )
    taxon.renames = inat_names(renamed)
    text = (
        f"{len(exact) + len(renamed)} of {len(species)} iNaturalist species "
        "are in the NCBI taxonomy"
    )
    print(f"{text}.")
    print_synonyms(renamed, merged)
    missing = [name for name in unmatched if name not in renamed and name not in merged]
    if taxon.ncbi_taxids and missing:
        print(f"  Not in NCBI, so iNaturalist only: {', '.join(missing)}")
    return text


def resolve_taxon(
    inat_id: int, ncbi: Ncbi, use_genbank: bool, ncbi_taxid: int | None = None,
) -> Taxon:
    """Look up a taxon's name and, if GenBank is used, its NCBI taxonomy ID."""
    taxon = Taxon(inat_id, ncbi_taxids=[] if ncbi_taxid is None else [ncbi_taxid])
    info = None
    print(f"Resolving taxon {inat_id} ...", end=" ", flush=True)
    try:
        info = fetch_taxon(inat_id)
    except requests.RequestException as exc:
        print(f"could not resolve ({exc}).")
    else:
        if info is None:
            print("not found.")
            taxon.exists = False
            return taxon
        taxon.name = info.name
        print(f"{info.rank} {info.name}")

    if not use_genbank:
        return taxon
    if ncbi_taxid is not None:
        print(f"  Using NCBI taxid {ncbi_taxid} (from --ncbi-taxid).")
        return taxon

    if info:
        try:
            text = resolve_genbank_taxa(taxon, info, ncbi)
        except (requests.RequestException, ET.ParseError, KeyError, ValueError) as exc:
            text = f"lookup failed ({exc})"
            print(text)
    else:
        text = "the iNaturalist taxon name is unknown"
    if not taxon.ncbi_taxids:
        print(
            f"  GenBank will be skipped for this taxon: {text}.\n"
            "  Find the taxon at https://www.ncbi.nlm.nih.gov/taxonomy and pass\n"
            "  its ID with --ncbi-taxid (e.g. the genus for a provisional name)."
        )
    return taxon


def default_filename(taxa: list[Taxon], locus: Locus) -> str:
    """
    <binomial>_<taxon_id>_<locus>.fasta for one taxon, or
    combined_<taxon_id>_<taxon_id>..._<locus>.fasta for several. Long lists are
    shortened to a count and a hash of the IDs, so that different lists never
    overwrite each other's file.
    """
    if len(taxa) == 1:
        name = sanitize_for_filename(taxa[0].name or "") or "taxon"
        return f"{name}_{taxa[0].inat_id}_{locus.label}.fasta"
    ids = "_".join(str(t) for t in sorted(t.inat_id for t in taxa))
    if len(taxa) > MAX_IDS_IN_FILENAME:
        ids = f"{len(taxa)}taxa_{hashlib.sha256(ids.encode()).hexdigest()[:8]}"
    return f"combined_{ids}_{locus.label}.fasta"


def add_new(records: list[FastaRecord], new: list[FastaRecord]) -> int:
    """Append the records whose ID is not in the list yet. Returns how many were added."""
    seen = {r.seq_id for r in records}
    added = [r for r in new if r.seq_id not in seen]
    records.extend(added)
    return len(added)


def fetch_locus(
    taxa: list[Taxon],
    locus: Locus,
    output: str,
    sources: list[str],
    ncbi: Ncbi,
    genbank_max: int,
) -> LocusResult:
    """Fetch one locus for every taxon and source and write the combined FASTA file."""
    result = LocusResult(locus, output)
    id_text = f"ID {locus.field_id}" if locus.field_id is not None else "ID not given"
    print(f"=== {locus.label} ===")
    print(f"Output file:  {output}")

    # Taxa can overlap (a genus and one of its species), so records already
    # collected for an earlier taxon are not added again.
    inat: list[FastaRecord] = []
    genbank: list[FastaRecord] = []
    searched_taxids = set()
    empty = []
    for i, taxon in enumerate(taxa):
        if len(taxa) > 1:
            print(f"\n--- {taxon.label()} ---")
        found = 0

        if "inat" in sources:
            if i:
                time.sleep(REQUEST_DELAY)
            print(f"\niNaturalist field {locus.field_name!r} ({id_text}):")
            records = inat_records(taxon.inat_id, locus)
            found += len(records)
            repeats = len(records) - add_new(inat, records)
            if repeats:
                print(f"  {repeats} were already fetched for an earlier taxon.")

        if "genbank" in sources:
            print("\nGenBank:")
            if not locus.genbank_term:
                print("  Skipped: custom --field-name fields are fetched from iNaturalist only.")
            elif not taxon.ncbi_taxids:
                print("  Skipped: no NCBI taxon (see above).")
            elif searched_taxids.issuperset(taxon.ncbi_taxids):
                print("  Skipped: already searched for an earlier taxon.")
            else:
                taxids = [t for t in taxon.ncbi_taxids if t not in searched_taxids]
                searched_taxids.update(taxids)
                records = genbank_records(ncbi, taxids, locus, genbank_max)
                for record in records:
                    record.name = taxon.renames.get(record.name.lower(), record.name)
                found += len(records)
                repeats = len(records) - add_new(genbank, records)
                if repeats:
                    print(f"  {repeats} were already fetched for an earlier taxon.")

        if not found:
            empty.append(taxon)

    result.inat, result.genbank = len(inat), len(genbank)
    records, result.duplicates = merge_records(inat, genbank)
    print(
        f"\n{result.inat} from iNaturalist, {result.genbank} from GenBank"
        f" ({result.duplicates} already on iNaturalist)."
    )
    if len(taxa) > 1 and empty:
        print(f"No {locus.label} sequences found for: {', '.join(t.label() for t in empty)}")

    if not records:
        urls = "".join(f"      https://www.inaturalist.org/taxa/{t.inat_id}\n" for t in taxa)
        print(
            "No sequences found, so no file was written. Suggestions:\n"
            f"  - Confirm the taxon ID is correct at:\n{urls}"
            "  - For a custom --field-name, it must match the iNaturalist\n"
            "    observation field name exactly.\n"
            "  - Nobody may have sequenced this locus for this taxon yet."
        )
        return result

    with open(output, "w", encoding="utf-8") as fh:
        for record in records:
            fh.write(record.header() + "\n")
            fh.write(record.seq + "\n")
            fh.write("\n")
    result.written = len(records)
    print(f"Wrote {len(records)} FASTA records to: {output}")
    return result


def main():
    parser = build_parser()
    args = parser.parse_args()

    if args.list_loci:
        print_loci()
        return

    if args.taxon_id is None:
        parser.error("--taxon-id is required.")
    if args.genbank_max < 1:
        parser.error("--genbank-max must be at least 1.")
    if args.ncbi_taxid is not None and len(args.ncbi_taxid) != len(args.taxon_id):
        parser.error(
            f"--ncbi-taxid needs one value per --taxon-id, in the same order (got "
            f"{len(args.ncbi_taxid)} for {len(args.taxon_id)} taxa). Use 'auto' for "
            "any that should be looked up."
        )

    loci = resolve_loci(args, parser)
    if args.output and len(loci) > 1:
        parser.error("--output can only be used with a single locus.")
    sources = list(dict.fromkeys(args.source or SOURCES))
    ncbi = Ncbi(args.ncbi_api_key, args.ncbi_email)

    # Resolve names for filenames and the GenBank search, ignoring repeated IDs.
    use_genbank = "genbank" in sources and any(locus.genbank_term for locus in loci)
    overrides = args.ncbi_taxid or [None] * len(args.taxon_id)
    taxa: list[Taxon] = []
    for inat_id, ncbi_taxid in zip(args.taxon_id, overrides, strict=True):
        if inat_id not in {t.inat_id for t in taxa}:
            taxa.append(resolve_taxon(inat_id, ncbi, use_genbank, ncbi_taxid))

    missing = [str(t.inat_id) for t in taxa if not t.exists]
    if missing:
        parser.error(
            f"no iNaturalist taxon with ID {', '.join(missing)}. Nothing was fetched; "
            "check the number in the taxon page URL."
        )

    print(f"\nTaxa:         {', '.join(t.label() for t in taxa)}")
    print(f"Sources:      {', '.join(sources)}")
    print(f"Loci:         {', '.join(locus.label for locus in loci)}\n")

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    results = []
    for i, locus in enumerate(loci):
        if i:
            time.sleep(REQUEST_DELAY)
            print()
        filename = os.path.basename(args.output or "") or default_filename(taxa, locus)
        output = os.path.join(OUTPUT_DIR, filename)
        results.append(fetch_locus(taxa, locus, output, sources, ncbi, args.genbank_max))

    if len(loci) > 1:
        print("\nSummary:")
        print(f"  {'Locus':<6} {'iNat':>6} {'GenBank':>8} {'Dupes':>6} {'Total':>6}  File")
        for r in results:
            where = r.output if r.written else "(no file written)"
            print(
                f"  {r.locus.label:<6} {r.inat:>6} {r.genbank:>8} "
                f"{r.duplicates:>6} {r.written:>6}  {where}"
            )
    print("Done.")


if __name__ == "__main__":
    main()
