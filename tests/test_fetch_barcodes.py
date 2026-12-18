"""Offline tests for the GenBank parsing and merging logic. No network access."""

import contextlib
import io
import os
import sys
import tempfile
import unittest
import unittest.mock
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import fetch_barcodes as fb  # noqa: E402

ITS = fb.LOCI_BY_KEY["its"]
LSU = fb.LOCI_BY_KEY["lsu"]
SSU = fb.LOCI_BY_KEY["ssu"]
TEF1 = fb.LOCI_BY_KEY["tef1"]
RPB1 = fb.LOCI_BY_KEY["rpb1"]
RPB2 = fb.LOCI_BY_KEY["rpb2"]
COI = fb.LOCI_BY_KEY["coi"]


def feature(key, intervals, **quals):
    ivs = "".join(
        f"<GBInterval><GBInterval_from>{a}</GBInterval_from>"
        f"<GBInterval_to>{b}</GBInterval_to></GBInterval>"
        for a, b in intervals
    )
    qs = "".join(
        f"<GBQualifier><GBQualifier_name>{n}</GBQualifier_name>"
        f"<GBQualifier_value>{v}</GBQualifier_value></GBQualifier>"
        for n, v in quals.items()
    )
    return (
        f"<GBFeature><GBFeature_key>{key}</GBFeature_key>"
        f"<GBFeature_intervals>{ivs}</GBFeature_intervals>"
        f"<GBFeature_quals>{qs}</GBFeature_quals></GBFeature>"
    )


def gbseq(seq, features, accession="AB123456.1", organism="Amanita muscaria",
          definition="test record", **source_quals):
    source = feature("source", [(1, len(seq))], organism=organism, **source_quals)
    return ET.fromstring(
        "<GBSeq>"
        f"<GBSeq_definition>{definition}</GBSeq_definition>"
        f"<GBSeq_accession-version>{accession}</GBSeq_accession-version>"
        f"<GBSeq_organism>{organism}</GBSeq_organism>"
        f"<GBSeq_sequence>{seq}</GBSeq_sequence>"
        f"<GBSeq_feature-table>{source}{''.join(features)}</GBSeq_feature-table>"
        "</GBSeq>"
    )


class ExtractRegionTests(unittest.TestCase):
    def test_its_amplicon_described_by_note(self):
        rec = gbseq("acgt" * 50, [feature(
            "misc_RNA", [(1, 200)],
            note="contains small subunit ribosomal RNA, internal transcribed spacer 1, "
                 "5.8S ribosomal RNA, internal transcribed spacer 2, and large subunit "
                 "ribosomal RNA",
        )])
        self.assertEqual(fb.extract_region(rec, ITS), "acgt" * 50)

    def test_lsu_ignores_notes_so_its_amplicons_are_not_lsu(self):
        rec = gbseq("acgt" * 100, [feature(
            "misc_RNA", [(1, 400)],
            note="contains internal transcribed spacer 1 and large subunit ribosomal RNA",
        )])
        self.assertIsNone(fb.extract_region(rec, LSU))

    def test_its_spans_separate_its1_58s_its2_features_only(self):
        seq = "a" * 10 + "c" * 30 + "g" * 20 + "t" * 30 + "a" * 300
        rec = gbseq(seq, [
            feature("rRNA", [(1, 10)], product="18S ribosomal RNA"),
            feature("misc_RNA", [(11, 40)], product="internal transcribed spacer 1"),
            feature("rRNA", [(41, 60)], product="5.8S ribosomal RNA"),
            feature("misc_RNA", [(61, 90)], product="internal transcribed spacer 2"),
            feature("rRNA", [(91, 390)], product="large subunit ribosomal RNA"),
        ])
        self.assertEqual(fb.extract_region(rec, ITS), "c" * 30 + "g" * 20 + "t" * 30)
        self.assertEqual(fb.extract_region(rec, LSU), "a" * 300)

    def test_cds_with_introns_keeps_whole_span(self):
        rec = gbseq("acgt" * 60, [feature(
            "CDS", [(1, 100), (151, 240)], product="translation elongation factor 1-alpha",
        )])
        self.assertEqual(fb.extract_region(rec, TEF1), ("acgt" * 60)[:240])

    def test_minus_strand_is_reverse_complemented(self):
        rec = gbseq("aaaaccccgg", [feature("gene", [(8, 3)], gene="RPB2")])
        self.assertEqual(fb.extract_region(rec, RPB2), fb.reverse_complement("aaccccgg"[:6]))

    def test_rpb1_does_not_match_rpb2_product(self):
        rec = gbseq("acgt" * 100, [feature(
            "CDS", [(1, 400)], product="RNA polymerase II second largest subunit",
        )])
        self.assertIsNone(fb.extract_region(rec, RPB1))
        self.assertIsNotNone(fb.extract_region(rec, RPB2))

    def test_coi_does_not_match_subunit_ii(self):
        rec = gbseq("acgt" * 100, [feature(
            "CDS", [(1, 400)], product="cytochrome c oxidase subunit II",
        )])
        self.assertIsNone(fb.extract_region(rec, COI))


class ParseGbseqTests(unittest.TestCase):
    def test_header_fields_and_inat_reference(self):
        rec = gbseq(
            "acgt" * 50,
            [feature("misc_RNA", [(1, 200)], note="internal transcribed spacer 1")],
            accession="OR987386.1", organism="Amanita jacksonii",
            isolate="OMDL iNat # 171822039", geo_loc_name="USA: Ohio, Lake County",
        )
        record = fb.parse_gbseq(rec, ITS)
        self.assertEqual(record.seq, "ACGT" * 50)
        self.assertEqual(record.inat_refs, {171822039})
        self.assertEqual(record.header(), ">OR987386.1_Amanita_jacksonii_USA:_Ohio,_Lake_County")

    def test_region_shorter_than_minimum_is_dropped(self):
        rec = gbseq("acgt" * 100, [feature(
            "rRNA", [(1, 50)], product="large subunit ribosomal RNA",
        )])
        self.assertIsNone(fb.parse_gbseq(rec, LSU))


class OrganellarTests(unittest.TestCase):
    PRODUCT = "large subunit ribosomal RNA"

    def record(self, seq="acgt" * 100, interval=None, product=PRODUCT, **kwargs):
        return gbseq(seq, [feature("rRNA", [interval or (1, len(seq))], product=product)], **kwargs)

    def test_labelled_records_are_organellar(self):
        self.assertTrue(fb.is_organellar(self.record(organelle="mitochondrion"), LSU))
        self.assertTrue(fb.is_organellar(
            self.record(definition="Amanita excelsa 25S rRNA gene; mitochondrial"), LSU))
        self.assertTrue(fb.is_organellar(
            self.record(product="small subunit ribosomal RNA", organelle="mitochondrion"), SSU))

    def test_unlabelled_records_are_recognized_by_sequence(self):
        for motif in ("cctaaggtagcaaaataaattggcc", "ctggtgatagctggttttctacgaaa"):
            seq = "acgt" * 50 + motif + "acgt" * 50
            with self.subTest(motif=motif):
                self.assertTrue(fb.is_organellar(self.record(seq), LSU))
                minus = self.record(fb.reverse_complement(seq), (len(seq), 1))
                self.assertTrue(fb.is_organellar(minus, LSU))

    def test_nuclear_records_are_kept(self):
        nuclear = "acgt" * 50 + "ctcttaaggtagccaaatgcctcgtc" + "acgt" * 50
        self.assertFalse(fb.is_organellar(self.record(nuclear), LSU))

    def test_mitochondrial_loci_are_not_filtered(self):
        rec = self.record(product="cytochrome c oxidase subunit I", organelle="mitochondrion")
        self.assertFalse(fb.is_organellar(rec, COI))


class InatRefTests(unittest.TestCase):
    def test_reference_formats(self):
        for text, expected in [
            ("OMDL iNat # 171822039", "171822039"),
            ("iNaturalist.org #171822039;", "171822039"),
            ("JLFN AZ iNaturalist # 12345678", "12345678"),
            ("iNat:98765432", "98765432"),
            ("iNat98765432", "98765432"),
            ("https://www.inaturalist.org/observations/55555555", "55555555"),
        ]:
            with self.subTest(text=text):
                self.assertEqual(fb.INAT_REF.findall(text), [expected])

    def test_no_false_positives(self):
        for text in ["denatured 123456", "voucher MO-123456", "inat 12"]:
            with self.subTest(text=text):
                self.assertEqual(fb.INAT_REF.findall(text), [])


class MergeTests(unittest.TestCase):
    def test_genbank_copy_of_inat_observation_is_dropped(self):
        inat = [fb.FastaRecord("iNat111111", "Amanita x", "Ohio", "ACGT")]
        genbank = [
            fb.FastaRecord("OR000001.1", "Amanita x", "USA", "ACGT", inat_refs={111111}),
            fb.FastaRecord("OR000002.1", "Amanita y", "USA", "ACGA", inat_refs={999999}),
            fb.FastaRecord("OR000003.1", "Amanita z", "USA", "ACGG"),
        ]
        records, duplicates = fb.merge_records(inat, genbank)
        self.assertEqual(duplicates, 1)
        self.assertEqual([r.seq_id for r in records], ["iNat111111", "OR000002.1", "OR000003.1"])
        self.assertEqual(records[0].header(), ">iNat111111_OR000001.1_Amanita_x_Ohio")


class MultipleTaxaTests(unittest.TestCase):
    def test_filenames(self):
        a, b = fb.Taxon(48715, "Amanita muscaria"), fb.Taxon(123, "Amanita x")
        self.assertEqual(fb.default_filename([a], ITS), "Amanita_muscaria_48715_ITS.fasta")
        self.assertEqual(fb.default_filename([fb.Taxon(5)], ITS), "taxon_5_ITS.fasta")
        self.assertEqual(fb.default_filename([a, b], ITS), "combined_123_48715_ITS.fasta")
        self.assertEqual(fb.default_filename([a, b], ITS), fb.default_filename([b, a], ITS))

    def test_long_lists_get_short_distinct_filenames(self):
        first = fb.default_filename([fb.Taxon(i) for i in range(1, 51)], ITS)
        second = fb.default_filename([fb.Taxon(i) for i in range(2, 52)], ITS)
        self.assertTrue(first.startswith("combined_50taxa_"))
        self.assertLess(len(first), 50)
        self.assertNotEqual(first, second)

    def test_overlapping_taxa_are_combined_without_repeats(self):
        def rec(seq_id, refs=()):
            return fb.FastaRecord(seq_id, "Amanita x", "Ohio", "ACGT", inat_refs=set(refs))

        inat = {1: ["iNat111111"], 2: ["iNat111111", "iNat222222"]}
        # AA1 sits under taxon 1 in GenBank but cites an observation of taxon 2.
        genbank = {10: [("AA1", [222222])], 20: [("AA1", [222222]), ("AA2", [])]}
        taxa = [fb.Taxon(1, "a", [10]), fb.Taxon(2, "b", [20]), fb.Taxon(3, "c", [20])]
        with (
            tempfile.TemporaryDirectory() as tmp,
            contextlib.redirect_stdout(io.StringIO()) as out,
            unittest.mock.patch.object(fb, "REQUEST_DELAY", 0),
            unittest.mock.patch.object(
                fb, "inat_records", lambda t, _: [rec(i) for i in inat.get(t, [])]),
            unittest.mock.patch.object(
                fb, "genbank_records", lambda _n, t, _l, _m: [rec(*g) for g in genbank[t[0]]]),
        ):
            path = os.path.join(tmp, "out.fasta")
            result = fb.fetch_locus(taxa, ITS, path, ["inat", "genbank"], None, 100)
            with open(path, encoding="utf-8") as fh:
                headers = [line.strip() for line in fh if line.startswith(">")]
        self.assertEqual(headers, [
            ">iNat111111_Amanita_x_Ohio",
            ">iNat222222_AA1_Amanita_x_Ohio",
            ">AA2_Amanita_x_Ohio",
        ])
        self.assertEqual((result.inat, result.genbank, result.duplicates), (2, 2, 1))
        self.assertIn("No ITS sequences found for: c (3)", out.getvalue())


class GenbankTaxaTests(unittest.TestCase):
    """Which NCBI taxa are searched for an iNaturalist taxon of each rank."""

    # Section Amanita shares its name with the genus, as NCBI knows it.
    NCBI = {"Amanita": 41955, "Amanita muscaria": 41956, "Amanita regalis": 5}
    SPECIES = ["Amanita muscaria", "Amanita regalis", "Amanita nova"]

    def resolve(self, name, rank, level):
        taxon = fb.Taxon(1, name)
        species = {n: i for n, i in self.NCBI.items() if n in self.SPECIES}
        with (
            contextlib.redirect_stdout(io.StringIO()) as out,
            unittest.mock.patch.object(fb, "REQUEST_DELAY", 0),
            unittest.mock.patch.object(
                fb, "resolve_ncbi_taxid", lambda _n, n, _l: (self.NCBI.get(n), n)),
            unittest.mock.patch.object(
                fb, "fetch_species", lambda _t: dict.fromkeys(self.SPECIES, [])),
            unittest.mock.patch.object(fb, "resolve_synonyms", lambda *_: ({}, {})),
            unittest.mock.patch.object(fb, "resolve_species_taxids", lambda _n, _s: species),
        ):
            fb.resolve_genbank_taxa(taxon, fb.InatTaxon(name, [], rank, level), None)
        return taxon.ncbi_taxids, out.getvalue()

    def test_section_uses_member_species_not_the_genus_of_the_same_name(self):
        taxids, out = self.resolve("Amanita", "section", 13)
        self.assertEqual(taxids, [5, 41956])
        self.assertIn("2 of 3", out)
        self.assertIn("iNaturalist only: Amanita nova", out)

    def test_complex_uses_member_species_not_just_its_namesake(self):
        self.assertEqual(self.resolve("Amanita muscaria", "complex", 11)[0], [5, 41956])

    def test_genus_and_species_are_searched_directly(self):
        self.assertEqual(self.resolve("Amanita", "genus", 20)[0], [41955])
        self.assertEqual(self.resolve("Amanita muscaria", "species", 10)[0], [41956])

    def test_higher_rank_missing_from_ncbi_falls_back_to_species(self):
        self.assertEqual(self.resolve("Amaniteae", "tribe", 25)[0], [5, 41956])

    def test_species_missing_from_ncbi_is_not_expanded(self):
        self.assertEqual(self.resolve("Amanita nova", "species", 10)[0], [])


class FakeNcbi:
    """Answers every search with the given taxonomy records."""

    def __init__(self, *taxa):
        self.xml = "<TaxaSet>" + "".join(
            f"<Taxon><TaxId>{taxid}</TaxId><ScientificName>{name}</ScientificName>"
            f"<OtherNames>{other}</OtherNames></Taxon>" for taxid, name, other in taxa
        ) + "</TaxaSet>"

    def search(self, *_args, **_kwargs):
        return {"idlist": ["1"]}

    def get(self, *_args, **_kwargs):
        return unittest.mock.Mock(content=self.xml.encode())


class SynonymTests(unittest.TestCase):
    def resolve(self, ncbi, species, group=(), active=()):
        with unittest.mock.patch.object(fb, "is_active_species", lambda n: n in active):
            return fb.resolve_synonyms(ncbi, species, set(group) | set(species))

    def test_old_name_listed_by_inaturalist(self):
        found, merged = self.resolve(
            FakeNcbi((7, "Amanita punctata", "")), {"Amanita cheelii": ["Amanita punctata"]})
        self.assertEqual(found, {"Amanita cheelii": {7: "Amanita punctata"}})
        self.assertEqual(merged, {})

    def test_synonym_listed_by_ncbi(self):
        found, _ = self.resolve(
            FakeNcbi((8, "Meganotus everhartii", "<Synonym>Phellinus everhartii</Synonym>")),
            {"Phellinus everhartii": []})
        self.assertEqual(found, {"Phellinus everhartii": {8: "Meganotus everhartii"}})

    def test_unpublished_name_at_ncbi(self):
        other = ("<Name><ClassCDE>unpublished name</ClassCDE>"
                 "<DispName>Amanita arroasiana</DispName></Name>")
        found, _ = self.resolve(
            FakeNcbi((9, "Amanita sp. T81647-1", other)), {"Amanita arroasiana": []})
        self.assertEqual(found, {"Amanita arroasiana": {9: "Amanita sp. T81647-1"}})

    def test_species_merged_by_ncbi_but_separate_on_inaturalist_is_not_used(self):
        ncbi = FakeNcbi((5, "Leccinum holopus", "<Synonym>Leccinum nucatum</Synonym>"))
        for kwargs in ({"active": ["Leccinum holopus"]}, {"group": ["Leccinum holopus"]}):
            with self.subTest(**kwargs):
                found, merged = self.resolve(ncbi, {"Leccinum nucatum": []}, **kwargs)
                self.assertEqual(found, {})
                self.assertEqual(merged, {"Leccinum nucatum": "Leccinum holopus"})

    def test_partial_and_included_names_do_not_match(self):
        ncbi = FakeNcbi(
            (1, "Clitocybe lamoureae", "<Includes>Clitocybe sp. 'IN6'</Includes>"),
            (2, "Clitocybe x", "<Synonym>Clitocybe sp. 'IN6' var. y</Synonym>"),
        )
        self.assertEqual(self.resolve(ncbi, {"Clitocybe sp. 'IN6'": []}), ({}, {}))

    def test_headers_use_the_inaturalist_name_unless_ambiguous(self):
        self.assertEqual(
            fb.inat_names({"A x": {1: "B x"}, "A y": {2: "B y"}, "A z": {2: "B y"}}),
            {"b x": "A x"})
        record = fb.FastaRecord("AB1.1", "Meganotus everhartii", "USA", "ACGT")
        taxon = fb.Taxon(1, "Phellinus everhartii", [8],
                         renames={"meganotus everhartii": "Phellinus everhartii"})
        with (
            tempfile.TemporaryDirectory() as tmp,
            contextlib.redirect_stdout(io.StringIO()),
            unittest.mock.patch.object(fb, "genbank_records", lambda *_: [record]),
        ):
            path = os.path.join(tmp, "out.fasta")
            fb.fetch_locus([taxon], ITS, path, ["genbank"], None, 100)
            with open(path, encoding="utf-8") as fh:
                self.assertEqual(fh.readline().strip(), ">AB1.1_Phellinus_everhartii_USA")

    def test_inaturalist_synonyms_are_scientific_species_names_only(self):
        taxon = {"name": "Amanita x", "names": [
            {"name": "Amanita x", "lexicon": "scientific-names"},
            {"name": "Amanita y", "lexicon": "scientific-names"},
            {"name": "Amanita", "lexicon": "scientific-names"},
            {"name": "Fly Agaric", "lexicon": "english"},
        ]}
        self.assertEqual(fb.scientific_synonyms(taxon), ["Amanita y"])


if __name__ == "__main__":
    unittest.main()
