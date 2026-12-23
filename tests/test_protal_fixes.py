#!/usr/bin/env python3
"""Tests of protal's three eukaryote fixes (2026-11-28, format 8): the copies' prokaryote screen
(eukore/prokaryote_screen.py: GTDB's sketches indexed, a window that is a GTDB genome's flagged, a eukaryote's not,
low-complexity k-mers no evidence), the species pairs (eukore/species_pairs.py: the checks' identities, the median
over shared loci, what NCBI's and Open Tree's taxonomies say, the reason, which to keep), and the amendment of a
finished package (eukore/amend.py: copies.tsv's column and tiers, the tables, the manifest), `--stage amend`.
The screen's index and windows need sourmash (envs/eukore.yaml's): skipped without it.

    python3 -m unittest discover -s tests -t tests
"""

import gzip
import importlib.util
import io
import json
import os
import random
import sys
import tarfile
import tempfile
import types
import unittest
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from eukore import amend, ncbi as ncbi_mod, package, prokaryote_screen as ps, qc, species_pairs as sp, store, util  # noqa: E402
import fixtures as fx  # noqa: E402

HAS_SOURMASH = importlib.util.find_spec("sourmash") is not None
MAX_HASH = ps.max_hash_of(50)  # scaled 50 as sourmash makes it (YACHT's index names a scale): more hashes a short
#                                test sequence than GTDB's 1,000


def seq_of(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def mutated(seq, rate, seed):
    r = random.Random(seed)
    return "".join(r.choice([b for b in "ACGT" if b != c]) if r.random() < rate else c for c in seq)


BACTERIUM = seq_of(200_000, 1)
OTHER_BACTERIUM = seq_of(200_000, 2)
EUKARYOTE = seq_of(120_000, 3)

# a taxdump: fixtures' taxa and the pairs' genera
NODES = fx.NODES + [
    (100, 4892, "genus", "Hypomyces"), (101, 100, "species", "Hypomyces perniciosus"),
    (110, 4892, "genus", "Mycogone"), (111, 110, "species", "Mycogone perniciosa"),
    (120, 4892, "genus", "Drepanopeziza"), (121, 120, "species", "Drepanopeziza brunnea"),
    (130, 4892, "genus", "Marssonina"), (131, 130, "species", "Marssonina zanthoxyli"),
    (140, 4892, "genus", "Sarcopodium"), (141, 140, "species", "Sarcopodium sp. QM3-1"),
    (150, 4892, "genus", "Fusarium"), (151, 150, "species", "Fusarium oxysporum"),
    (170, 4892, "genus", "Trametes"), (171, 170, "species", "Trametes coccinea"),
    (180, 4892, "genus", "Pycnoporus"), (181, 180, "species", "Pycnoporus coccineus"),
]
SYNONYMS = fx.SYNONYMS + [(121, "Marssonina brunnea", "synonym"), (171, "Pycnoporus coccineus", "synonym")]


def taxdump(path):
    with tarfile.open(path, "w:gz") as tar:
        for name, lines in (("nodes.dmp", [f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\t0\t|\t1\t|\t1\t|\t1\t|\t1\t|\t1\t|\t0\t|\t0"
                                           f"\t|\t\t|\n" for t, p, r, _ in NODES]),
                            ("names.dmp", [f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in NODES]
                             + [f"{t}\t|\t{n}\t|\t\t|\t{c}\t|\n" for t, n, c in SYNONYMS])):
            data = "".join(lines).encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return path


def ott_archive(path):
    """Open Tree's release as its archive: one taxon holding both NCBI taxids of the stage-name pair."""
    rows = ["uid\t|\tparent_uid\t|\tname\t|\trank\t|\tsourceinfo\t|\tuniqname\t|\tflags\t|\t",
            "5317052\t|\t1\t|\tHypomyces perniciosus\t|\tspecies\t|\tif:204857,ncbi:101,ncbi:111\t|\t\t|\t\t|\t",
            "5000001\t|\t1\t|\tDrepanopeziza brunnea\t|\tspecies\t|\tncbi:121\t|\t\t|\t\t|\t"]
    syn = ["name\t|\tuid\t|\ttype\t|\tuniqname\t|\tsourceinfo\t|\t",
           "Mycogone perniciosa\t|\t5317052\t|\t\t|\t\t|\tncbi:111\t|\t"]
    with tarfile.open(path, "w:gz") as tar:
        for name, lines in (("ott3.7.3/taxonomy.tsv", rows), ("ott3.7.3/synonyms.tsv", syn)):
            data = ("\n".join(lines) + "\n").encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return path


def signature(name, seq):
    import sourmash  # noqa: PLC0415
    mh = sourmash.MinHash(n=0, ksize=31, max_hash=MAX_HASH)
    mh.add_sequence(seq, force=True)
    return [{"class": "sourmash_signature", "name": name, "signatures": [
        {"ksize": 31, "max_hash": MAX_HASH, "seed": 42, "molecule": "DNA", "mins": sorted(mh.hashes.keys())}]}]


def gtdb_sources(src_dir):
    """A stand-in of GTDB's sketches (two bacteria; the first holds a poly-A run) and metadata in SOURCES."""
    folder = ps.folder_of(src_dir)
    os.makedirs(folder, exist_ok=True)
    with zipfile.ZipFile(os.path.join(folder, ps.SKETCHES), "w") as z:
        for i, (name, seq) in enumerate((("GCF_000007125.1 Brucella melitensis", BACTERIUM + "A" * 2000),
                                         ("GCA_000008385.1 Wolbachia sp.", OTHER_BACTERIUM))):
            z.writestr(f"signatures/{i}.sig.gz", gzip.compress(json.dumps(signature(name, seq)).encode()))
    with gzip.open(os.path.join(folder, ps.METADATA[0]), "wt") as fh:
        fh.write("accession\tgtdb_taxonomy\tncbi_genome_category\n"
                 "RS_GCF_000007125.1\td__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Rhizobiales;"
                 "f__Rhizobiaceae;g__Brucella;s__Brucella melitensis\tnone\n"
                 "GB_GCA_000008385.1\td__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Rickettsiales;"
                 "f__Anaplasmataceae;g__Wolbachia;s__Wolbachia pipientis\tderived from metagenome\n")


class TestScreenRules(unittest.TestCase):
    def test_judge(self):
        self.assertTrue(ps.judge(100, 30))           # 30% of a window's hashes: a GTDB genome's DNA
        self.assertFalse(ps.judge(100, 3))           # a few shared hashes in a long window: no
        self.assertFalse(ps.judge(100, 1))
        self.assertTrue(ps.judge(3, 2))              # a short window (a transcript): half its hashes
        self.assertTrue(ps.judge(2, 1))
        self.assertFalse(ps.judge(10, 1))
        self.assertFalse(ps.judge(0, 0))

    def test_window_parts(self):
        self.assertEqual(ps.window_parts("1at2759|chr1|101-60200"), ("1at2759", "chr1", 101, 60200))
        self.assertEqual(ps.window_parts("1at2759|ENA|GKLH01011938|GKLH01011938.1|1-2400"),
                         ("1at2759", "ENA|GKLH01011938|GKLH01011938.1", 1, 2400))
        self.assertIsNone(ps.window_parts("broken"))

    def test_copy_value(self):
        hit = dict(flagged="t", share=0.734, top_hashes=73, window_hashes=100, gtdb_accession="RS_GCF_000007125.1",
                   gtdb_taxonomy="d__Bacteria;g__Brucella;s__Brucella melitensis")
        self.assertEqual(ps.copy_value(hit), "0.73:73/100:RS_GCF_000007125.1:s__Brucella melitensis")
        self.assertEqual(ps.copy_value(dict(hit, flagged="f")), "-")
        self.assertEqual(ps.copy_value(None), "-")

    def test_accession_key(self):
        self.assertEqual(ps.accession_key("RS_GCF_000007125.1"), "000007125")
        self.assertEqual(ps.accession_key("GCA_000007125.2 Brucella melitensis"), "000007125")
        self.assertIsNone(ps.accession_key("no accession"))

    def test_confidence(self):
        self.assertEqual(package.copy_confidence(dict(prokaryote="0.73:73/100:X:s__Y", own_species="t")),
                         ("low", "prokaryote"))
        self.assertEqual(package.copy_confidence(dict(prokaryote="-", own_species="t"))[0], "high")
        self.assertIn("prokaryote", package.COPY_COLUMNS)
        # a eukaryote's gene a GTDB MAG holds (introns, the genome not an isolate's): medium, prokaryote_mag
        self.assertEqual(package.copy_confidence(dict(prokaryote="0.75:72/96:M:s__UBA4466", own_species="t",
                                                      prokaryote_kind=ps.EUKARYOTE_IN_GTDB)),
                         ("medium", "prokaryote_mag"))

    def test_kind(self):
        self.assertEqual(ps.kind_of(True, "3", "derived from metagenome"), ps.EUKARYOTE_IN_GTDB)
        self.assertEqual(ps.kind_of(True, "1", "derived from metagenome"), ps.CONTAMINANT)  # no intron: can't tell
        self.assertEqual(ps.kind_of(True, "3", "isolate"), ps.CONTAMINANT)  # an isolate's genome holds no eukaryote
        self.assertEqual(ps.kind_of(True, "-", "derived from single cell"), ps.CONTAMINANT)
        self.assertEqual(ps.kind_of(False, "3", "derived from metagenome"), "-")
        # a transcriptome's copy: its pieces are no introns (since 2026-11-30)
        self.assertEqual(ps.kind_of(True, "2", "derived from metagenome", transcriptome=True), ps.CONTAMINANT)
        self.assertEqual(ps.kind_of(True, "1", "derived from metagenome", True, True), ps.CONTAMINANT)
        self.assertEqual(ps.flags_of(ps.CONTAMINANT), ("low", "prokaryote"))
        # a species' phylum (eukaryote_common's groups); a protist without one: two below Eukaryota (Alveolata)
        ncbi = types.SimpleNamespace(
            merged={}, rank_ids=lambda t: {"phylum": 6656} if t == 7227 else {},
            ancestors=lambda t: iter([5911, 5878, 33630, 2698737, 2759, 131567, 1] if t == 5911 else [t, 1]))
        of = ps.phylum_of(ncbi)
        self.assertEqual((of(7227), of("5911"), of(42)), (6656, 33630, 42))
        self.assertEqual(ps.flags_of(ps.EUKARYOTE_IN_GTDB), ("medium", "prokaryote_mag"))

    def test_summary(self):
        rows = [dict(flagged="t", species_taxid="4932", accession="A", set="busco", gtdb_taxonomy="g__Brucella;s__x"),
                dict(flagged="t", species_taxid="4932", accession="A", set="markers", gtdb_taxonomy="g__Brucella"),
                dict(flagged="f", species_taxid="6253", accession="B", set="busco", gtdb_taxonomy="g__Vibrio")]
        got = ps.summary(rows, supergroup_of=lambda t: "Opisthokonta")
        self.assertEqual((got["copies"], got["species"], got["copies_screened_with_hits"]), (2, 1, 3))
        self.assertEqual(got["by_supergroup"], {"Opisthokonta": {"copies": 2, "species": 1}})
        self.assertEqual(got["gtdb_genera"], {"g__Brucella": 2})


@unittest.skipUnless(HAS_SOURMASH, "no sourmash")
class TestScreen(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.src = cls.tmp.name
        gtdb_sources(cls.src)
        cls.state = ps.index(cls.src, 1, log=lambda *_a: None)
        cls.idx = ps.Index(cls.src)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_index(self):
        self.assertEqual(self.state["genomes"], 2)
        self.assertEqual(self.state["max_hash"], MAX_HASH)
        self.assertGreater(self.state["low_complexity_hashes"], 0)
        self.assertEqual(self.idx.genomes[0][1].split(";")[-1], "s__Brucella melitensis")
        self.assertEqual(self.idx.genomes[1][2], "derived from metagenome")
        self.assertEqual(ps.index(self.src, 1, log=lambda *_a: None), self.state)  # kept, not made again

    def test_contaminant_window_flagged(self):
        contig = mutated(BACTERIUM[10_000:70_000], 0.01, 7)  # a strain 99% alike
        got = ps.screen_windows({"1at2759|ctg9|1-60000": contig}, {"1at2759": ("ctg9", 25_001, 26_500)}, self.idx)
        hit = got["1at2759"]
        self.assertEqual(hit["flagged"], "t")
        self.assertEqual(hit["gtdb_accession"], "RS_GCF_000007125.1")
        self.assertGreater(hit["share"], 0.5)
        self.assertGreater(hit["ani_estimate"], 0.98)
        self.assertGreater(hit["copy_hashes"], 0)
        self.assertTrue(ps.copy_value(hit).endswith(":RS_GCF_000007125.1:s__Brucella melitensis"))

    def test_eukaryote_common(self):
        # a copy's hashes that copies of species of more than 2 phyla hold: a conserved eukaryote gene's (H3 on one
        # GTDB genome in 143 species, DB0.5), no evidence; within 2 phyla (Wolbachia's arthropods and nematodes) kept
        seq = OTHER_BACTERIUM[900:2400]

        def hits(species):
            return [(sp, ps.screen_windows({"1at2759|t|1-1500": seq}, {"1at2759": ("t", 1, 1500, "1")},
                                           self.idx)["1at2759"]) for sp in species]
        two = hits((1, 2, 3))
        self.assertEqual(ps.eukaryote_common(two, {1: "a", 2: "a", 3: "b"}.get, self.idx), (set(), 0))
        self.assertTrue(all(h["flagged"] == "t" and h["eukaryote_hashes"] == 0 for _s, h in two))
        three = hits((1, 2, 3))
        common, unflagged = ps.eukaryote_common(three, {1: "a", 2: "b", 3: "c"}.get, self.idx)
        self.assertEqual((len(common) > 0, unflagged), (True, 3))
        self.assertTrue(all(h["flagged"] == "f" and h["kind"] == "-" and h["eukaryote_hashes"] > 0
                            for _s, h in three))
        self.assertEqual(ps.copy_value(three[0][1]), "-")
        # a contaminant's contig in assemblies of three phyla: its flanks, the bacterium's DNA, still flag it
        contig = mutated(BACTERIUM[10_000:70_000], 0.01, 7)
        wide = [(sp, ps.screen_windows({"1at2759|ctg9|1-60000": contig}, {"1at2759": ("ctg9", 25_001, 26_500)},
                                       self.idx)["1at2759"]) for sp in (1, 2, 3)]
        ps.eukaryote_common(wide, {1: "a", 2: "b", 3: "c"}.get, self.idx)
        self.assertTrue(all(h["flagged"] == "t" and h["gtdb_accession"] == "RS_GCF_000007125.1" for _s, h in wide))
        self.assertTrue(all(h["prokaryote_hashes"] > 0 for _s, h in wide))

    def test_eukaryote_window_not(self):
        got = ps.screen_windows({"1at2759|chr2|1-100000": EUKARYOTE[:100_000]}, {"1at2759": ("chr2", 50_001, 51_000)},
                                self.idx)
        self.assertEqual(got, {})

    def test_low_complexity_no_evidence(self):
        window = EUKARYOTE[:50_000] + "A" * 3000 + EUKARYOTE[50_000:100_000]
        self.assertEqual(ps.screen_windows({"2at2759|chr3|1-103000": window}, {}, self.idx), {})

    def test_eukaryote_with_an_insert_not_flagged(self):
        # a eukaryote window with 300 bases of a bacterium (an insertion, a transfer): a few hashes, not the window
        window = EUKARYOTE[:60_000] + BACTERIUM[5_000:5_300] + EUKARYOTE[60_000:110_000]
        got = ps.screen_windows({"3at2759|chr4|1-110300": window}, {}, self.idx)
        self.assertTrue(not got or got["3at2759"]["flagged"] == "f")

    def test_short_transcript_flagged(self):
        got = ps.screen_windows({"1at2759|ENA|GIHH01000001|GIHH01000001.1|1-1500": OTHER_BACTERIUM[900:2400]}, {},
                                self.idx)
        self.assertEqual(got["1at2759"]["flagged"], "t")
        self.assertEqual(got["1at2759"]["gtdb_category"], "derived from metagenome")
        self.assertEqual(got["1at2759"]["kind"], ps.CONTAMINANT)  # a transcript: no intron to tell

    def test_eukaryote_gene_in_a_mag(self):
        # a copy with introns whose window a MAG holds: the MAG binned with the eukaryote's contig
        got = ps.screen_windows({"1at2759|ctg|1-30000": OTHER_BACTERIUM[50_000:80_000]},
                                {"1at2759": ("ctg", 10_001, 12_000, "3")}, self.idx)
        self.assertEqual((got["1at2759"]["flagged"], got["1at2759"]["kind"], got["1at2759"]["exons"]),
                         ("t", ps.EUKARYOTE_IN_GTDB, "3"))
        # the same in a transcriptome: miniprot's pieces of a transcript, a contaminant's (since 2026-11-30)
        got = ps.screen_windows({"1at2759|ctg|1-30000": OTHER_BACTERIUM[50_000:80_000]},
                                {"1at2759": ("ctg", 10_001, 12_000, "3")}, self.idx, transcriptome=True)
        self.assertEqual((got["1at2759"]["flagged"], got["1at2759"]["kind"]), ("t", ps.CONTAMINANT))


class TestPairs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.ncbi = ncbi_mod.Ncbi(taxdump(os.path.join(cls.tmp.name, "taxdump.tar.gz")))
        cls.ott = ott_archive(os.path.join(cls.tmp.name, "ott3.7.3.tgz"))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def identities(self, pairs, loci=25):
        species_of = {f"G{t}": t for a, b, _i in pairs for t in (a, b)}
        got = sp.Identities(species_of)
        for a, b, ident in pairs:
            for i in range(loci):
                got.add(f"{i}at2759", f"G{a}", f"G{b}", ident)
                got.add(f"{i}at2759", f"G{b}", f"G{a}", ident - 0.5)  # the other direction: the best taken
        return got

    def test_identities_best_per_locus(self):
        species_of = {"A1": 4932, "A2": 4932, "B": 27291}
        got = sp.Identities(species_of)
        got.add("1at2759", "A1", "B", 99.0)
        got.add("1at2759", "B", "A2", 99.6)            # the species' second genome: the best of them
        got.add("1at2759", "A1#2", "B", 100.0)         # an alternate: left out
        got.add("1at2759", "A1", "A2", 100.0)          # one species: left out
        got.add("2at2759", "A1", "B", 90.0)            # under RECORD_MIN: not kept
        self.assertEqual({k: list(v) for k, v in got.pairs().items()}, {(4932, 27291): [99.6]})

    def test_median_low(self):
        self.assertEqual(sp.median_low([99.0, 99.5, 100.0], 3), 99.5)
        self.assertEqual(sp.median_low([99.0, 99.5, 100.0], 5), 99.0)   # two unmeasured: under RECORD_MIN
        self.assertIsNone(sp.median_low([99.0, 99.5], 5))
        self.assertEqual(sp.median_low([99.0, 100.0], 2), 99.0)          # the lower of two

    def test_rows_of(self):
        got = self.identities([(4932, 27291, 99.6), (101, 111, 99.9)], loci=25).pairs()
        loci = {t: {f"{i}at2759" for i in range(30)} for t in (4932, 27291, 101, 111)}
        rows = sp.rows_of(got, loci)
        self.assertEqual([(r["taxid_a"], r["taxid_b"]) for r in rows], [(101, 111), (4932, 27291)])
        self.assertEqual((rows[0]["loci_shared"], rows[0]["loci_99"], rows[0]["median_identity"],
                          rows[0]["same_species"]), (30, 25, 99.9, "t"))
        few = sp.rows_of(self.identities([(4932, 27291, 99.6)], loci=10).pairs(), loci)
        # 10 of 30 shared loci measured: the median under PAIR_MIN, a candidate a taxonomy alone can list
        self.assertEqual([(r["median_identity"], r.get("candidate")) for r in few], [("-", True)])
        self.assertEqual(sp.annotate(few, self.ncbi, {}, log=lambda *_a: None), [])  # no taxonomy: not listed
        few = sp.rows_of(self.identities([(4932, 27291, 99.6)], loci=10).pairs(), {})
        self.assertEqual(few[0]["same_species"], "f")  # 10 shared loci, all 99.6: listed, under LOCI_MIN

    def test_taxonomy_names_one_species(self):
        # Hypomyces perniciosus and Mycogone perniciosa: 12 of 40 loci 98% alike, one Open Tree taxon: listed, t
        loci = {t: {f"{i}at2759" for i in range(40)} for t in (101, 111)}
        rows = sp.rows_of(self.identities([(101, 111, 98.6)], loci=12).pairs(), loci)
        ott = sp.read_ott(self.ott, {101, 111}, set())
        out = sp.annotate(rows, self.ncbi, {101: dict(accession="G101"), 111: dict(accession="G111")}, None, ott,
                          log=lambda *_a: None)
        self.assertEqual([(r["median_identity"], r["same_species"], r["reason"], r["loci_98"]) for r in out],
                         [("-", "t", "synonym", 12)])
        self.assertNotIn("candidate", out[0])

    def test_backing(self):
        ott = sp.read_ott(self.ott, {101, 111, 121, 131}, {"Mycogone perniciosa"})
        self.assertEqual(ott[0][111], ("5317052", "Hypomyces perniciosus"))  # a taxon's second NCBI id read too
        species, genus, accepted = sp.backing(101, 111, self.ncbi, ott, links=sp.genus_links(self.ncbi, set()))
        self.assertIn("Open Tree: one taxon, Hypomyces perniciosus (ott5317052)", species)
        self.assertEqual(accepted, 101)
        self.assertIn("one epithet (perniciosus, perniciosa)", genus)
        species, genus, accepted = sp.backing(171, 181, self.ncbi)
        self.assertEqual((species, accepted), (["NCBI: Pycnoporus coccineus a synonym of Trametes coccinea"], 171))
        links = sp.genus_links(self.ncbi, {"Drepanopeziza", "Marssonina"})
        self.assertIn("Marssonina", links["Drepanopeziza"])
        species, genus, _a = sp.backing(121, 131, self.ncbi, links=links)
        self.assertEqual((species, genus), ([], ["NCBI: genera Drepanopeziza and Marssonina linked by synonyms"]))
        self.assertEqual(sp.epithet("Hypomyces perniciosus"), sp.epithet("Mycogone perniciosa"))
        self.assertIsNone(sp.epithet("Sarcopodium sp. QM3-1"))

    def test_annotate_reasons_and_keep(self):
        pairs = [(4932, 27291, 99.6), (101, 111, 99.9), (121, 131, 99.2), (141, 151, 99.8), (171, 181, 99.9)]
        got = self.identities(pairs).pairs()
        rows = sp.rows_of(got, {})
        info = {t: dict(accession=f"G{t}", tier="genome", type_material="-", loci=120) for p in pairs for t in p[:2]}
        info[27291]["type_material"] = "assembly from type material"
        ott = sp.read_ott(self.ott, set(info), {self.ncbi.name[t] for t in info})
        out = {(r["taxid_a"], r["taxid_b"]): r for r in sp.annotate(rows, self.ncbi, info, None, ott,
                                                                    log=lambda *_a: None)}
        self.assertEqual(out[(101, 111)]["reason"], "synonym")
        self.assertEqual(out[(101, 111)]["keep_name"], "Hypomyces perniciosus")
        self.assertEqual(out[(4932, 27291)]["reason"], "congeners")
        self.assertEqual(out[(4932, 27291)]["keep_accession"], "G27291")  # type material
        self.assertEqual(out[(4932, 27291)]["shared_rank"], "genus")
        self.assertEqual(out[(121, 131)]["reason"], "genus_synonym")
        self.assertEqual(out[(141, 151)]["reason"], "cross_genus")
        self.assertEqual(out[(141, 151)]["keep_name"], "Fusarium oxysporum")  # a named species over an isolate's
        self.assertIn("misnamed", out[(141, 151)]["note"])
        self.assertEqual(out[(171, 181)]["keep_accession"], "G171")  # the one naming the other a synonym
        self.assertEqual(set(out[(101, 111)]), set(sp.COLUMNS))
        self.assertEqual(sp.summary(list(out.values()))["by_reason"]["cross_genus"], 1)

    def test_hybrid(self):
        import numpy as np  # noqa: PLC0415
        rows = sp.rows_of(self.identities([(4932, 27291, 99.5)]).pairs(), {})
        sketches = {"G4932": (MAX_HASH, np.arange(1000, dtype=np.uint64)),       # holds the other whole
                    "G27291": (MAX_HASH, np.arange(400, dtype=np.uint64))}
        out = sp.annotate(rows, self.ncbi, {4932: dict(accession="G4932"), 27291: dict(accession="G27291")},
                          sketches.get, log=lambda *_a: None)
        self.assertEqual(out[0]["reason"], "hybrid_or_polyploid")
        self.assertEqual((out[0]["share_a"], out[0]["share_b"]), ("0.400", "1.000"))

    def test_sketches_read_by_a_pool(self):
        # since 2026-11-28 the listed pairs' sketches are read `threads` at once by a pool of processes (one after
        # another until then: 41,894 pairs in 33 minutes at 0.4 cores); the rows the same either way
        from eukore import genomes, metadata  # noqa: PLC0415
        hashes = {"G4932": range(0, 1000), "G27291": range(0, 400), "G101": range(5000, 5600),
                  "G111": range(5100, 5700)}
        with tempfile.TemporaryDirectory() as work:
            for acc, mins in hashes.items():
                folder = genomes.done_dir(work, acc)
                os.makedirs(folder)
                sig = [{"name": acc, "signatures": [{"ksize": 31, "molecule": "DNA", "max_hash": MAX_HASH,
                                                     "mins": list(mins)}]}]
                with gzip.open(os.path.join(folder, metadata.SKETCH), "wt") as fh:
                    json.dump(sig, fh)
            rows = sp.rows_of(self.identities([(4932, 27291, 99.5), (101, 111, 99.9)]).pairs(), {})
            info = {t: dict(accession=f"G{t}") for t in (4932, 27291, 101, 111)}
            info[999] = dict(accession="G999")  # no pair of its: not read
            reader = sp.sketch_reader(work)
            serial = sp.annotate(rows, self.ncbi, info, reader, log=lambda *_a: None)
            pooled = sp.annotate(rows, self.ncbi, info, reader, log=lambda *_a: None, threads=3)
            self.assertEqual(pooled, serial)
            by_pair = {(r["taxid_a"], r["taxid_b"]): r for r in pooled}
            self.assertEqual((by_pair[(4932, 27291)]["reason"], by_pair[(4932, 27291)]["share_b"]),
                             ("hybrid_or_polyploid", "1.000"))
            self.assertNotEqual(by_pair[(101, 111)]["ani"], "-")
            self.assertEqual(set(sp.read_sketches(reader, ["G101", "-", None, "G101", "G111"], 2)), {"G101", "G111"})

    def test_from_kept(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name, lines in (("1at2759.abc.hits.gz", ["A\tB\t99.5", "B\tA\t99.7"]),
                                ("2at2759~1.def.hits.gz", ["A\tB\t99.9"]), ("2at2759~2.def.hits.gz", ["B\tA\t98.5"])):
                with gzip.open(os.path.join(tmp, name), "wt") as fh:
                    fh.write("\n".join(lines) + "\n")
            got = sp.from_kept(tmp, {"A": 4932, "B": 27291}, log=lambda *_a: None).pairs()
        self.assertEqual(list(got[(4932, 27291)]), [99.7, 99.9])

    def test_check_fills_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            vsearch = fx.vsearch(tmp)
            cds = seq_of(600, 9)
            copies = {("A", "1at2759"): cds, ("B", "1at2759"): mutated(cds, 0.004, 1),
                      ("C", "1at2759"): mutated(cds, 0.2, 2)}
            pairs = {}
            qc.check(copies, {"A": 4932, "B": 27291, "C": 5476}, self.ncbi, vsearch, pairs=pairs)
        got = pairs["identities"].pairs()
        self.assertIn((4932, 27291), got)
        self.assertNotIn((4932, 5476), got)  # 80% alike: under RECORD_MIN
        self.assertEqual(pairs["loci"][5476], {"1at2759"})


class TestAmend(unittest.TestCase):
    def test_rewrite_copies(self):
        with tempfile.TemporaryDirectory() as tmp:
            os.makedirs(os.path.join(tmp, "busco"))
            path = os.path.join(tmp, "busco", "copies.tsv")
            with open(path, "w") as fh:
                fh.write("accession\tlocus\tconfidence\tflags\n"
                         "A\t1at2759\thigh\t-\nA\t2at2759\tmedium\tfragmented\nB\t1at2759\tlow\town_species,gap\n")
            counts = amend.rewrite_copies(tmp, {("A", "1at2759"): ("0.9:9/10:G:s__x", ps.CONTAMINANT),
                                                ("B", "1at2759"): ("0.5:1/2:G:s__y", ps.CONTAMINANT),
                                                ("A", "2at2759"): ("0.7:7/10:M:s__z", ps.EUKARYOTE_IN_GTDB)})
            rows = package.read_table(tmp, "busco/copies.tsv")
        self.assertEqual([(r["confidence"], r["flags"], r["prokaryote"]) for r in rows],
                         [("low", "prokaryote", "0.9:9/10:G:s__x"),
                          ("medium", "prokaryote_mag,fragmented", "0.7:7/10:M:s__z"),
                          ("low", "own_species,prokaryote,gap", "0.5:1/2:G:s__y")])
        self.assertEqual(counts, {"low": 2, "medium": 1})

    def test_stage_parsed(self):
        import eukore_build  # noqa: PLC0415
        self.assertEqual(eukore_build.stages_of("amend"), ("amend",))
        self.assertIsNone(eukore_build.stages_of("amend,package"))

    @unittest.skipUnless(sys.platform.startswith("linux"), "bash, and stand-ins on the PATH")
    def test_eukore_sh_amend(self):
        """tools/eukore.sh amend: the fetch job on the download partition, the amendment after it (afterany) with
        FINAL_OPTS where AMEND_OPTS is empty; each job one call of --stage amend."""
        import stat  # noqa: PLC0415
        import subprocess  # noqa: PLC0415
        script = os.path.join(os.path.dirname(HERE), "tools", "eukore.sh")
        with tempfile.TemporaryDirectory() as tmp:
            bin_dir, log = os.path.join(tmp, "bin"), os.path.join(tmp, "calls")
            os.makedirs(bin_dir)
            for name, body in (("sbatch", 'echo "sbatch $*" >> "$CALLS"; n=$(grep -c ^sbatch "$CALLS"); '
                                          'echo "$((100 + n));cluster"'),
                               ("micromamba", "true"), ("python3", 'echo "python3 $*" >> "$CALLS"'),
                               ("scancel", 'echo "scancel $*" >> "$CALLS"')):
                with open(os.path.join(bin_dir, name), "w", newline="\n") as fh:
                    fh.write("#!/bin/bash\n" + body + "\n")
                os.chmod(os.path.join(bin_dir, name), stat.S_IRWXU)
            out = os.path.join(tmp, "o")
            os.makedirs(os.path.join(out, "Eukore_2026.11"))
            with open(os.path.join(out, "Eukore_2026.11", "manifest.json"), "w") as fh:
                json.dump(dict(format=7, version="2026.11"), fh, indent=1)
            conf = os.path.join(tmp, "eukore.conf")
            with open(conf, "w", newline="\n") as fh:
                fh.write(f"PDIR=/p\nWORK={tmp}/w\nOUT={out}\nGEN=/g\nVERSION=2026.11\nLOGS={tmp}/runs\n"
                         "SOURCES=/s\nFINAL_OPTS=(--keep_gb 1000 --protal /bin/protal)\nFETCH_OPTS=(--downloads 12)\n"
                         "SBATCH_FETCH=(-p download)\nSBATCH_FINAL=(--mem=800G)\n")
            env = {k: v for k, v in os.environ.items() if not k.startswith(("SLURM_", "EUKORE_")) and k != "AFTER"}
            env.update(PATH=bin_dir + os.pathsep + env["PATH"], CALLS=log, EUKORE_CONF=conf)
            got = subprocess.run(["bash", script, "amend"], env=env, capture_output=True, text=True)
            with open(log) as fh:
                calls = fh.read().splitlines()
            os.remove(log)
            self.assertEqual((got.returncode, len(calls)), (0, 2), got.stderr)
            self.assertIn("-p download", calls[0])
            self.assertIn(f"{script} _amend_fetch", calls[0])
            self.assertIn("--dependency=afterany:101", calls[1])
            self.assertIn(f"{script} _amend", calls[1])
            for step, said in (("_amend_fetch", "--amend_fetch"), ("_amend", "--keep_gb 1000 --protal")):
                subprocess.run(["bash", script, step], env=dict(env, SLURM_JOB_ID="7"), capture_output=True,
                               text=True)
                with open(log) as fh:
                    call = fh.read()
                os.remove(log)
                self.assertIn("--stage amend", call)
                self.assertIn(said, call)
                self.assertIn("--downloads 12" if step == "_amend_fetch" else "--protal /bin/protal", call)
            with open(os.path.join(out, "Eukore_2026.11", "manifest.json"), "w") as fh:  # not amended: no job
                json.dump(dict(format=10, version="2026.11"), fh, indent=1)
            got = subprocess.run(["bash", script, "amend"], env=env, capture_output=True, text=True)
            self.assertEqual((got.returncode, os.path.exists(log)), (1, False), got.stdout)

    def test_eukore_sh_sketch_genomes(self):
        """tools/eukore.sh build and final with FINAL_OPTS' --protal (since 2026-11-28): a download job fetching the
        newest finished package's pruned representatives (--stage amend --amend_fetch of that package) before the
        final job, which waits for it; none without --protal or without a finished package."""
        import stat  # noqa: PLC0415
        import subprocess  # noqa: PLC0415
        script = os.path.join(os.path.dirname(HERE), "tools", "eukore.sh")
        with tempfile.TemporaryDirectory() as tmp:
            bin_dir, log = os.path.join(tmp, "bin"), os.path.join(tmp, "calls")
            os.makedirs(bin_dir)
            for name, body in (("sbatch", 'echo "sbatch $*" >> "$CALLS"; n=$(grep -c ^sbatch "$CALLS"); '
                                          'echo "$((100 + n));cluster"'),
                               ("micromamba", "true"), ("python3", 'echo "python3 $*" >> "$CALLS"'),
                               ("scancel", 'echo "scancel $*" >> "$CALLS"')):
                with open(os.path.join(bin_dir, name), "w", newline="\n") as fh:
                    fh.write("#!/bin/bash\n" + body + "\n")
                os.chmod(os.path.join(bin_dir, name), stat.S_IRWXU)
            out = os.path.join(tmp, "o")
            os.makedirs(os.path.join(tmp, "w", "sources"))
            with open(os.path.join(tmp, "w", "sources", "taxdump.tar.gz"), "w") as fh:
                fh.write("its taxonomy")
            conf = os.path.join(tmp, "eukore.conf")
            with open(conf, "w", newline="\n") as fh:
                fh.write(f"PDIR=/p\nWORK={tmp}/w\nOUT={out}\nGEN=/g\nVERSION=2026.12\nLOGS={tmp}/runs\nTASKS=3\n"
                         "FINAL_OPTS=(--keep_gb 1000 ${TEST_PROTAL:+--protal /bin/protal})\n"
                         "SKETCH_FROM=${TEST_SKETCH_FROM:-}\n"
                         "FETCH_OPTS=(--downloads 12)\nSBATCH_FETCH=(-p download)\nSBATCH_FINAL=(--mem=800G)\n")
            env = {k: v for k, v in os.environ.items() if not k.startswith(("SLURM_", "EUKORE_")) and k != "AFTER"}
            env.update(PATH=bin_dir + os.pathsep + env["PATH"], CALLS=log, EUKORE_CONF=conf, TEST_PROTAL="1")

            def run(*args, **more):
                got = subprocess.run(["bash", script, *args], env=dict(env, **more), capture_output=True, text=True)
                calls = []
                if os.path.isfile(log):
                    with open(log) as fh:
                        calls = fh.read().splitlines()
                    os.remove(log)
                return got, calls

            def package(version, age, folder=out):
                os.makedirs(os.path.join(folder, f"Eukore_{version}"))
                path = os.path.join(folder, f"Eukore_{version}", "manifest.json")
                with open(path, "w") as fh:
                    fh.write("{}")
                os.utime(path, (age, age))
            # no finished package and no done genome: a first build's genomes are all on disk, no job for them
            got, calls = run("final")
            self.assertEqual((got.returncode, len(calls)), (0, 1), got.stderr)
            self.assertIn("no finished package", got.stdout)
            # done genomes but no package in OUT (2026-11-28: a rebuild into a new OUT): stop, SKETCH_FROM said
            os.makedirs(os.path.join(tmp, "w", "done"))
            with open(os.path.join(tmp, "w", "done", "GCA_1.1.zip"), "w") as fh:
                fh.write("done")
            got, calls = run("final")
            self.assertEqual((got.returncode, calls), (1, []), got.stdout)
            self.assertIn("SKETCH_FROM", got.stderr)
            got, calls = run("final", TEST_SKETCH_FROM="none")
            self.assertEqual((got.returncode, len(calls)), (0, 1), got.stderr)
            self.assertIn("SKETCH_FROM=none", got.stdout)
            got, calls = run("final", TEST_SKETCH_FROM=f"{tmp}/old/Eukore_2026.09")
            self.assertEqual((got.returncode, calls), (1, []), got.stdout)
            self.assertIn("is no finished package", got.stderr)
            package("2026.09", 500_000, os.path.join(tmp, "old"))
            got, calls = run("final", TEST_SKETCH_FROM=f"{tmp}/old/Eukore_2026.09/")
            self.assertEqual((got.returncode, len(calls)), (0, 2), got.stderr)
            self.assertIn(f"{tmp}/old/Eukore_2026.09's representatives", got.stdout)
            package("2026.10", 1_000_000)
            package("2026.11", 2_000_000)
            package("2026.11_benchmarks", 3_000_000)  # not a package
            got, calls = run("final")
            self.assertEqual((got.returncode, len(calls)), (0, 2), got.stderr)
            for said in ("-J Eukore-sketch_genomes", "-p download", f"{script} _sketch_genomes"):
                self.assertIn(said, calls[0])
            self.assertNotIn("--dependency", calls[0])
            self.assertIn("--dependency=afterany:101 ", calls[1])
            self.assertIn(f"{script} _final", calls[1])
            self.assertIn(f"{out}/Eukore_2026.11's representatives", got.stdout)
            got, calls = run("final", AFTER="77")
            self.assertIn("--dependency=afterany:77 ", calls[0])
            self.assertIn("--dependency=afterany:101:77 ", calls[1])
            # build: the fetch beside the array, the final job after both
            got, calls = run("build", AFTER="77")
            self.assertEqual((got.returncode, len(calls)), (0, 3), got.stderr)
            self.assertIn("--dependency=afterok:77 ", calls[0])
            self.assertIn("-J Eukore-process", calls[1])
            self.assertIn("--dependency=afterany:102:101,afterok:77 ", calls[2])
            # without --protal: no such job
            got, calls = run("final", TEST_PROTAL="")
            self.assertEqual((got.returncode, len(calls)), (0, 1), got.stderr)
            self.assertNotIn("sketch_genomes", calls[0])
            # the job itself: --stage amend --amend_fetch of the package it was given (in its own OUT), else of the
            # newest
            for given, folder, version in ((f"{out}/Eukore_2026.10", out, "2026.10"), ("", out, "2026.11"),
                                           (f"{tmp}/old/Eukore_2026.09/", f"{tmp}/old", "2026.09")):
                got, calls = run("_sketch_genomes", SLURM_JOB_ID="7", EUKORE_SKETCH_FROM=given)
                self.assertEqual(got.returncode, 0, got.stderr)
                self.assertIn("--stage amend", calls[0])
                self.assertIn(f"--amend_fetch --out {folder} --version {version} --downloads 12", calls[0])

    def test_fetch_missing(self):
        """--amend_fetch: the sketch's representatives not on disk fetched (a size unknown, `-`, too), not a poor
        genome's (its copies left out), a transcriptome's, nor one on disk; and their species' further assemblies of the
        panel and merged ones, one's error its own failure, not the assemblies the package only lists."""
        from unittest import mock  # noqa: PLC0415
        from eukore import genomes as genomes_mod  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            pkg, gen = os.path.join(tmp, "pkg"), os.path.join(tmp, "genomes")
            os.makedirs(os.path.join(pkg, "busco"))
            os.makedirs(gen)
            rows = [("GCA_1.1", 1, "ncbi", "genome", "12000000"), ("GCA_2.1", 2, "ncbi", "draft", "-"),
                    ("GCA_3.1", 3, "ncbi", "poor", "5000000"), ("GAAA01000000", 4, "tsa", "transcriptome", "9"),
                    ("GCA_5.1", 5, "ncbi", "genome", "7000000"), ("GCA_6.1", 5, "intraspecific", "-", "7000000"),
                    ("GCA_7.1", 1, "merged", "genome", "12000000"), ("GCA_8.1", 1, "assembly", "-", "12000000"),
                    ("GCA_9.1", 3, "intraspecific", "-", "5000000")]
            package._tsv(os.path.join(pkg, "genomes.tsv"), ("accession", "fetched", "species_taxid", "representative",
                                                             "source", "tier", "genome_size", "ftp"),
                         [dict(accession=a, fetched=a, species_taxid=t, source=s, tier=tier,
                               representative="t" if s in ("ncbi", "tsa") else "f", genome_size=size,
                               ftp=f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/x/{a}_asm/")
                          for a, t, s, tier, size in rows])
            package._tsv(os.path.join(pkg, "busco", "copies.tsv"), ("accession", "locus"),
                         [dict(accession=a, locus="1at2759") for a in ("GCA_1.1", "GCA_2.1", "GCA_5.1")])
            with open(os.path.join(gen, "GCA_5.1.fna.gz"), "w") as fh:
                fh.write("on disk")
            asked = []

            def fake(job, path, **_how):
                asked.append((job["accession"], job["url"]))
                if job["accession"] == "GCA_6.1":
                    raise OSError("disk full")
                with open(path, "w") as fh:
                    fh.write(">c\nACGT\n")
                return ""
            with mock.patch.object(genomes_mod, "fetch_genome", fake):
                fetched, failed = amend.fetch_missing(pkg, gen, 2, log=lambda *_a: None)
        self.assertEqual((fetched, failed), (3, [("GCA_6.1", "OSError: disk full")]))
        self.assertEqual(sorted(a for a, _u in asked), ["GCA_1.1", "GCA_2.1", "GCA_6.1", "GCA_7.1"])
        self.assertTrue(all(u.endswith("_asm_genomic.fna.gz") for _a, u in asked))

    def test_urls(self):
        genomes = {"GCA_013085055.1": dict(fetched="GCF_013085055.1", ftp="https://ftp.ncbi.nlm.nih.gov/genomes/all/"
                                           "GCA/013/085/055/GCA_013085055.1_ASM1308505v1/"),
                   "GCA_000146045.2": dict(fetched="GCA_000146045.2", ftp="https://ftp.ncbi.nlm.nih.gov/genomes/all/"
                                           "GCA/000/146/045/GCA_000146045.2_R64/")}
        with tempfile.TemporaryDirectory() as tmp:
            got = amend.urls(tmp, genomes)
        self.assertEqual(got["GCA_013085055.1"], "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/013/085/055/"
                         "GCF_013085055.1_ASM1308505v1/GCF_013085055.1_ASM1308505v1_genomic.fna.gz")
        self.assertTrue(got["GCA_000146045.2"].endswith("GCA_000146045.2_R64/GCA_000146045.2_R64_genomic.fna.gz"))

    def test_run(self):
        """A finished package of three genomes amended: a contaminant copy flagged (with sourmash), the pair table
        from the kept checks, the manifest's files, inputs and format; amended no more once of format 8."""
        from eukore.genomes import done_dir  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            work, src, pkg = (os.path.join(tmp, n) for n in ("work", "src", "Eukore_2026.11"))
            for d in (work, src, os.path.join(pkg, "busco"), os.path.join(pkg, "markers")):
                os.makedirs(d)
            ncbi = ncbi_mod.Ncbi(taxdump(os.path.join(src, "taxdump.tar.gz")))
            gens = [("GA", 4932, "genome"), ("GB", 27291, "genome"), ("GC", 5476, "draft")]
            package._tsv(os.path.join(pkg, "genomes.tsv"), ("accession", "species_taxid", "representative", "source",
                                                             "tier", "organism", "loci", "type_material", "ftp"),
                         [dict(accession=a, species_taxid=t, representative="t", source="ncbi", tier=tier,
                               organism=ncbi.name[t], loci=25, type_material="-", ftp="-") for a, t, tier in gens])
            package._tsv(os.path.join(pkg, "species.tsv"), ("taxid", "eukaryome", "eukaryome_match"), [])
            loci = [f"{i}at2759" for i in range(25)]
            package._tsv(os.path.join(pkg, "busco", "copies.tsv"),
                         ("accession", "locus", "exons", "confidence", "flags", "choice"),
                         [dict(accession=a, locus=lo, exons=1, confidence="high", flags="-", choice="hmm")
                          for a, _t, _x in gens for lo in loci])
            # the kept checks: GA and GB 99.7% alike at every locus, GC apart
            qc_dir = os.path.join(work, "qc", "busco")
            os.makedirs(qc_dir)
            for lo in loci:
                with gzip.open(os.path.join(qc_dir, f"{lo}.x.hits.gz"), "wt") as fh:
                    fh.write("GA\tGB\t99.7\nGB\tGA\t99.7\nGC\tGA\t85.0\n")
            # the done genomes' windows: GC's first copy on a Brucella contig
            for a, _t, _x in gens:
                windows = {f"{lo}|{a}_c{i}|1-30000": (BACTERIUM[20_000:50_000] if (a, i) == ("GC", 0) else
                                                      seq_of(30_000, 10 + ord(a[1]) * 10 + i))
                           for i, lo in enumerate(loci[:2])}
                store.put(done_dir(work, a), {
                    "windows.fna.gz": gzip.compress("".join(f">{n}\n{s}\n" for n, s in windows.items()).encode()),
                    "loci.tsv": ("locus\tstatus\tcontig\tstart\tend\n" + "".join(
                        f"{lo}\tSingle\t{a}_c{i}\t10001\t11500\n" for i, lo in enumerate(loci[:2]))).encode()})
            if HAS_SOURMASH:
                gtdb_sources(src)
            files = {}
            for dirpath, _d, names in os.walk(pkg):
                for name in names:
                    p = os.path.join(dirpath, name)
                    files[os.path.relpath(p, pkg).replace(os.sep, "/")] = [os.path.getsize(p), util.md5(p)]
            with open(os.path.join(pkg, package.MANIFEST), "w") as fh:
                json.dump(dict(format=7, version="2026.11", inputs={}, counts={}, files=files), fh)
            manifest = amend.run(pkg, work, src, ncbi, os.path.join(tmp, "genomes"), threads=1, log=lambda *_a: None)
            pairs = package.read_table(pkg, sp.TABLE)
            copies = package.read_table(pkg, "busco/copies.tsv") if HAS_SOURMASH else []
            whole = package.check(pkg, deep=True)
            with self.assertRaisesRegex(SystemExit, "is of format 8, only format 7 is amended: nothing changed"):
                amend.run(pkg, work, src, ncbi, os.path.join(tmp, "genomes"), threads=1, log=lambda *_a: None)
            self.assertEqual(package.read(pkg), manifest)
            # a file made again of the size the manifest knows (a sketch of the same entries): hashed anew
            with open(os.path.join(pkg, sp.TABLE), "r+b") as fh:
                fh.write(b"X")
            amend.update_manifest(pkg, {}, {}, dict(added=[sp.TABLE], changed=[]))
            self.assertIsNone(package.check(pkg, deep=True))
        self.assertEqual(manifest["format"], 8)
        self.assertEqual(manifest["amended"][0]["format_before"], 7)
        self.assertEqual([(r["taxid_a"], r["taxid_b"], r["reason"], r["same_species"]) for r in pairs],
                         [("4932", "27291", "congeners", "t")])
        self.assertEqual(manifest["inputs"]["species_pairs"]["same_species"], 1)
        self.assertIsNone(manifest["inputs"]["protal_sketch"])  # no --protal: null, as the package stage writes it
        if not HAS_SOURMASH:
            self.assertIsNone(manifest["inputs"]["prokaryote_screen"])
        self.assertIn(sp.TABLE, manifest["files"])
        self.assertIsNone(whole)
        if HAS_SOURMASH:
            flagged = [(r["accession"], r["locus"]) for r in copies if r["confidence"] == "low"]
            self.assertEqual(flagged, [("GC", "0at2759")])
            self.assertEqual(manifest["inputs"]["prokaryote_screen"]["counts"]["copies"], 1)
            self.assertEqual(manifest["counts"]["copy_confidence"], {"high": 74, "low": 1})
            self.assertIn(ps.TABLE, manifest["files"])


if __name__ == "__main__":
    unittest.main()
