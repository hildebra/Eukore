#!/usr/bin/env python3
"""Tests of the rRNA part screen (eukore/screen.py): a record whose 28S is another family's (a mosaic) is flagged at
that part and rank; records whose parts agree with their lineages, and a matched record whose clade has no other
genome, are not; parts cut from regions; a type's longest copy the one searched. And (RrnaNamesTest, 2026-11-10)
rrna.py's name index and its titles of molecules that are not the nucleus'.

    python3 -m unittest discover -s tests -t tests
"""

import os
import random
import sys
import tempfile
import threading
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from eukore import ncbi as ncbi_mod, screen  # noqa: E402
import fixtures as fx  # noqa: E402


def mutate(seq, rate, rng):
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < rate else c for c in seq)


CMSEARCH = '''#!/bin/sh
# cmsearch --tblout's stand-in: the first sequence (its name the input's) scored best by the eukaryote model, the
# second by the bacterial one by 40 bits, the third by the bacterial one by 10 bits (under the margin: still
# eukaryote), the fourth by none
while [ "$#" -gt 0 ]; do [ "$1" = "--tblout" ] && out=$2; last=$1; shift; done
awk 'BEGIN{print "#target name accession query name accession mdl mdl from mdl to seq from seq to strand ..."}
     /^>/{n=substr($1,2); i++
          if (i==1) {print n " - SSU_rRNA_eukarya RF01960 hmm 1 1800 1 1800 + - 6 0.5 0 1500.0 0 ! -"
                     print n " - SSU_rRNA_bacteria RF00177 hmm 1 1500 1 1500 + - 6 0.5 0 900.0 0 ! -"}
          if (i==2) {print n " - SSU_rRNA_eukarya RF01960 hmm 1 1800 1 1500 + - 6 0.5 0 700.0 0 ! -"
                     print n " - SSU_rRNA_bacteria RF00177 hmm 1 1500 1 1500 + - 6 0.5 0 740.0 0 ! -"}
          if (i==3) {print n " - SSU_rRNA_eukarya RF01960 hmm 1 1800 1 1500 + - 6 0.5 0 700.0 0 ! -"
                     print n " - SSU_rRNA_bacteria RF00177 hmm 1 1500 1 1500 + - 6 0.5 0 710.0 0 ! -"}}' "$last" > "$out"
'''


class SsuModelTest(unittest.TestCase):
    def test_an_18s_told_from_a_bacterial_ssu(self):
        # since 2026-11-09 (regions.ssu_models): a bacterium's or an organelle's SSU is no nucleus' 18S
        from eukore import regions, rrna  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            cmsearch = fx.tool(tmp, "cmsearch", CMSEARCH)
            seqs = {"euk": "ACGT" * 10, "bac": "CCGT" * 10, "near": "GCGT" * 10, "none": "TCGT" * 10,
                    "twin": "ACGT" * 10}
            got = regions.ssu_models(seqs, os.path.join(tmp, "x.cm"), cmsearch)
            self.assertEqual(got, {"euk": "eukarya", "twin": "eukarya", "bac": "bacteria", "near": "eukarya",
                                   "none": "-"})
        row = dict(kind="18S", own_species="t", screen="-", ambiguous="0", gaps=0, ssu_model="bacteria")
        self.assertEqual(rrna.confidence(row), ("low", "ssu_prokaryote"))
        self.assertEqual(rrna.confidence(dict(row, ssu_model="eukarya")), ("high", "-"))
        self.assertEqual(rrna.confidence(dict(row, ssu_model="-", own_species="-")),
                         ("unverified", "own_species_undecided"))

    def test_an_assembly_one_genome_whatever_its_copy(self):
        # since 2026-11-09: ROD's operons of the assembly a record comes from (another version, RefSeq's copy) are
        # that genome's, no confirmation of it
        self.assertEqual(screen.genome_of("a", {"accession": "GCF_000146045.2"}),
                         screen.genome_of("b", {"accession": "GCA_000146045.1"}))
        self.assertNotEqual(screen.genome_of("a", {"accession": "GCA_000146045.2"}),
                            screen.genome_of("b", {"accession": "GCA_000146046.2"}))
        self.assertEqual(screen.genome_of("EUK_1", {"accession": "-"}), "EUK_1")


class ScreenTest(unittest.TestCase):
    def test_parts(self):
        seq = "A" * 4000
        got = screen.parts_of(seq, [("18S", 0, 1800), ("ITS1", 1800, 2000), ("5.8S", 2000, 2150),
                                    ("ITS2", 2150, 2400), ("28S", 2400, 4000)])
        self.assertEqual({k: len(v) for k, v in got.items()},
                         {"18S": 1800, "junction": 700, "28S 5'": 800, "28S 3'": 800})
        # an ITS2 in its 28S (since 2026-12-23): no 5' half of a 28S
        got = screen.parts_of(seq, [("18S", 0, 1800), ("ITS1", 1800, 2000), ("5.8S", 2000, 2150), ("28S", 2150, 4000)])
        self.assertEqual({k: len(v) for k, v in got.items()}, {"18S": 1800, "junction": 450, "28S 3'": 925})
        self.assertEqual(list(screen.parts_of("A" * 1000, None)), ["18S"])
        self.assertEqual(screen.parts_of("A" * 100, None), {})

    def mosaic_records(self, rng):
        """Genomes of three groups (two of one family), each its 18S and 28S, and last a S. cerevisiae genome whose
        28S is Candida's."""
        ssu = {"sacch": "".join(rng.choice("ACGT") for _ in range(1000)),
               "kluy": None, "cand": "".join(rng.choice("ACGT") for _ in range(1000))}
        ssu["kluy"] = mutate(ssu["sacch"], 0.03, rng)  # same family: 97%
        lsu = {"sacch": "".join(rng.choice("ACGT") for _ in range(1600)),
               "cand": "".join(rng.choice("ACGT") for _ in range(1600))}
        lsu["kluy"] = mutate(lsu["sacch"], 0.03, rng)
        regions = [("18S", 0, 1000), ("28S", 1000, 2600)]
        records = []
        taxa = {"sacch": [4932, 27291], "kluy": [28985], "cand": [5476]}
        for group, taxids in taxa.items():
            for i, taxid in enumerate(taxids * 2):
                s = mutate(ssu[group], 0.002, rng) + mutate(lsu[group], 0.002, rng)
                records.append((f"{group}{i}", s, dict(accession=f"G_{group}{i}", taxid=taxid,
                                                       species_taxid=taxid, regions_list=regions)))
        # a S. cerevisiae genome whose 28S is Candida's (another family's), its 18S its own
        records.append(("mosaic", mutate(ssu["sacch"], 0.002, rng) + mutate(lsu["cand"], 0.002, rng),
                        dict(accession="G_mosaic", taxid=4932, species_taxid=4932, regions_list=regions)))
        return records

    def test_the_parts_screened_at_once(self):
        # since 2026-11-17: until then one after another, each part's typing and search waiting for the part before
        # (the 2026-11-16 build: 3 h 31 m, one genome's 99% types typed four times in a row)
        together = threading.Barrier(len(screen.PARTS), timeout=60)
        typed = screen.representatives

        def representatives(*args, **kwargs):
            together.wait()  # every part's typing begun before any goes on: one after another, never
            return typed(*args, **kwargs)
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            records = self.mosaic_records(random.Random(7))
            alone = screen.screen(records, ncbi, fx.vsearch(tmp))
            with mock.patch.object(screen, "representatives", representatives):
                self.assertEqual(screen.screen(records, ncbi, fx.vsearch(tmp), 8), alone)
        self.assertEqual(alone[0], {"mosaic": "28S 5':family,28S 3':family"})  # a record's flags in PARTS' order

    def test_a_mosaic_flagged(self):
        rng = random.Random(7)
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            records = self.mosaic_records(rng)
            flags, counts = screen.screen(records, ncbi, fx.vsearch(tmp))
            self.assertEqual(flags.get("mosaic"), "28S 5':family,28S 3':family")
            self.assertEqual(set(flags), {"mosaic"})
            self.assertTrue(counts)
            # the mosaic genome holding 40 copies of its unit (a long-read assembly's rDNA array): its own copies
            # fill vsearch's 32 first hits unless searched once (screen.representatives); every copy flagged
            unit = records[-1][1]
            array = [(f"mosaic{i}", unit, dict(records[-1][2])) for i in range(40)]  # an array's identical copies
            flags, _counts = screen.screen(records[:-1] + array, ncbi, fx.vsearch(tmp))
            self.assertEqual(set(flags), {name for name, _s, _r in array})
            # the own-species check alike: the array's 18S (S. cerevisiae's) agree with its lineage, not undecided
            from eukore import rrna  # noqa: PLC0415
            rows = [(n, s, dict(r, source="genome", kind="rDNA")) for n, s, r in records[:-1] + array]
            own = rrna.own_species(rows, ncbi, fx.vsearch(tmp))
            self.assertEqual({own[n][0] for n, _s, _r in array}, {"t"})  # (verdict, cross) since 2026-11-09
            # reads labelled Eukaryota alone (2759), a yeast's and a Candida's: no kingdom of theirs to be another's
            # than (since 2026-12-23: each `18S:kingdom`, the fungi beside it another kingdom's)
            reads = [(f"EUK_{g}", records[i][1][:1000], dict(accession="-", taxid=2759, species_taxid=2759,
                                                             regions_list=[("18S", 0, 1000)]))
                     for g, i in (("sacch", 0), ("cand", len(records) - 2))]
            flags, _counts = screen.screen(records + reads, ncbi, fx.vsearch(tmp))
            self.assertEqual(set(flags), {"mosaic"})

    def test_published_reads_checked_against_the_genomes(self):
        # since 2026-11-10 EUKARYOME's and ROD's records get the own-species check too (until then none: a misnamed
        # read was high-quality but for the part screen's 99% copies), against the genomes' 18S alone
        from eukore import rrna  # noqa: PLC0415
        rng = random.Random(5)
        sacch = "".join(rng.choice("ACGT") for _ in range(1200))
        # another phylum's 18S, ~85% like Saccharomyces' (18S across eukaryotes): its family (Cryptococcaceae) one
        # genome; until 2026-11-10 (qc.verdict without `related`) a read of it named S. cerevisiae was t, its
        # label's family holding the 18S at 85% and the donor's no other genome at all
        crypto = mutate(sacch, 0.15, rng)
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            records = []
            for i, (taxid, base, rate) in enumerate([(4932, sacch, 0.002), (27291, sacch, 0.01), (28985, sacch, 0.03),
                                                     (40410, crypto, 0.002)]):
                records.append((f"G{i}_18S_1", mutate(base, rate, rng),
                                dict(kind="18S", source="genome", accession=f"GCA_00000{i}.1", taxid=taxid,
                                     species_taxid=taxid, regions_list=None)))

            def read(name, taxid, base, source="EUKARYOME", accession="-"):
                return (name, mutate(base, 0.003, rng), dict(kind="18S", source=source, accession=accession,
                                                             taxid=taxid, species_taxid=taxid, regions_list=None))
            # three reads named S. cerevisiae holding Cryptococcus' 18S (one source's labels: they vouch for none of
            # their own), one of its own 18S, and ROD's operon of a genome the build holds (that genome no witness)
            records += [read(f"EUK_bad{i}", 4932, crypto) for i in range(3)]
            records += [read("EUK_good", 4932, sacch), read("ROD_1", 28985, sacch, "ROD", "GCF_000002.2")]
            own = rrna.own_species(records, ncbi, fx.vsearch(tmp))
        self.assertEqual({own[f"EUK_bad{i}"] for i in range(3)}, {("f", 40410)})
        self.assertEqual(own["EUK_good"], ("t", None))
        self.assertEqual(own["ROD_1"], ("t", None))
        self.assertEqual(own["G0_18S_1"], ("t", None))  # the genomes' as before

    def test_a_types_longest_copy_searched(self):
        # until 2026-11-10 the type's first name: a copy cut at a contig's end (one type with the whole copies, the
        # identity over the shorter) was searched in their place
        rng = random.Random(11)
        whole = "".join(rng.choice("ACGT") for _ in range(1200))
        other = "".join(rng.choice("ACGT") for _ in range(1200))
        seqs = {"a_cut": whole[:500], "b_whole": whole, "c_whole": mutate(whole, 0.002, rng), "d_other": other,
                "e_cut": other[300:], "z_alone": whole[:500]}
        owner = dict.fromkeys(seqs, "g1") | {"z_alone": "g2"}
        self.assertEqual(len(seqs["c_whole"]), len(whole))
        self.assertEqual(screen.representatives(seqs, owner),
                         {"b_whole": ["a_cut", "b_whole", "c_whole"],  # of the two longest the first by name
                          "d_other": ["d_other", "e_cut"], "z_alone": ["z_alone"]})
        # copies of one length: the first by name, as before
        self.assertEqual(screen.representatives({"b": whole, "a": whole, "c": other}, dict.fromkeys("abc", "g1")),
                         {"a": ["a", "b"], "c": ["c"]})

    def test_a_protist_without_a_phylum_is_tested_deeper(self):
        # NCBI names its class but no phylum: its clade at class is (kingdom, class), not None
        lineage = ["Eukaryota", None, "Someclass", "Someorder", None]
        self.assertEqual(screen.clade(lineage, 2), ("Eukaryota", "Someclass"))
        self.assertIsNone(screen.clade(lineage, 1))
        self.assertEqual(screen.agrees_to(lineage, ["Eukaryota", None, "Someclass", "Other", None]), 2)


class RrnaNamesTest(unittest.TestCase):
    """rrna.py's names and titles (2026-11-10; its other tests: test_build.py, test_core.py, test_resume.py)."""

    def test_a_name_a_genus_and_its_subgenus_share(self):
        # until 2026-11-10 rrna.name_index dropped every name two taxa share: NCBI names a genus and its nominate
        # subgenus alike (Aedes, Culex, Anopheles), and EUKARYOME's records of such a genus had no label
        from unittest import mock  # noqa: PLC0415
        from eukore import rrna  # noqa: PLC0415
        more = [(9900001, 33208, "genus", "Aedes"), (9900002, 9900001, "subgenus", "Aedes"),
                (9900003, 9900002, "series", "Aedes"),  # three of one line (Anopheles: genus, subgenus, series)
                (9900004, 9900003, "species", "Aedes aegypti"),
                (9900005, 4751, "genus", "Morus"), (9900006, 33208, "genus", "Morus"),  # homonyms of two kingdoms
                # a genus and its subgenus, and another kingdom's genus of the name (Drosophila the fly, the fungus)
                (9900007, 33208, "genus", "Drosophila"), (9900008, 9900007, "subgenus", "Drosophila"),
                (9900009, 4751, "genus", "Drosophila"),
                (9900010, 951, "subgenus", "Mysteriella"), (9900011, 4930, "species", "Saccharomyces novus")]
        synonyms = [(9900010, "Mysterium", "synonym"),  # a synonym the genus above holds as its name
                    (9900011, "Kluyveromyces lactis", "synonym")]  # one another genus' species holds
        self.assertFalse({t for t, *_x in more} & {t for t, *_x in fx.NODES})
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(fx, "NODES", fx.NODES + more), \
                mock.patch.object(fx, "SYNONYMS", fx.SYNONYMS + synonyms):
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
        index = rrna.name_index(ncbi)
        self.assertEqual((index["aedes"], index["mysterium"]), (9900001, 951))
        self.assertEqual(rrna.eukaryome_taxid("k__Metazoa;g__Aedes;s__unclassified", index, ncbi),
                         (9900001, "eukaryome_genus"))
        self.assertEqual(rrna.eukaryome_taxid("k__Metazoa;g__Aedes;s__aegypti", index, ncbi),
                         (9900004, "eukaryome_name"))
        # unrelated taxa of one name: not in the index, as before, but its homonyms (since 2026-11-10)
        for name in ("morus", "drosophila", "kluyveromyces lactis"):
            self.assertNotIn(name, index)
        self.assertEqual(index.homonyms["drosophila"], [9900007, 9900008, 9900009])  # the fly's subgenus too
        # C12's rest (since 2026-11-10): the homonym whose lineage holds a name of the label's own; until then none
        self.assertEqual(rrna.eukaryome_taxid("k__Metazoa;g__Drosophila;s__unclassified", index, ncbi),
                         (9900007, "eukaryome_genus"))
        self.assertEqual(rrna.eukaryome_taxid("k__Fungi;g__Drosophila;s__unclassified", index, ncbi),
                         (9900009, "eukaryome_genus"))
        # EUKARYOME's own homonym mark, g__Name(Kingdom): its bracket a name of the lineage; a label naming no rank
        # NCBI holds (EUKARYOME's mitochondrion set, all unclassified) gets none
        self.assertEqual(rrna.eukaryome_taxid("k__Metazoa;g__Drosophila(Metazoa);s__unclassified", index, ncbi),
                         (9900007, "eukaryome_genus"))
        self.assertEqual(rrna.eukaryome_taxid("k___mitochondrion;p__unclassified;f__unclassified;"
                                              "g__Drosophila(Metazoa);s__unclassified", index, ncbi), (None, None))
        # a bracketed genus NCBI holds once, in another lineage (Amphisiella the thraustochytrid, NCBI's the ciliate):
        # none; the same genus unbracketed, NCBI's one taxon of the name, as before
        self.assertEqual(rrna.eukaryome_taxid("k__Metazoa;g__Saccharomyces(Metazoa);s__unclassified", index, ncbi),
                         (None, None))
        self.assertEqual(rrna.eukaryome_taxid("k__Fungi;g__Saccharomyces(Fungi);s__unclassified", index, ncbi),
                         (4930, "eukaryome_genus"))
        self.assertEqual(rrna.eukaryome_taxid("k__Viridiplantae;g__Morus;s__alba", index, ncbi), (None, None))
        self.assertEqual(rrna.eukaryome_taxid("k__Metazoa;g__Morus;s__unclassified", index, ncbi),
                         (9900006, "eukaryome_genus"))
        # a name of one taxon as it was
        self.assertEqual((index["saccharomyces"], index["candida sphaerica"], index["mysteriella"]),
                         (4930, 28985, 9900010))

    def test_the_organelles_other_titles_are_not_the_nucleus(self):
        # until 2026-11-10 a kinetoplast, a chromatophore, a cyanelle and DDBJ's "mitochondrial DNA" were read as the
        # nucleus' (rrna.extract_genome's title test), their SSU an 18S
        from eukore import rrna  # noqa: PLC0415
        organelle = ["CP000001.1 Trypanosoma brucei kinetoplast, complete sequence",
                     "M94286.1 Trypanosoma brucei maxicircle DNA", "X1 Crithidia fasciculata kinetoplast minicircle",
                     "CP000815.1 Paulinella chromatophora chromatophore, complete genome",
                     "U30821.1 Cyanophora paradoxa cyanelle, complete genome",
                     "AB000001.1 Oryza sativa mitochondrial DNA, complete genome",
                     "AP025530.1 Galdieria partita NBRC 102759 mitochondrial DNA, isolate: haploid clone N1",
                     "LC000001.1 Mus musculus mitochondrial DNA", "Z1 Candida albicans mitochondrial genome",
                     "BK010421.1 Arabidopsis thaliana mitochondrion, complete genome",
                     "CP000881.1 Guillardia theta nucleomorph chromosome 1"]
        nuclear = ["CP002684.1 Arabidopsis thaliana chromosome 1 sequence",
                   "CM000001.1 Paulinella chromatophora chromosome 3, whole genome shotgun sequence",
                   "AB000002.1 Homo sapiens gene for mitochondrial ribosomal protein L3, complete cds",
                   "AB000003.1 Mus musculus mitochondrial DNA polymerase gamma gene",
                   "JA1 Candidatus Kinetoplastibacterium crithidii chromosome",
                   "scaffold_12 Kinetoplastida sp. scaffold 12"]
        self.assertEqual([t for t in organelle if not rrna.NOT_NUCLEAR.search(t)], [])
        self.assertEqual([t for t in nuclear if rrna.NOT_NUCLEAR.search(t)], [])
        # since 2026-11-10 one reading of the word (organelle_of, organelle.py's and metadata.py's): a kinetoplast a
        # mitochondrion, not (as a pattern widened before would have) a plastid; and ORGANELLE_TITLE widened by the
        # other organelles' words: a maxicircle, a chromatophore are organelle molecules (until then nuclear ones);
        # since 2026-12-23 "mitochondrial DNA" too (until then neither the nucleus' nor an organelle's)
        self.assertEqual([rrna.organelle_of(t) for t in organelle + nuclear],
                         ["mitochondrion"] * 3 + ["plastid"] * 2 + ["mitochondrion"] * 5 + [None] * 7)
        self.assertEqual(rrna.organelle_of("X Toxoplasma gondii apicoplast, complete genome"), "plastid")
        self.assertEqual(rrna.organelle_of("CM046929 Leishmania amazonensis strain PH8 kinetoplast maxicircle, "
                                           "complete sequence, whole genome shotgun sequence"), "mitochondrion")
        self.assertEqual([w for w in rrna.ORGANELLE_WORDS if not rrna.ORGANELLE_TITLE.search(f"X {w} DNA")], [])


if __name__ == "__main__":
    unittest.main()
