#!/usr/bin/env python3
"""Tests of the species left out (eukore/dropped.py; since 2026-12-09, format 9; protal's benchmark evalv0.1): crossed
species (ncbi.crossed: crosses, fusants, hybrid cultivars, two names joined by "/") left out of every source of
genomes, of the rRNA records and of the organelle genes, a named hybrid species kept; isolate twins (an isolate-named
species whose copies are a named species' dropped; of isolates twinned only with each other the best genome kept),
decided in the checks across species after their searches.

    python3 -m unittest discover -s tests -t tests
"""

import gzip
import os
import random
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from eukore import dropped, genomes, ncbi as ncbi_mod, qc, same_species, sources  # noqa: E402
import fixtures as fx  # noqa: E402

HYBRID = 1080349  # the fixtures' "Saccharomyces cerevisiae x Saccharomyces paradoxus"


def seq_of(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def mutated(seq, rate, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT".replace(c, "")) if r.random() < rate else c for c in seq)


class CrossedTest(unittest.TestCase):
    def test_names(self):
        kinds = {
            "Bos indicus x Bos taurus": "cross",
            "(Agave angustifolia x Agave amaniensis) x Agave amaniensis": "cross",
            "Populus alba x Populus x berolinensis": "cross",
            "Saccharomyces cerevisiae/Schizosaccharomyces pombe fusant": "fusant",
            "Pleurotus ostreatus/Saccharomyces cerevisiae fusant": "fusant",
            "Rosa hybrid cultivar": "hybrid_name",
            "Malus hybrid rootstock": "hybrid_name",
            "x Vandachostylis hybrid cultivar": "hybrid_name",
            "Ambystoma 'unisexual hybrid complex'": "hybrid_name",
            "Leishmania cf. guyanensis/panamensis": "two_names",
            "Rhinolophus inops/arcuatus": "two_names",
        }
        for name, kind in kinds.items():
            self.assertEqual(ncbi_mod.crossed(name), kind, name)
        # named hybrid species, a nothogenus' species, an isolate's code with a "/", a species named hybridus: kept
        for name in ("Fragaria x ananassa", "Mentha x piperita", "Pyrus × bretschneideri", "x Triticosecale rimpaui",
                     "Fusarium sp. FIESC/28", "Saccharomyces cerevisiae", "Ophrys hybridus", "Agave sp. abc/def"):
            self.assertIsNone(ncbi_mod.crossed(name), name)

    def test_isolate_names(self):
        for name in ("Saccharomyces sp. M14", "Spongiidae sp. n. GHC0000124", "Chlorophyta gen. sp. X12",
                     "Candidatus Foo sp. 3", "Fusarium sp."):
            self.assertTrue(dropped.isolate_named(name), name)
            self.assertEqual(same_species.kind_of(name), "isolate", name)
        for name in ("Saccharomyces cerevisiae", "Leishmania cf. guyanensis", "Fragaria x ananassa"):
            self.assertFalse(dropped.isolate_named(name), name)


class SourcesTest(unittest.TestCase):
    """The crossed species left out of every source of genomes: NCBI's, the model species', EukProt's, TOGA2's, TSA's."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.tmp.name
        self.ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(d, "taxdump.tar.gz")))
        self.gb = sources.read_assemblies([fx.assembly_table(os.path.join(d, "genbank_fungi.txt"), fx.GENBANK)])
        self.rs = sources.read_assemblies([fx.assembly_table(os.path.join(d, "refseq_fungi.txt"), fx.REFSEQ)])

    def tearDown(self):
        self.tmp.cleanup()

    def test_is_crossed(self):
        self.assertEqual(self.ncbi.is_crossed(HYBRID), "cross")
        self.assertIsNone(self.ncbi.is_crossed(4932))
        self.assertIsNone(self.ncbi.is_crossed(559292))  # a strain: its species' name

    def test_every_source(self):
        self.assertNotIn(HYBRID, genomes.representatives(self.gb, self.ncbi))
        # EukProt's records of a cross (no assembly): left out (until 2026-12-09 taken: the cross had no NCBI genome)
        records = os.path.join(self.tmp.name, "na.fna.gz")
        with gzip.open(records, "wt") as fh:
            fh.write(f">{HYBRID}|S_cerevisiae_x_S_paradoxus|x-1at2759-S1\nACGT\n>6253|Ascaris_lumbricoides|w-1at2759-S1\n"
                     "ACGT\n")
        no_assembly = genomes.no_assembly_genomes(records, os.path.join(self.tmp.name, "na"), self.ncbi)
        model = [dict(species="Saccharomyces cerevisiae x Saccharomyces paradoxus", ncbi_taxid=str(HYBRID),
                      domain="Eukaryota", genbank="GCA_000000954.1", refseq="-", assembly_name="x",
                      level="Contig", genome_bases="12000000", rdna_unit="-", ftp="-")]
        jobs = genomes.jobs(self.ncbi, self.gb, self.rs, model, None, no_assembly)
        self.assertNotIn(HYBRID, {int(j["species_taxid"]) for j in jobs.values()})
        self.assertIn("EUK_6253", jobs)
        # TOGA2's and the TSA's
        toga2 = [dict(accession="TOGA2_x", species_taxid=str(HYBRID), genome="https://x/x.2bit", scaffold_n50="9",
                      organism="S. cerevisiae x S. paradoxus", annotation="-", assembly_source="DNA Zoo"),
                 dict(accession="TOGA2_y", species_taxid="5476", genome="https://x/y.2bit", scaffold_n50="9",
                      organism="Candida albicans", annotation="-", assembly_source="DNA Zoo")]
        got = genomes.toga2_jobs(self.ncbi, toga2, {})
        self.assertEqual(list(got), ["TOGA2_y"])
        tsa = [dict(accession="GAAA01", tax_id=str(HYBRID), scientific_name="x", base_count="20000000",
                    first_public="2020", set_fasta_ftp="ftp.x/GAAA01.fasta.gz", strain=""),
               dict(accession="GBBB01", tax_id="40410", scientific_name="Cryptococcus deneoformans",
                    base_count="20000000", first_public="2020", set_fasta_ftp="ftp.x/GBBB01.fasta.gz", strain="")]
        self.assertEqual(list(genomes.tsa_jobs(self.ncbi, tsa, {})), ["GBBB01"])
        # what each source held of it: the table's genome_sources
        crossed = dropped.crossed_species(self.ncbi, self.gb, toga2, tsa, no_assembly)
        self.assertEqual(crossed, {HYBRID: ["ncbi", "no_assembly", "toga2", "tsa"]})
        fates = genomes.fates(self.ncbi, self.gb, jobs)
        self.assertEqual(fates[HYBRID], "hybrid")

    def test_records_left_out(self):
        d = dropped.Dropped(self.ncbi, {HYBRID: ["ncbi"]})
        records = [("r1", "ACGT", dict(species_taxid=HYBRID)), ("r2", "ACGT", dict(species_taxid="4932")),
                   ("r3", "ACGT", dict(species_taxid=str(HYBRID))), ("r4", "ACGT", dict(species_taxid="-"))]
        kept = d.records(records, "rrna_records")
        self.assertEqual([n for n, _s, _r in kept], ["r2", "r4"])
        organelle = [("o1", "ACGT", dict(species_taxid=HYBRID)), ("o2", "ACGT", dict(species_taxid=27291))]
        self.assertEqual([n for n, _s, _r in d.records(organelle, "organelle_genes")], ["o2"])
        row = d.rows[HYBRID]
        self.assertEqual((row["reason"], row["genome_sources"], row["rrna_records"], row["organelle_genes"]),
                         ("cross", "ncbi", 2, 1))
        # a species dropped as a twin: its records left out too
        d.add_twins([dict(taxid=4932, name="x", reason=dropped.ISOLATE_TWIN, twin_taxid=27291, twin_name="y",
                          median_identity=99.6, loci_shared=100, note="-")])
        self.assertEqual(d.records(records, "rrna_records"), [records[3]])
        self.assertEqual(d.jobs({"A": dict(species_taxid=4932), "B": dict(species_taxid=27291)}),
                         {"B": dict(species_taxid=27291)})
        table = d.table()
        self.assertEqual([r["reason"] for r in table], ["cross", dropped.ISOLATE_TWIN])
        self.assertEqual(d.summary()["by_reason"], {"cross": 1, dropped.ISOLATE_TWIN: 1})


def identities(pairs):
    """{(a, b): (median identity, loci)} -> Identities.pairs()-like {(a, b): sorted identities}."""
    return {k: np.sort(np.full(n, m)) for k, (m, n) in pairs.items()}


class TwinsTest(unittest.TestCase):
    NAMES = {4932: "Saccharomyces cerevisiae", 100: "Saccharomyces sp. M14", 27291: "Saccharomyces paradoxus",
             201: "Blastocystis sp. subtype 1 A", 202: "Blastocystis sp. subtype 1 B",
             203: "Blastocystis sp. subtype 1 C", 300: "Ostreococcus sp. lone", 301: "Ostreococcus sp. few"}

    def twins(self, pairs, rank):
        # no loci listed: a pair's shared loci are those it has identities of
        return {r["taxid"]: r for r in dropped.twins(identities(pairs), {}, self.NAMES.get, rank.get)}

    def test_isolate_twinned_with_a_named_species(self):
        # M14: S. cerevisiae's twin at 99.6% over 100 loci, not merged by the same-species merge: dropped; two named
        # species twinned: both kept; an isolate twinned over too few loci: kept
        got = self.twins({(100, 4932): (99.6, 100), (4932, 27291): (99.0, 120), (300, 301): (99.9, 50)},
                         {sp: 0 for sp in self.NAMES})
        self.assertEqual(sorted(got), [100])
        self.assertEqual((got[100]["reason"], got[100]["twin_taxid"], got[100]["median_identity"],
                          got[100]["loci_shared"]), (dropped.ISOLATE_TWIN, 4932, 99.6, 100))

    def test_isolates_twinned_with_each_other(self):
        # 201 ~ 202 ~ 203 (201 and 203 not twins): 202 the best genome kept, 201 and 203 its twins dropped
        pairs = {(201, 202): (99.5, 100), (202, 203): (99.2, 100), (201, 203): (97.0, 100)}
        got = self.twins(pairs, {201: 2, 202: 1, 203: 3})
        self.assertEqual(sorted(got), [201, 203])
        self.assertEqual({r["twin_taxid"] for r in got.values()}, {202})
        self.assertEqual({r["reason"] for r in got.values()}, {dropped.ISOLATE_GROUP})
        # 201 the best: kept, 202 dropped, 203 (twin of 202 alone, dropped) kept: never a whole group
        got = self.twins(pairs, {201: 1, 202: 2, 203: 3})
        self.assertEqual(sorted(got), [202])

    def test_twinned_with_a_named_and_an_isolate(self):
        # 100 twins S. cerevisiae (dropped as its twin); 201 twins 100 alone: kept (its only twin is gone)
        got = self.twins({(100, 4932): (99.6, 100), (100, 201): (99.0, 100)}, {100: 1, 201: 2})
        self.assertEqual(sorted(got), [100])

    def test_dropped_in_the_checks(self):
        # qc.check's drop: after the searches the isolate's copies leave the checks: S. cerevisiae's copy no longer
        # has a near species (same_as -), the pairs are measured without it
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            vsearch = fx.vsearch(tmp)
            cds = seq_of(600, 9)
            copies = {("A", "1at2759"): cds, ("M", "1at2759"): mutated(cds, 0.004, 1),
                      ("P", "1at2759"): mutated(cds, 0.2, 2)}
            species = {"A": 4932, "M": 27291, "P": 5476}
            pairs = {}
            seen = []

            def drop(found):
                seen.append(sorted(found["identities"].pairs()))
                return {27291}
            got = qc.check(copies, species, ncbi, vsearch, pairs=pairs, drop=drop)
            kept = qc.check(copies, species, ncbi, vsearch, pairs={})
        self.assertEqual(seen, [[(4932, 27291)]])  # the drop saw the pairs as searched
        self.assertNotIn(("M", "1at2759"), got)
        self.assertEqual(pairs["dropped"], {27291})
        self.assertEqual(pairs["identities"].pairs(), {})
        self.assertNotIn(27291, pairs["loci"])
        self.assertNotEqual(kept[("A", "1at2759")]["same_as"], "-")  # without the drop: one species with M's
        self.assertEqual(got[("A", "1at2759")]["same_as"], "-")


if __name__ == "__main__":
    unittest.main()
