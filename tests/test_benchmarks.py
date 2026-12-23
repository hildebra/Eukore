#!/usr/bin/env python3
"""Tests of the benchmarks (eukore/benchmarks.py, since 2026-11-06): a copy translated by its genetic code and its
5-mers against OrthoDB's protein; the resolution table's ranks and shares; each species' best 18S; and a package
written with its benchmarks (the build's way: before its manifest), then measured again from its files alone.

    python3 -m unittest discover -s tests -t tests
"""

import gzip
import importlib.util
import json
import os
import shutil
import sys
import tarfile
import tempfile
import time
import types
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "benchmarks"))  # the benchmarks (since 2026-11-12)
from eukore import benchmarks, genomes, ncbi as ncbi_mod, odb as odb_mod, package, sources  # noqa: E402
from eukore_bench import resource  # noqa: E402
import fixtures as fx  # noqa: E402

YEAST = "GCA_000146045.2"
PARADOXUS = "GCA_000000013.1"


class HelpersTest(unittest.TestCase):
    def test_translation_and_kmers(self):
        p = fx.PROTEINS["1at2759"]
        self.assertEqual(benchmarks.translate(fx.cds_of(p)), p + "*")
        self.assertEqual(benchmarks.translate("TAATAGTGA", 6), "QQ*")  # the ciliates' code
        self.assertEqual(benchmarks.translate("ATGNNNTGG"), "MXW")
        self.assertEqual(benchmarks.kmers("MKVLA*"), {"MKVLA"})
        self.assertEqual(benchmarks.kmers("MKVLAXPPQRS"), {"MKVLA", "PPQRS"})
        a, b = benchmarks.kmers(p), benchmarks.kmers(p[:60])
        self.assertEqual((benchmarks.shared(b, a), round(benchmarks.shared(a, b), 2)), (1.0, 0.48))  # 56 of 116

    def test_resolution_rows(self):
        rows = benchmarks.resolution_rows({"m": [(100.0, 5), (98.0, 5), (90.0, 2), (None, None)]})
        got = {r["shared_rank"]: r for r in rows}
        self.assertEqual(set(got), {"genus", "class", "all", "unmatched"})
        self.assertEqual((got["genus"]["copies"], got["genus"]["under_99"], got["genus"]["under_97"]), (2, 1, 0))
        self.assertEqual((got["all"]["copies"], got["all"]["under_99"], got["all"]["under_97"]), (4, 3, 2))
        self.assertEqual(got["unmatched"]["median"], "-")

    def test_best_ssu(self):
        rows = [dict(record="a", kind="rDNA", species_taxid="1", regions="18S:0-1800,ITS1:1800-2000", length="6000",
                     confidence="medium", source="genome"),
                dict(record="b", kind="18S", species_taxid="1", regions="-", length="1750", confidence="high",
                     source="EUKARYOME"),
                dict(record="c", kind="18S", species_taxid="2", regions="-", length="600", confidence="high",
                     source="genome"),  # too short
                dict(record="d", kind="rDNA", species_taxid="3", regions="18S:100-1900", length="9000",
                     confidence="high", source="genome")]
        self.assertEqual(benchmarks.best_ssu(rows), {"b": (1, 0, 1750), "d": (3, 100, 1900)})
        # a EUKARYOME read labelled by its genus alone is no species' (its genus' taxid its species_taxid)
        genus = dict(rows[1], record="g", species_taxid="4930", label_from="eukaryome_genus")
        self.assertNotIn("g", benchmarks.best_ssu(rows + [genus]))

    def test_a_dropped_genomes_calls_are_not_missed(self):
        # since 2026-12-23: the package holds no copy of a poor, partial or contaminated genome, so that UniProt's
        # protein of its species is no missed marker, and its run's copies are no copies of the package
        protein = fx.PROTEINS["1at2759"]
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            os.makedirs(os.path.join(tmp, "markers", "proteins"))
            with gzip.open(os.path.join(tmp, "refseq_db.faa.gz"), "wt") as fh:
                fh.writelines(f">MK1_{sp}_P{sp}\n{protein}\n" for sp in (4932, 5476, 27291))
            with gzip.open(os.path.join(tmp, "markers", "proteins", "MK1.faa.gz"), "wt") as fh:
                fh.write(f">A\n{protein}\n")
            work, tables = os.path.join(tmp, "work"), {
                "genomes.tsv": "accession\tspecies_taxid\trepresentative\ttier\n"
                               "A\t4932\tt\tgenome\nB\t5476\tt\tdraft\nC\t27291\tt\tpoor\n",
                "markers/loci.tsv": "locus\nMK1\n", "markers/copies.tsv": "accession\tlocus\tstatus\nA\tMK1\tSingle\n"}
            for acc in "ABC":
                tables[os.path.relpath(os.path.join(genomes.done_dir(work, acc), "annotation.tsv"), tmp)] = "locus\nx\n"
            for name, text in tables.items():
                os.makedirs(os.path.dirname(os.path.join(tmp, name)), exist_ok=True)
                with open(os.path.join(tmp, name), "w") as fh:
                    fh.write(text)
            self.assertEqual([(r["accession"], r["verdict"]) for r in benchmarks.marker_rows(tmp, ncbi, tmp)],
                             [("A", "concordant"), ("B", "missed")])
            held = {r["accession"]: r for r in package.read_table(tmp, "genomes.tsv")}
            self.assertEqual([r["accession"] for r in benchmarks.annotation_rows(work, held, {}, {})], ["A", "B"])

    def test_other_markers_searched_at_once(self):
        # since 2026-12-09 the markers beyond the BUSCOs are one check's: each its nearest other species as its own
        # check found, each search kept under the name it had; a marker whose record names another species' record
        # (lactis' COX1 named as cerevisiae's operon) checked apart
        import random  # noqa: PLC0415
        from eukore import qc  # noqa: PLC0415
        rng = random.Random(5)
        operon, cox1 = ("".join(rng.choice("ACGT") for _ in range(n)) for n in (3500, 600))

        def mutated(seq, step):  # every step-th base changed
            return "".join(("C" if b == "A" else "A") if i % step == step // 2 else b for i, b in enumerate(seq))
        regions = "18S:0-1800,ITS1:1800-2000,5.8S:2000-2160,ITS2:2160-2400,28S:2400-3500"
        records = [("r1", "rDNA", 4932, regions, operon), ("r2", "rDNA", 27291, regions, mutated(operon, 200)),
                   ("r3", "rDNA", 28985, regions, mutated(operon, 12)),
                   ("r4", "18S", 5476, "-", mutated(operon, 15)[:1800]),
                   ("r5", "rDNA", 4751, regions, operon)]  # labelled Fungi: no species' record (until 2026-12-23 one
        #                                                    of the ITS and the 28S D1-D2, the yeast's nearest species)
        genes = [("m1", "COX1", 4932, cox1), ("m2", "COX1", 27291, mutated(cox1, 100)), ("r1", "COX1", 28985,
                 mutated(cox1, 10)), ("p1", "rbcL", 4932, cox1)]  # one species' rbcL: not measured
        with tempfile.TemporaryDirectory() as tmp:
            for sub in ("rrna", "organelle"):
                os.makedirs(os.path.join(tmp, sub))
            with open(os.path.join(tmp, "rrna", "records.tsv"), "w") as fh:
                fh.write("record\tkind\tspecies_taxid\tregions\tlength\tconfidence\tsource\tlabel_from\n")
                fh.writelines(f"{r}\t{k}\t{sp}\t{reg}\t{len(s)}\thigh\tgenome\t"
                              f"{'eukaryome_upward' if sp == 4751 else 'assembly'}\n" for r, k, sp, reg, s in records)
            with gzip.open(os.path.join(tmp, "rrna", "records.fna.gz"), "wt") as fh:
                fh.writelines(f">{r}\n{s}\n" for r, _k, _sp, _reg, s in records)
            with open(os.path.join(tmp, "organelle", "genes.tsv"), "w") as fh:
                fh.write("record\tgene\tspecies_taxid\tlength\tpartial\n")
                fh.writelines(f"{r}\t{g}\t{sp}\t{len(s)}\tf\n" for r, g, sp, s in genes)
            with gzip.open(os.path.join(tmp, "organelle", "cds.fna.gz"), "wt") as fh:
                fh.writelines(f">{r}\n{s}\n" for r, _g, _sp, s in genes)
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            vsearch, groups = fx.vsearch(tmp), {4932: "Fungi"}
            said = []
            got = benchmarks.other_markers(tmp, ncbi, vsearch, 1, searches=dict(folder=os.path.join(tmp, "at_once"),
                                                                                prune=False), log=said.append,
                                           groups=groups)
            self.assertEqual(list(got), ["18S", "ITS", "28S D1-D2", "COX1"])
            self.assertEqual((len(got["18S"]), got["18S"][0][0], got["18S"][0][2]), (4, 99.5, "Fungi"))
            self.assertEqual([(len(got[m]), got[m][0][:2]) for m in ("ITS", "28S D1-D2")],
                             [(3, (99.5, 5)), (3, (99.6, 5))])  # S. cerevisiae's nearest S. paradoxus
            self.assertEqual([t.split(":")[1] for t in said if "resolution:" in t],
                             [" 18S resolution", " 18S resolution", " ITS resolution", " 28S D1-D2 resolution",
                              " COX1 resolution"])  # the 18S' read and searched; each marker's line
            for m, (species_of, seqs) in benchmarks.marker_sequences(tmp).items():
                checks = qc.check(seqs, species_of, ncbi, vsearch, 1, searches=dict(folder=os.path.join(tmp, "apart"),
                                                                                   prune=False))
                self.assertEqual(got[m], [(c["nearest_id"], c["nearest_depth"], groups.get(species_of[n], "-"))
                                          for (n, _m), c in checks.items()])
            self.assertEqual(sorted(os.listdir(os.path.join(tmp, "at_once"))),
                             sorted(os.listdir(os.path.join(tmp, "apart"))))

    def test_reads_simulated_and_their_hits(self):
        # genome reads from anywhere, each within its contig (bisect over the contigs' ends), in random order: the
        # first `depth` a sample of the whole genome, not of its first contigs
        import random  # noqa: PLC0415
        from eukore_bench import reads  # noqa: PLC0415
        rng = random.Random(3)
        with tempfile.TemporaryDirectory() as tmp:
            genome = os.path.join(tmp, "g.fna")
            contigs = {f"c{i}": "".join(rng.choice("ACGT") for _ in range(2000)) for i in range(5)}
            with open(genome, "w") as fh:
                fh.writelines(f">{n}\n{s[:1000]}\n{s[1000:]}\n" for n, s in contigs.items())
            from unittest import mock  # noqa: PLC0415
            with mock.patch.object(reads, "ERROR", 0):  # exact reads: each found in its contig
                _m, anywhere = reads.simulate(genome, [], random.Random(1), 400)
            self.assertGreater(len(anywhere), 350)
            of = [[n for n, s in contigs.items() if r in s or reads.revcomp(r) in s] for r in anywhere]
            self.assertTrue(all(len(n) == 1 for n in of))  # each read within one contig
            self.assertGreaterEqual(len({n[0] for n in of[:40]}), 4)  # the first reads from across the genome
            # a read's hits together (minimap2's --split-prefix merges an index's parts): one group a read
            paf = os.path.join(tmp, "h.paf")
            with open(paf, "w") as fh:
                for read, target in (("r1", "t1"), ("r1", "t2"), ("r2", "t1")):
                    fh.write(f"{read}\t150\t0\t150\t+\t{target}\t1000\t0\t150\t148\t150\t60\n")
            self.assertEqual([(r, len(h)) for r, h in reads.paf_groups(paf)], [("r1", 2), ("r2", 1)])

    def test_place_of(self):
        call = dict(contig="c1", start="101", end="200")
        self.assertEqual(benchmarks.place_of(call, dict(contig="c1", start="101", end="200")), ("same", "1.000"))
        self.assertEqual(benchmarks.place_of(call, dict(contig="c1", start="151", end="250")), ("same", "0.333"))
        self.assertEqual(benchmarks.place_of(call, dict(contig="c2", start="101", end="200")), ("elsewhere", "0.000"))
        self.assertEqual(benchmarks.place_of(call, dict(contig="c1", start="201", end="300")), ("elsewhere", "0.000"))
        self.assertEqual(benchmarks.place_of(call, dict(contig="c1", start="-", end="-")), ("-", "-"))  # older file

    def test_queries_leave_out_own_species(self):
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            odb = odb_mod.Odb(fx.odb_world(tmp), fx.LOCI)
            own = odb_mod.own_taxids(odb, ncbi)
            self.assertEqual(own[4932], [4932])
            lineage = list(ncbi.ancestors(4932))
            every = odb.queries(lineage, odb_mod.species_lineages(odb, ncbi))
            held = odb.queries(lineage, odb_mod.species_lineages(odb, ncbi), leave_out=own[4932])
            self.assertTrue(any("_4932_" in q for q in every))
            self.assertFalse(any("_4932_" in q for q in held))
            self.assertEqual(len(every) - len(held), len(fx.LOCI))  # one protein of each locus left out


class PackageTest(unittest.TestCase):
    def test_a_package_measured(self):
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            root = fx.odb_world(tmp)
            odb = odb_mod.Odb(root, fx.LOCI)
            seq, gff, _spans = fx.genome()
            genomes_dir = os.path.join(tmp, "out", "genomes")
            os.makedirs(genomes_dir)
            for acc in (YEAST, PARADOXUS):  # S. paradoxus' genome = the yeast's: their copies identical
                with gzip.open(genomes.genome_file(genomes_dir, acc), "wt") as fh:
                    fh.write(f">c1\n{seq}\n")
            work = os.path.join(tmp, "work")
            vsearch = fx.vsearch(tmp)
            settings = dict(work=work, genomes=genomes_dir, miniprot=fx.miniprot(tmp, gff),
                            hmmsearch=fx.hmmsearch(tmp), threads=1, staged_only=True, odb=root, loci=fx.LOCI,
                            hmm_db=odb.hmm_db(os.path.join(tmp, "loci.hmm")),
                            odb_lineages=odb_mod.species_lineages(odb, ncbi), odb_own=odb_mod.own_taxids(odb, ncbi),
                            tiara=None, rrna=None)
            gb = sources.read_assemblies([fx.assembly_table(os.path.join(tmp, "genbank_fungi.txt"), fx.GENBANK)])
            jobs = {a: j for a, j in genomes.jobs(ncbi, gb).items() if a in (YEAST, PARADOXUS)}
            for acc in jobs:
                self.assertIsNone(genomes.run((jobs[acc], settings))[2])
            collected = package.collect(ncbi, jobs, gb, work, vsearch, 1)
            nearest = {(r["accession"], r["locus"]): (r["nearest_id"], r["nearest_depth"])
                       for r in collected["copy_rows"]}
            loci = [dict(locus=l, name="-", cutoff=odb.cutoff[l], hmm_length=odb.length[l]) for l in odb.loci]

            def measure(part):
                return benchmarks.run(part, ncbi, root, vsearch, 1, work, nearest, [("a step", 2.0)], log=lambda t: 0)

            def extra(part):  # a file written before the benchmarks
                with open(os.path.join(part, "extra.txt"), "w") as fh:
                    fh.write("a")

            def described(part, rows):  # the metadata's stand-in, beside the benchmarks (since 2026-12-09)
                time.sleep(0.2)  # the early MD5s taken by now
                with open(os.path.join(part, "described.txt"), "w") as fh:
                    fh.write("described\n")
                with open(os.path.join(part, "extra.txt"), "w") as fh:  # a file changed after its early MD5
                    fh.write("bb")
                return {"genomes": len(rows)}
            out = package.write(os.path.join(tmp, "out", "Eukore_2026.11"), "2026.11", ncbi, collected, loci,
                                before_manifest=measure, metadata=described, writers=[extra])
            self.assertIsNone(package.check(out, deep=True))  # every file's MD5 its manifest's
            with open(os.path.join(out, "manifest.json")) as fh:
                manifest = json.load(fh)
            self.assertEqual(set(manifest["files"]) | {"manifest.json"},
                             {os.path.relpath(os.path.join(d, n), out).replace(os.sep, "/")
                              for d, _s, names in os.walk(out) for n in names})
            self.assertEqual((manifest["files"]["extra.txt"][0], manifest["counts"]["metadata"]),
                             (2, {"genomes": len(collected["genomes"])}))
            self.assertIn("benchmarks/completeness.tsv", manifest["files"])
            self.assertEqual(manifest["benchmarks"]["completeness"]["median"], 0.667)
            folder = os.path.join(out, "benchmarks")

            def table(name):
                return fx.read_tsv(os.path.join(folder, name))
            # each genome: 1at2759 Duplicated, 2at2759 Single, 3at2759 Missing
            c = {r["accession"]: r for r in table("completeness.tsv")}
            self.assertEqual((c[YEAST]["single"], c[YEAST]["duplicated"], c[YEAST]["missing"], c[YEAST]["complete"],
                              c[YEAST]["supergroup"]), ("1", "1", "1", "0.667", "Fungi"))
            # the yeast is in BUSCO's dataset (its proteins the fixtures' genes), S. paradoxus is not
            o = {r["locus"]: r for r in table("orthodb.tsv")}
            self.assertEqual({r["accession"] for r in table("orthodb.tsv")}, {YEAST})
            self.assertEqual((o["1at2759"]["verdict"], o["1at2759"]["recall"], o["1at2759"]["guided"]),
                             ("concordant", "1.000", "t"))
            self.assertEqual((o["3at2759"]["status"], o["3at2759"]["verdict"]), ("Missing", "missed"))
            # its held-out calls, queried without the yeast's own proteins: the next species' (6253) find the genes
            self.assertTrue(os.path.isfile(os.path.join(genomes.done_dir(work, YEAST), genomes.HELD_OUT)))
            self.assertFalse(os.path.isfile(os.path.join(genomes.done_dir(work, PARADOXUS), genomes.HELD_OUT)))
            self.assertEqual((o["1at2759"]["held_out_verdict"], o["1at2759"]["held_out_query"].split("_")[1],
                              o["3at2759"]["held_out_verdict"]), ("concordant", "6253", "missed"))
            self.assertEqual(manifest["benchmarks"]["orthodb"]["held_out"]["verdicts"],
                             {"concordant": 2, "missed": 1})
            # on the package call's gene, with its span
            self.assertEqual((o["1at2759"]["held_out_place"], o["1at2759"]["held_out_span"],
                              o["1at2759"]["held_out_rescued"], o["3at2759"]["held_out_place"]),
                             ("same", "1.000", "f", "-"))
            self.assertEqual(manifest["benchmarks"]["orthodb"]["held_out"]["place"],
                             {"both_called": 2, "same_gene": 1.0, "median_span": 1.0, "span_at_least_90": 1.0,
                              "rescued": 0})
            # identical copies in two species of one genus: nothing told apart at 99%
            r = {(x["marker"], x["shared_rank"]): x for x in table("resolution.tsv")}
            self.assertEqual((r[(benchmarks.ALL_BUSCOS, "genus")]["copies"], r[(benchmarks.ALL_BUSCOS, "all")]
                              ["under_99"], r[("1at2759", "genus")]["median"]), ("4", "0", "100.00"))
            self.assertEqual(len(table("runtime.tsv")), 2)
            self.assertEqual([s["step"] for s in table("stages.tsv")], ["a step", "benchmarks"])
            self.assertEqual({(x["supergroup"], x["reference"]) for x in table("labels.tsv")} >= {("all", "PR2")}, True)
            # measured again from the package's files alone (its taxonomy/, vsearch run here): the same figures
            again = os.path.join(tmp, "again")
            summary = benchmarks.run(out, ncbi_mod.Ncbi(os.path.join(out, "taxonomy")), root, vsearch, 1, work,
                                     out=again, log=lambda t: 0)
            self.assertEqual(summary["resolution"], manifest["benchmarks"]["resolution"])
            self.assertEqual(summary["orthodb"], manifest["benchmarks"]["orthodb"])
            self.assertFalse(os.path.isfile(os.path.join(again, "stages.tsv")))
            # the yeast's genome a dropped one (since 2026-12-23): its BUSCOs are not missed, it is not compared
            poor = shutil.copytree(out, os.path.join(tmp, "poor"))
            rows = package.read_table(poor, "genomes.tsv")
            with open(os.path.join(poor, "genomes.tsv"), "w") as fh:
                fh.write("\t".join(rows[0]) + "\n")
                fh.writelines("\t".join(dict(r, tier="poor" if r["accession"] == YEAST else r["tier"]).values()) + "\n"
                              for r in rows)
            summary = benchmarks.run(poor, ncbi, root, None, 1, work, log=lambda t: 0)
            self.assertEqual((summary["orthodb"]["species"], summary["orthodb"]["pairs"],
                              fx.read_tsv(os.path.join(poor, "benchmarks", "orthodb.tsv"))), (0, 0, []))
            # since 2026-11-10: what the package holds per supergroup, the summary as Markdown (named by the package,
            # not by its unfinished folder), the copies whose nearest other species is a congener
            comp = {r["supergroup"]: r for r in table("composition.tsv")}
            self.assertEqual((comp["all"]["species"], comp["all"]["with_genome"], comp["Fungi"]["species"]),
                             ("2", "2", "2"))
            self.assertEqual(manifest["benchmarks"]["composition"]["with_genome"], 2)
            self.assertEqual(manifest["benchmarks"]["resolution"][benchmarks.ALL_BUSCOS]["congeners"]["copies"], 4)
            self.assertIn("benchmarks/summary.md", manifest["files"])
            with open(os.path.join(folder, "summary.md")) as fh:
                md = fh.read()
            self.assertIn("| package | Eukore_2026.11, 2 species' genomes", md)
            self.assertIn("| Fungi | 2 | 2 | 0 |", md)
            # since 2026-11-12: the build writes no comparison, read benchmark or figure
            self.assertFalse(os.path.isdir(os.path.join(folder, "figures")))
            self.assertNotIn("reads", manifest["benchmarks"].get("left_out", {}))
            # the benchmarks on the finished package (benchmarks/eukore_bench): another reference of two species,
            # the yeast and Kluyveromyces lactis
            from eukore_bench import compare, prep  # noqa: PLC0415
            bench = os.path.join(tmp, "bench")
            os.makedirs(os.path.join(bench, "compare"))
            os.makedirs(os.path.join(bench, "downloads"))  # NCBI's whole taxonomy (prep.py's taxdump step)
            fx.taxdump(os.path.join(bench, "downloads", "taxdump.tar.gz"))
            fasta, taxa = os.path.join(bench, "compare", "Other.fna.gz"), os.path.join(bench, "compare", "Other.tsv")
            with gzip.open(fasta, "wt") as fh:
                fh.write(">r1\n" + "ACGT" * 50 + "\n>r2\n" + "AACC" * 50 + "\n")
            with open(taxa, "w") as fh:
                fh.write("r1\t4932\nr2\t28985\n")
            with open(os.path.join(bench, "compare", prep.REFERENCES), "w") as fh:
                fh.write(f"name\tfasta\ttable\nOther\t{fasta}\t{taxa}\n")
            self.assertEqual(prep.read_references(bench), [("Other", fasta, taxa)])
            # the read benchmark's test genomes linked from the build's genomes folder, none downloaded
            with mock.patch.object(prep, "fetch", side_effect=AssertionError("downloaded")):
                tests = prep.test_genomes(bench, out, genomes_dir, per_group=2, log=lambda t: None)
            self.assertTrue(tests)
            self.assertTrue(all(os.path.islink(genomes.genome_file(os.path.join(bench, "read_genomes"), a))
                                for a in tests))
            results = os.path.join(tmp, "results")
            with mock.patch.object(compare.shutil, "which", return_value=None):  # no minimap2: no read benchmark
                got = compare.run(out, bench, results, 1, log=lambda t: None)
            self.assertIsNone(package.check(out, deep=True))  # the package untouched
            over = {(r["database"], r["supergroup"]): r for r in fx.read_tsv(os.path.join(results, "overlap.tsv"))}
            self.assertEqual((over[("Other", "all")]["species"], over[("Other", "all")]["both"]), ("2", "1"))
            self.assertIn((benchmarks.ODB_NAME, "all"), over)  # the build's rows kept
            self.assertEqual((got["breadth"]["compared_name"], got["breadth"]["both"]), ("Other", 1))
            self.assertEqual(got["left_out"]["reads"], "no minimap2 (the benchmarks' environment)")
            self.assertTrue(os.path.isfile(os.path.join(results, "completeness.tsv")))  # the package's own, copied
            # since 2026-11-18: one step alone, the others' results in the folder kept as they are
            overlap_before = fx.read_tsv(os.path.join(results, "overlap.tsv"))
            with mock.patch.object(compare.shutil, "which", return_value=None):
                again = compare.run(out, bench, results, 1, log=lambda t: None, only=("reads",))
            self.assertEqual(fx.read_tsv(os.path.join(results, "overlap.tsv")), overlap_before)
            self.assertEqual((again["overlap"], again["left_out"]["reads"]),
                             (got["overlap"], "no minimap2 (the benchmarks' environment)"))
            self.assertTrue(os.path.isfile(os.path.join(results, "missing.tsv")))  # databases.py's, since 2026-11-18
            # the background genomes BENCH lacks are named (since 2026-12-23), here all of them
            with mock.patch.object(compare.reads, "run", return_value=[]):
                got = compare.run(out, bench, os.path.join(tmp, "reads"), 1, "minimap2", log=lambda t: None,
                                  only=("reads",))
            self.assertEqual(got["left_out"]["read_background"].rpartition(": ")[2].split(", "),
                             [r[0] for r in compare.reads.background_rows(prep.READ_BACKGROUND)])
            # the evaluation bundle the package stage writes (since 2026-11-12)
            import eukore_build  # noqa: PLC0415
            opts = types.SimpleNamespace(out=os.path.join(tmp, "out"), work=work, genomes=genomes_dir, threads=1)
            with mock.patch.object(eukore_build, "say", lambda t: None):
                bundle = eukore_build.evaluation_bundle(opts, out)
            with tarfile.open(bundle) as tar:
                names = set(tar.getnames())
                report = tar.extractfile("Eukore_2026.11_evaluation/run_report.md").read().decode()
            self.assertTrue({f"Eukore_2026.11_evaluation/{n}" for n in (
                "package/manifest.json", "package/genomes.tsv", "package/benchmarks/summary.json",
                "package/benchmarks/completeness.tsv")} <= names)
            self.assertTrue(report.startswith("# Eukore run report"))
            if importlib.util.find_spec("matplotlib") is None:  # the figures need it; the benchmarks do not
                return
            from eukore_bench import figures  # noqa: PLC0415
            warnings = []
            made = figures.draw(out, results, os.path.join(tmp, "figures"), log=warnings.append)
            self.assertEqual(warnings, [])  # no figure failed
            self.assertTrue(all(made[n] for n in ("Fig1", "completeness", "orthodb", "resolution", "index",
                                                  "summary")))
            with open(made["index"]) as fh:
                self.assertIn("## Figure 1", fh.read())


class LabelSharesTest(unittest.TestCase):
    def test_a_reference_names_the_species_holding_its_marker(self):
        # since 2026-11-17: an 18S reference's share is of the species with an rRNA record, MIDORI2's of those with an
        # organelle gene; the species of organelle genes alone (format 7) are not an 18S reference's to name
        def row(rrna, organelle, **matches):
            return dict({f"{ref.lower()}_match": "-" for ref in benchmarks.REFERENCES}, rrna_records=str(rrna),
                        organelle_genes=str(organelle), supergroup="Metazoa", **matches)
        species = {"1": row(3, 2, pr2_match="species", eukaryome_match="genus", midori2_match="taxid"),
                   "2": row(1, 0, pr2_match="synonym", eukaryome_match="upward"),
                   "3": row(2, 0, pr2_match="genus", eukaryome_match="none"),
                   "4": row(0, 5, midori2_match="genus"), "5": row(0, 1, midori2_match="taxid"),
                   "6": row("-", 1)}
        shares = benchmarks.label_shares(species)
        self.assertEqual(shares["PR2"], dict(marker="rrna_records", species=3, named=2, share=0.6667))
        self.assertEqual(shares["MIDORI2"], dict(marker="organelle_genes", species=4, named=2, share=0.5))
        self.assertEqual(shares["EUKARYOME"]["named"], 0)  # by a genus or a clade above alone
        self.assertNotIn("SILVA", shares)  # not read: it named none
        text = benchmarks.summary_md(dict(species=1, busco_loci=1, labels_of_marker=shares), "p")
        self.assertIn("| species with an rRNA record named in PR2 by name or synonym | 66.7% of 3 |", text)
        self.assertIn("| species with an organelle gene named in MIDORI2 by name or synonym | 50.0% of 4 |", text)


class FigureTablesTest(unittest.TestCase):
    def test_reach_pooled_by_the_nearest_rank(self):
        # since 2026-11-10 (Figure 1b): a genome's levels of one nearest rank count once (its first)
        rows = [dict(accession="A", nearest="genus", loci=10, called=9, same_gene=9, concordant=8),
                dict(accession="A", nearest="class", loci=10, called=8, same_gene=8, concordant=5),
                dict(accession="A", nearest="class", loci=10, called=1, same_gene=1, concordant=1),
                dict(accession="B", nearest="class", loci=10, called=10, same_gene=10, concordant=7),
                dict(accession="C", nearest="-", loci=10, called=10, same_gene=10, concordant=10)]
        got = benchmarks.reach_summary(rows)
        self.assertEqual(list(got), ["genus", "class"])
        self.assertEqual(got["class"], dict(genomes=2, loci=20, called=0.9, same_gene=0.9, concordant=0.6))

    @unittest.skipUnless(importlib.util.find_spec("matplotlib"), "no matplotlib (benchmarks/env.yaml)")
    def test_the_figures_draw_their_tables(self):
        # since 2026-12-23: what a figure hands to the drawing is its table's, every part of it: labels.png left out
        # two ways of naming, selection.png two fates, the completeness figures drew genomes the package leaves out,
        # resolution.png's BUSCOs held its own loci and the 28S
        from eukore_bench import figures  # noqa: PLC0415
        bars = []

        def stacked(ax, rows, parts, colors, labels=None):
            self.assertEqual((len(parts), len(labels or parts)), (len(colors), len(colors)))
            bars.append({name: {p: n for p, n in counts.items() if n} for name, counts in rows})
            self.assertTrue(all(set(c) <= set(parts) for c in bars[-1].values()), bars[-1])  # no count undrawn
            return [figures.matplotlib.patches.Patch(color=c) for c in colors], list(labels or parts)

        def drawn(name, columns, rows, table):
            benchmarks.write(tmp, table, columns, [dict(dict.fromkeys(columns, 0), **r) for r in rows])
            return getattr(figures, name)(tmp, tmp, tmp, "png")  # the figure itself: save's stand-in

        def words(ax):
            return [t.get_text() for t in ax.texts]

        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(figures, "stacked", stacked), \
                mock.patch.object(figures, "save", lambda fig, *_a, **_k: fig):
            named = dict(taxid=5, species=3, synonym=2, genus=4, upward=5, none=1)
            fig = drawn("labels", benchmarks.LABEL_COLUMNS,
                        [dict(named, supergroup=g, reference="MIDORI2") for g in ("Fungi", "all")], "labels.tsv")
            self.assertEqual((bars.pop(), words(fig.axes[1])), ({"MIDORI2": named}, ["50%"]))
            drawn("selection", benchmarks.SELECTION_COLUMNS,
                  [dict(supergroup="Fungi", fate=f, taxa=1) for f in genomes.FATES], "selection.tsv")
            self.assertEqual(bars.pop(), {f"Fungi ({len(genomes.FATES)})": {f: 1 for f in genomes.FATES}})
            table = [dict(accession=t, supergroup="Fungi", tier=t, contigs=10, genome_size=10 ** 6, single=n,
                          complete=n / 10, high=n) for t, n in (("genome", 9), ("draft", 6), ("poor", 1))]
            fig = drawn("completeness", benchmarks.COMPLETENESS_COLUMNS, table, "completeness.tsv")
            self.assertEqual(bars.pop(), {"Fungi (2)": {"single": 15}})
            self.assertEqual((len(fig.axes[1].collections[0].get_offsets()), words(fig.axes[1])),
                             (2, ["1 genomes too poor to keep not drawn"]))
            fig = figures.completeness_vs_assembly(tmp, tmp, tmp, "png")
            self.assertEqual(len(fig.axes[0].collections[0].get_offsets()), 2)
            figures.confidence(tmp, tmp, tmp, "png")
            self.assertEqual(bars.pop(), {"BUSCO copies (15)": {"high": 15}})
            fig = drawn("resolution", benchmarks.RESOLUTION_COLUMNS,
                        [dict(marker=m, shared_rank="all", copies=10, under_99=n, median="-") for m, n in (
                            ("1at2759", 4), ("2at2759", 8), ("RPB1", 9), ("28S_D1D2", 2), ("18S", 1),
                            (benchmarks.ALL_BUSCOS, 6))], "resolution.tsv")
            self.assertEqual([p.get_height() for p in fig.axes[1].patches], [0.8, 0.4])
            pair = dict(pair="COI", supergroup="all", species=100, amplified=20, share=0.2, with_sites=40,
                        share_of_sites=0.5)
            self.assertEqual(words(drawn("primers", benchmarks.PRIMER_COLUMNS, [pair], "primers.tsv").axes[0]),
                             ["50%\n20/40"])
            fig = drawn("breadth_ranks", resource.RANK_COLUMNS,
                        [dict(supergroup=g, rank="genus", ncbi_named=20, ncbi_genome=10, eukore_genome=10, eukore=12,
                              eukore_busco=7) for g in ("Fungi", "all")], "breadth_ranks.tsv")
            self.assertIn("7 (70%)", words(fig.axes[0]))
            figures.plt.close("all")

    @unittest.skipUnless(importlib.util.find_spec("matplotlib"), "no matplotlib (benchmarks/env.yaml)")
    def test_the_overview_says_the_packages_own(self):
        # since 2026-12-23: a new package's overview has its species and format, not the 2026-11-17 build's
        path = os.path.join(os.path.dirname(HERE), "docs", "figures", "overview.py")
        counts = dict(species=7, copies=1, rrna_records=1, taxa=1)

        def text(package_format):
            spec = importlib.util.spec_from_file_location("overview", path)
            overview = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(overview)
            with open(os.path.join(tmp, "manifest.json"), "w") as fh:
                json.dump({"format": package_format, "eukore": "0.2.11", "counts": counts}, fh)
            overview.manifest_counts(tmp)
            _w, *rows = overview.panel_b_content(overview.NUMBERS)
            boxes = [b for _x, _w, column, _f in overview.panel_a_content(overview.NUMBERS) for b in column]
            return " ".join(line for b in boxes + sum(rows, []) for line, *_rest in b.lines)
        with tempfile.TemporaryDirectory() as tmp:
            with open(os.path.join(tmp, "species.tsv"), "w") as fh:
                fh.write("taxid\tsource\n1\tncbi\n2\tncbi\n3\tmodel\n4\ttoga2\n5\ttsa\n6\torganelle\n7\tno_assembly\n")
            new, old = text(10), text(7)
        for said in ("(GenBank, RefSeq): 3 species", "TOGA2 assemblies: 1 vertebrates", "transcriptomes: 1 species",
                     "EukProt records: 1 protists"):
            self.assertIn(said, new)
        self.assertEqual(("format 10;" in new, "GTDB" in new, "marker genes" in new), (True, True, True))
        self.assertEqual(("format 7;" in old, "GTDB" in old), (True, False))

    def test_summary_md_of_a_bare_summary(self):
        text = benchmarks.summary_md({"species": 3, "busco_loci": 129, "left_out": {"reads": "no test genomes"}},
                                     "Eukore_x", clades=2)
        self.assertIn("| package | Eukore_x (a trial: 2 clades), 3 species' genomes, 129 BUSCOs |", text)
        self.assertIn("| reads | not measured: no test genomes |", text)


class CladeHoldOutTest(unittest.TestCase):
    def test_the_clade_left_out_rank_by_rank(self):
        # since 2026-11-09: a dataset species' genome called again without its genus', family's, order's species
        ranks = {4932: dict(genus=4930, family=4893, order=4892, **{"class": 4891}, phylum=4890),
                 559292: dict(genus=4930, family=4893, order=4892, **{"class": 4891}, phylum=4890),
                 27291: dict(genus=4930, family=4893, order=4892, **{"class": 4891}, phylum=4890),
                 28985: dict(genus=4910, family=4893, order=4892, **{"class": 4891}, phylum=4890),
                 5476: dict(genus=5475, family=1535326, order=4892, **{"class": 4891}, phylum=4890),
                 6253: dict(genus=6251, phylum=6231)}
        job = dict(accession="Y", species_taxid=4932, ranks=ranks[4932])
        settings = dict(odb_own={4932: [559292]}, odb_ranks={t: r for t, r in ranks.items() if t != 4932},
                        held_out_ranks=list(genomes.HELD_OUT_RANKS))
        left = {r: genomes.clade_left_out(job, settings, r) for r in genomes.HELD_OUT_RANKS}
        self.assertEqual(left, {"genus": {559292, 27291}, "family": {559292, 27291, 28985},
                                "order": {559292, 27291, 28985, 5476}})
        self.assertEqual([genomes.nearest_kept(job, settings, s) for s in ({559292}, *left.values())], [5, 4, 3, 0])
        # an order that leaves out no more than the family: not run again; a lineage without an order: none
        settings["odb_ranks"].pop(5476)
        got, why = genomes.clade_held_out("-", job, settings, None, "-", "-", "order")
        self.assertEqual((got, why), (dict(left_out=3, nearest=0, same_as="family"), None))
        self.assertEqual(genomes.clade_held_out("-", dict(job, ranks={}), settings, None, "-", "-", "order")[0],
                         dict(left_out=0, no_taxon=True))
        self.assertEqual(genomes.held_out_file("genus"), "held_out_genus.tsv")
        self.assertEqual(genomes.held_out_file(), genomes.HELD_OUT)

    def test_the_levels_measured(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = genomes.done_dir(tmp, "Y")
            os.makedirs(folder)
            with open(os.path.join(folder, "done.json"), "w") as fh:
                json.dump({"held_out": {"left_out": [559292], "nearest": 5, "ranks": {
                    "genus": {"left_out": 2, "nearest": 4}, "family": {"left_out": 2, "nearest": 4, "same_as": "genus"},
                    "order": {"left_out": 0, "no_taxon": True}}}}, fh)
            for name in ("held_out.tsv", "held_out_genus.tsv"):
                with open(os.path.join(folder, name), "w") as fh:
                    fh.write("\t".join(genomes.HELD_OUT_COLUMNS) + "\n1at2759\tSingle\tq\tc1\t1\t90\tf\tATG\n")
            levels = benchmarks.clade_levels(tmp, "Y")
            self.assertEqual(sorted(levels), ["family", "genus", "species"])  # the family's: the genus' calls
            self.assertEqual(levels["family"][0]["1at2759"]["status"], "Single")
        tallies = {("Y", 4932, "species"): dict(loci=10, missed=1, concordant=8, similar=1, same_gene=9, span_90=8),
                   ("Y", 4932, "genus"): dict(loci=10, missed=4, concordant=3, similar=2, discordant=1, same_gene=5,
                                              span_90=3)}
        import collections  # noqa: PLC0415
        tallies = {k: collections.Counter(v) for k, v in tallies.items()}
        rows = benchmarks.holdout_rows(tallies, {("Y", "species"): dict(left_out=1, nearest=5),
                                                 ("Y", "genus"): dict(left_out=2, nearest=4)}, {})
        self.assertEqual([(r["level"], r["nearest"], r["called"]) for r in rows],
                         [("species", "genus", 9), ("genus", "family", 6)])
        summary = benchmarks.holdout_summary(rows)
        self.assertEqual((summary["genus"]["called"], summary["genus"]["concordant_of_called"]), (0.6, 0.5))


CENSOR_MINIMAP2 = '''#!/usr/bin/env python3
"""minimap2's stand-in for the read benchmark's censored reads: read 0's primary alignment and 50 secondary ones are
all to S. cerevisiae's records (y0 .. y50); read 1's too, but for one to S. paradoxus' (p); read 2 has one alignment."""
for read, targets in (("Y|marker|0", [f"y{i}" for i in range(51)]),
                      ("Y|marker|1", [f"y{i}" for i in range(50)] + ["p"]), ("Y|marker|2", ["y0"])):
    for i, target in enumerate(targets):
        print(read, 150, 0, 150, "+", target, 1000, 0, 150, 148, 150, 60, "tp:A:" + "SP"[i == 0], sep="\\t")
'''


class CensoredReadsTest(unittest.TestCase):
    """reads.py's `censored` (since 2026-11-10): a read held_out or novel does not assign because the records left out
    took minimap2's whole list of secondary alignments; counted apart, the classes as they were."""

    def test_a_full_list_of_records_left_out(self):
        from eukore_bench import reads  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            taxa = dict({f"y{i}": 4932 for i in range(60)}, p=27291, h=9606)
            yeast, full = {f"y{i}" for i in range(51)}, reads.MAX_SECONDARY
            order = ("order", 4892)  # the yeasts': S. paradoxus' too
            self.assertTrue(reads.censored(yeast, full, taxa, ncbi, leave_out=4932))
            self.assertTrue(reads.censored(yeast, full, taxa, ncbi, clade=order))
            self.assertFalse(reads.censored(yeast, full, taxa, ncbi))  # nothing left out (`in`)
            self.assertFalse(reads.censored(yeast, full - 1, taxa, ncbi, leave_out=4932))  # the list not full
            self.assertFalse(reads.censored(yeast | {"p"}, full, taxa, ncbi, leave_out=4932))  # a record kept
            self.assertTrue(reads.censored(yeast | {"p"}, full, taxa, ncbi, clade=order))
            self.assertFalse(reads.censored(yeast | {"h"}, full, taxa, ncbi, clade=order))
            self.assertFalse(reads.censored(yeast | {"unknown"}, full, taxa, ncbi, leave_out=4932))
            paf = os.path.join(tmp, "h.paf")
            with open(paf, "w") as fh:
                for i in range(12):  # a read's alignments: the primary and 11 secondary, 2 of them over half the read
                    fh.write(f"r1\t150\t0\t{150 if i < 10 else 75}\t+\ty{i}\t1000\t0\t150\t148\t150\t60\t"
                             f"NM:i:2\ttp:A:{'S' if i else 'P'}\n")
            self.assertEqual([(r, len(h), len(t), n) for r, h, t, n in reads.paf_reads(paf)], [("r1", 10, 12, 11)])
            self.assertEqual([(r, len(h)) for r, h in reads.paf_groups(paf)], [("r1", 10)])  # as before

    def test_counted_apart_in_the_table(self):
        from unittest import mock  # noqa: PLC0415
        from eukore_bench import reads  # noqa: PLC0415
        self.assertEqual((reads.COLUMNS[9], reads.COLUMNS[10], reads.COLUMNS[-1], len(reads.COLUMNS)),
                         ("assigned", "species_correct", "censored", 10 + 2 * len(reads.RANKS) + 1))
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            taxa = dict({f"y{i}": 4932 for i in range(60)}, p=27291)
            ref = os.path.join(tmp, "ref.fna")
            with open(ref, "w") as fh:
                fh.write(">y0\nACGT\n")
            tables = {"genomes.tsv": [dict(accession="Y", representative="t", species_taxid="4932")],
                      "species.tsv": [dict(taxid="4932", group="Fungi")]}
            with mock.patch.object(reads.package, "read_table", lambda folder, name: tables[name]), \
                    mock.patch.object(reads, "references", return_value={"Eukore": (ref, taxa)}), \
                    mock.patch.object(reads, "marker_spans", return_value={}), \
                    mock.patch.object(reads, "simulate", return_value=(["ACGT" * 40] * 3, [])):
                rows = reads.run(tmp, ncbi, tmp, ["Y"], fx.tool(tmp, "minimap2", CENSOR_MINIMAP2), 1,
                                 os.path.join(tmp, "work"), log=lambda *a: None)
            got = {r["mode"]: (r["n"], r["assigned"], r["censored"], r["species_correct"], r["species_wrong"])
                   for r in rows if r["reads"] == "marker"}
            # in: all three assigned (read 1 to the genus, its congener's record as good as its own). held out: read 1
            # its congener's (wrong at the species), read 0 censored, read 2 not assigned and not censored (its list
            # was not full). novel: reads 0 and 1 censored
            self.assertEqual(got, {"in": (3, 3, 0, 2, 0), "held_out": (3, 1, 1, 0, 1), "novel": (3, 0, 2, 0, 0)})
            self.assertTrue(all(r["censored"] == 0 for r in rows if r["reads"] == "genome"))


BACKGROUND_MINIMAP2 = '''#!/usr/bin/env python3
"""minimap2's stand-in for the background reads: a bacterium's reads 0 and 1 best at a BUSCO copy (A|88at2759), its read
2 at an rRNA record (B|r1, 140 of 150 identical); the host's read 0 at the copy too."""
for read, target, matches in (("Bug|genome|0", "A|88at2759", 148), ("Bug|genome|1", "A|88at2759", 148),
                              ("Bug|genome|2", "B|r1", 140), ("Human|genome|0", "A|88at2759", 148)):
    print(read, 150, 0, 150, "+", target, 1000, 0, 150, matches, 150, 60, "tp:A:P", sep="\\t")
'''


def reads_row(**kw):
    from eukore_bench import reads  # noqa: PLC0415
    row = dict(test="t", kind="eukaryote", species_taxid="4932", supergroup="Fungi", congeners=1, reference="Eukore",
               mode="in", reads="marker", n=0, assigned=0, censored=0)
    row.update({f"{rank}_{v}": 0 for rank in reads.RANKS for v in ("correct", "wrong")})
    return dict(row, **kw)


class BackgroundReadsTest(unittest.TestCase):
    """Since 2026-11-18, from the 2026-11-17 build's read benchmark: the host's reads (human chromosome 21, right on
    its own lineage) apart from the bacterial and archaeal background's, which every placement gets wrong (Eukore's
    8,244 per million were mostly the host's own, placed right); the records that attract background reads; test
    genomes of the tiers whose copies the package holds; a novel mode told at class and phylum."""

    def test_the_host_is_not_background(self):
        from eukore_bench import compare, reads  # noqa: PLC0415
        bug = reads_row(test="Bug", kind="background", species_taxid="-", reads="genome", n=1000, assigned=2,
                        phylum_wrong=1, class_wrong=1)
        host = reads_row(test="Human", kind="background", species_taxid="9606", reads="genome", n=1000, assigned=100,
                         species_correct=60, phylum_correct=90, phylum_wrong=4)
        novel = reads_row(mode="novel", n=10, assigned=7, class_correct=6, class_wrong=1, phylum_correct=9)
        marker = reads_row(n=10, assigned=10, species_correct=4, genus_correct=8, genus_wrong=1)
        self.assertEqual([reads.source_of(r) for r in (bug, host, novel)], ["background", "host", "eukaryote"])
        got = compare.read_summary([bug, host, novel, marker])["Eukore"]
        self.assertEqual((got["background_per_million"], got["background_to_a_phylum_per_million"]), (2000.0, 1000.0))
        self.assertEqual(got["host"], {"assigned": 0.1, "species_right": 0.06, "phylum_right": 0.09,
                                       "wrong_at_phylum_per_million": 4000.0})
        # a novel species' reads are told at class and phylum (species and genus are wrong by construction)
        self.assertEqual(got["novel"], {"class_recall": 0.6, "class_precision": round(6 / 7, 4), "phylum_recall": 0.9,
                                        "phylum_precision": 1.0})
        self.assertEqual((got["in"]["species_recall"], got["in"]["genus_precision"]), (0.4, round(8 / 9, 4)))

    def test_what_attracts_the_background_reads(self):
        from eukore_bench import reads  # noqa: PLC0415
        self.assertEqual(reads.part_of("B|r1", {"B|r1": "rrna:18S"}, "Eukore"), "rrna:18S")
        self.assertEqual(reads.part_of("A|88at2759", {}, "Eukore"), "busco:88at2759")
        self.assertEqual(reads.part_of("A|88at2759", {}, "PR2"), "-")  # another reference's record
        self.assertEqual(reads.best_target([(0.95, "t2"), (0.99, "t3"), (0.99, "t1"), (0.97, "gone")],
                                           {"t1": 1, "t2": 1, "t3": 1}), (0.99, "t1"))
        self.assertIsNone(reads.best_target([(0.99, "gone")], {}))
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            taxa = {"A|88at2759": 4932, "B|r1": 4932}
            ref = os.path.join(tmp, "ref.fna")
            with open(ref, "w") as fh:
                fh.write(">A|88at2759\nACGT\n")
            tables = {"genomes.tsv": [dict(accession="Y", representative="t", species_taxid="4932")],
                      "species.tsv": [dict(taxid="4932", group="Fungi")]}

            def references(folder, out, ncbi, compare, inside, parts, keep_low=False, left_out=None):
                parts["B|r1"] = "rrna:18S"
                return {"Eukore": (ref, taxa)}
            sims = {"bug.fna": ["ACGT" * 40] * 3, "human.fna": ["ACGT" * 40]}
            logged = []
            with mock.patch.object(reads.package, "read_table", lambda folder, name: tables[name]), \
                    mock.patch.object(reads, "references", side_effect=references), \
                    mock.patch.object(reads, "marker_spans", return_value={}), \
                    mock.patch.object(reads, "simulate", lambda path, spans, rng, n: (
                        ([], sims[os.path.basename(path)]) if os.path.basename(path) in sims else (["ACGT" * 40], []))):
                hits = []
                rows = reads.run(tmp, ncbi, tmp, ["Y"], fx.tool(tmp, "minimap2", BACKGROUND_MINIMAP2), 1,
                                 os.path.join(tmp, "work"), background=[("Bug", os.path.join(tmp, "bug.fna"), None),
                                                                        ("Human", os.path.join(tmp, "human.fna"), 9606)],
                                 log=logged.append, hits_out=hits)
            self.assertEqual([(h["test"], h["source"], h["record"], h["part"], h["reads"], h["identity"])
                              for h in hits],
                             [("Bug", "background", "A|88at2759", "busco:88at2759", 2, 98.7),
                              ("Bug", "background", "B|r1", "rrna:18S", 1, 93.3),
                              ("Human", "host", "A|88at2759", "busco:88at2759", 1, 98.7)])
            self.assertEqual(set(reads.HIT_COLUMNS), set(hits[0]))
            self.assertTrue(any("background reads best at busco records: 2" in t for t in logged))
            self.assertTrue(any("host reads best at busco records: 1" in t for t in logged))
            self.assertTrue(any("background reads best at rrna records: 1" in t for t in logged))
            self.assertTrue(any(t.startswith("WARNING: test genome Y has 1 marker reads") for t in logged))
            self.assertEqual({(r["test"], r["assigned"]) for r in rows if r["reads"] == "genome"},
                             {("Bug", 3), ("Human", 1), ("Y", 0)})

    def test_low_records_left_out_of_the_references(self):
        # since 2026-11-18 Eukore's references (and the test genomes' marker reads) leave out the records of confidence
        # low, the package's typical use: the 2026-11-17 build's bacterial reads placed in a eukaryote phylum were all on
        # low rRNA records flagged ssu_prokaryote
        import collections  # noqa: PLC0415
        from eukore_bench import reads  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            folder = os.path.join(tmp, "Eukore_9")

            def table(name, header, rows):
                path = os.path.join(folder, name)
                os.makedirs(os.path.dirname(path), exist_ok=True)
                with open(path, "w", newline="\n") as fh:
                    fh.write("\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows))

            def fasta(name, records):
                os.makedirs(os.path.dirname(os.path.join(folder, name)), exist_ok=True)
                with gzip.open(os.path.join(folder, name), "wt") as fh:
                    fh.writelines(f">{n}\n{s}\n" for n, s in records)
            table("genomes.tsv", ["accession", "representative", "species_taxid"],
                  [["A", "t", "4932"], ["B", "t", "28985"]])
            table("busco/loci.tsv", ["locus"], [["1at2759"]])
            table("busco/features.tsv", ["kind", "accession", "locus", "start", "end"],
                  [["exon", "A", "1at2759", "0", "8"], ["exon", "B", "1at2759", "0", "8"]])
            table("busco/copies.tsv", ["accession", "locus", "contig", "start", "end", "confidence"],
                  [["A", "1at2759", "c1", "1", "9", "high"], ["B", "1at2759", "c1", "1", "9", "low"]])
            fasta("busco/copies/1at2759.fna.gz", [("A", "ACGTACGTAC"), ("B", "TTGGCCAATT")])
            # a low record of a (species, type) does not take its slot: the high one after it is kept
            table("rrna/records.tsv", ["record", "kind", "species_taxid", "taxid", "type", "confidence", "regions",
                                       "accession", "contig", "start", "end"],
                  [["r_low", "18S", "4932", "4932", "t1", "low", "-", "B", "c1", "20", "30"],
                   ["r_high", "18S", "4932", "4932", "t1", "high", "-", "A", "c1", "20", "30"],
                   ["r_medium", "18S", "28985", "28985", "-", "medium", "-", "-", "-", "-", "-"]])
            fasta("rrna/records.fna.gz", [("r_low", "ACGT" * 5), ("r_high", "TTGG" * 5), ("r_medium", "CCAA" * 5)])
            gone = collections.Counter()
            made = reads.references(folder, os.path.join(tmp, "refs"), ncbi, left_out=gone)
            self.assertEqual(set(made["Eukore"][1]), {"A|1at2759", "r_high", "r_medium"})
            self.assertEqual(set(made["Eukore 18S"][1]), {"r_high", "r_medium"})
            self.assertEqual(dict(gone), {"BUSCO copies": 1, "rRNA records": 1})
            kept = reads.references(folder, os.path.join(tmp, "refs_all"), ncbi, keep_low=True)
            self.assertEqual(set(kept["Eukore"][1]), {"A|1at2759", "B|1at2759", "r_low", "r_medium"})  # r_low's slot
            self.assertEqual(reads.low_copies(folder), {("B", "1at2759")})
            # the test genomes' marker reads come from the records the references hold
            self.assertEqual(reads.marker_spans(folder, ["A", "B"]), {"A": [("c1", 1, 9), ("c1", 20, 30)]})
            self.assertEqual(dict(reads.marker_spans(folder, ["A", "B"], keep_low=True)),
                             {"A": [("c1", 1, 9), ("c1", 20, 30)], "B": [("c1", 1, 9), ("c1", 20, 30)]})

    def test_test_genomes_of_the_tiers_the_package_holds(self):
        from eukore_bench import reads  # noqa: PLC0415
        self.assertEqual([reads.testable(r) for r in (dict(tier="genome"), dict(tier="draft"), dict(tier="poor"),
                                                     dict(tier="contaminated"), dict(tier="partial"),
                                                     dict(tier="transcriptome"))],
                         [True, True, False, False, False, False])
        # a package from before the tiers: a genome with a BUSCO locus called
        self.assertEqual([reads.testable(r) for r in (dict(loci="40"), dict(loci="0"), dict(tier="-", loci="7"), {})],
                         [True, False, True, False])
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            reps = {"A": (4932, "a.fna"), "B": (4932, "b.fna"), "C": (28985, "c.fna")}
            both = reads.choose(ncbi, reps, per_group=1, exists=lambda _p: True)
            self.assertEqual(len(both), 1)
            left = reads.choose(ncbi, reps, per_group=1, exists=lambda _p: True,
                                usable={a for a in reps if a not in both})
            self.assertEqual(len(left), 1)
            self.assertNotEqual(left, both)  # the one chosen first is out: another takes its place
            self.assertEqual(reads.choose(ncbi, reps, per_group=3, exists=lambda _p: True, usable=set()), [])

    def test_the_species_a_database_holds_that_eukore_lacks(self):
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            sets = {"Eukore": {4932}, "PR2": {4932, 28985}, "UNITE": {28985, 6253}}
            rows = benchmarks.missing_rows(sets, ncbi, "Eukore")
            self.assertEqual([(r["database"], r["species_taxid"]) for r in rows],
                             [("PR2", 28985), ("UNITE", 6253), ("UNITE", 28985)])
            self.assertEqual(set(rows[0]), set(benchmarks.MISSING_COLUMNS))

    def test_a_step_timed(self):
        from eukore_bench import compare  # noqa: PLC0415
        lines = []
        with compare.timed(lines.append, "tree"):
            pass
        self.assertEqual(lines, ["  [tree: 0.0 min]"])


if __name__ == "__main__":
    unittest.main()
