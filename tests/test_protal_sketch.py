#!/usr/bin/env python3
"""Tests of protal's genome sketch of the package's species (eukore/protal_sketch.py, eukore_build.py --protal; since
2026-11-19) with a stand-in protal: the genome table (each species' representative first, keyed by its accession; its
further assemblies on disk after it; transcriptomes, EukProt's records and the genomes whose copies the package leaves
out not taken), the copies' spans, the command run (the entries scaled by genome size), the rerun cache (reused;
made again; a stale sketch kept where genomes of its table were pruned), a failure, the sketch in the package's
manifest, and its release download of its own.

    python3 -m unittest discover -s tests -t tests
"""

import contextlib
import gzip
import io
import json
import os
import sys
import tempfile
import types
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from eukore import genomes, ncbi as ncbi_mod, package, protal_sketch as ps, release, store, util  # noqa: E402
from eukore import prokaryote_markers  # noqa: E402
import fixtures as fx  # noqa: E402

# protal's stand-in: --version; sketch: its arguments noted (one JSON line a call), a file of the table's species and
# --kmers written to --out, the summary lines protal prints
PROTAL = r'''#!/usr/bin/env python3
import json, sys
a = sys.argv[1:]
if a == ["--version"]:
    print("protal 9.9.9 (stand-in)")
    sys.exit(0)
if a == ["sketch", "--help"]:
    print("protal sketch\n      --candidates arg  ...\n" + ("      --memory_gb arg   The memory ...\n" if TAKES_MEMORY else ""))
    sys.exit(0)
with open(CALLS, "a") as fh:
    fh.write(json.dumps(a) + "\n")
table = [line.rstrip("\n").split("\t") for line in open(a[a.index("--genomes") + 1]) if line.strip()]
species = sorted({k for k, _p in table})
kmers = a[a.index("--kmers") + 1]
with open(a[a.index("--out") + 1], "wb") as fh:
    fh.write(("PSK " + kmers + " " + ",".join(species)).encode())
print("protal sketch: %d genomes of %d species; %s entries a species" % (len(table), len(species), kmers))
print("protal sketch: %d species, %d in the sketch (0 species with fewer than %s own windows)"
      % (len(species), 2 * len(species), kmers))
'''
BROKEN = "#!/bin/sh\necho 'protal sketch: cannot read the genome /x.fna.gz' >&2\nexit 3\n"
SILENT = "#!/bin/sh\nexit 0\n"  # ends well and writes no sketch

YEAST, OTHER, PANEL, GONE = "GCA_000146045.2", "GCA_000000003.1", "GCA_000000004.1", "GCA_000000005.1"
ASCARIS, TSA, POOR, PRUNED, EUKPROT = "GCA_000951015.1", "GAAA01000000", "GCA_000000009.1", "GCA_000000010.1", \
    "EUK_1"


def row(acc, sp, source, rep):
    return dict(accession=acc, species_taxid=sp, taxid=sp, organism="x", source=source,
                representative="t" if rep else "f", loci=0)


GENOMES = {YEAST: row(YEAST, 4932, "ncbi", True), OTHER: row(OTHER, 4932, "assembly", False),
           PANEL: row(PANEL, 4932, "intraspecific", False), GONE: row(GONE, 4932, "assembly", False),
           ASCARIS: row(ASCARIS, 6253, "model", True), TSA: row(TSA, 28985, "tsa", True),
           POOR: row(POOR, 5476, "ncbi", True), PRUNED: row(PRUNED, 9606, "ncbi", True),
           EUKPROT: row(EUKPROT, 952, "no_assembly", True)}
ON_DISK = (YEAST, OTHER, PANEL, ASCARIS, TSA, POOR, EUKPROT)  # GONE and PRUNED not


def loci_row(locus, status, contig="-", start="-", end="-", alt=None):
    values = dict.fromkeys(genomes.LOCI_COLUMNS, "-")
    values.update(locus=locus, status=status, contig=contig, start=str(start), end=str(end), strand="+")
    return ([] if alt is None else [str(alt)]) + [values[c] for c in genomes.LOCI_COLUMNS]


def done(work, acc, rows, alternates=(), pack=False):
    folder = genomes.done_dir(work, acc)
    os.makedirs(folder)
    with open(os.path.join(folder, "loci.tsv"), "w", newline="\n") as fh:
        fh.write("\t".join(genomes.LOCI_COLUMNS) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    if alternates:
        with open(os.path.join(folder, genomes.ALTERNATES[0]), "w", newline="\n") as fh:
            fh.write("\t".join(("alt",) + genomes.LOCI_COLUMNS) + "\n"
                     + "".join("\t".join(r) + "\n" for r in alternates))
    if pack:
        store.pack(folder)


class World:
    """A build's genomes folder, WORK with done genomes, and protal's stand-ins."""

    def __init__(self, tmp):
        self.tmp, self.work, self.folder = tmp, os.path.join(tmp, "work"), os.path.join(tmp, "genomes")
        os.makedirs(self.folder)
        for acc in ON_DISK:
            with gzip.open(genomes.genome_file(self.folder, acc), "wt") as fh:
                fh.write(f">{acc}_c1 a contig\nACGT\n")
        done(self.work, YEAST, [loci_row("1at2759", "Single", "chrI", 100, 900),
                                loci_row("2at2759", "Missing"),
                                loci_row("3at2759", "Duplicated", "chrII", 5000, 7200),
                                loci_row("RPB1", "Single", "chrIV", 20, 4020)],
             [loci_row("3at2759", "Duplicated", "chrX", 300, 2500, alt=1)])
        done(self.work, PANEL, [loci_row("1at2759", "Single", "scf7", 1, 800)])
        done(self.work, ASCARIS, [loci_row("1at2759", "Fragmented", "AL1", 10, 50)], pack=True)
        self.calls = os.path.join(tmp, "calls.jsonl")
        self.protal = fx.tool(tmp, "protal", PROTAL.replace("CALLS", repr(self.calls)).replace("TAKES_MEMORY", "True"))
        self.old = fx.tool(tmp, "protal_old", PROTAL.replace("CALLS", repr(self.calls)).replace("TAKES_MEMORY", "False"))
        self.broken = fx.tool(tmp, "protal_broken", BROKEN)
        self.silent = fx.tool(tmp, "protal_silent", SILENT)
        self.said = []

    def path(self, acc):
        return genomes.genome_file(self.folder, acc)

    def build(self, protal=None, kmers=ps.KMERS, mb=ps.MB, exponent=ps.EXPONENT, memory=None):
        return ps.build(protal or self.protal, GENOMES, self.path, self.work, kmers=kmers, mb=mb, threads=4,
                        left_out=[POOR], log=self.said.append, exponent=exponent, memory=memory)

    def ran(self):
        if not os.path.isfile(self.calls):
            return []
        with open(self.calls) as fh:
            return [json.loads(line) for line in fh]

    def sketch_folder(self, name=""):
        return os.path.join(self.work, ps.FOLDER, name)


class ProtalSketchTest(unittest.TestCase):
    def test_genome_files_found_by_one_listing(self):
        # since 2026-11-28 the genomes' folder listed once, not each file looked for (the 2026-11-28 build: ~29,000
        # on the shared file system in 11 minutes)
        from unittest import mock  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            for acc in ("GCA_1.1", "GCA_3.1"):
                open(genomes.genome_file(tmp, acc), "w").close()
            got = {"GCA_1.1": dict(species_taxid=1, representative="t", source="assembly"),
                   "GCA_2.1": dict(species_taxid=2, representative="t", source="assembly"),  # its file not there
                   "GCA_3.1": dict(species_taxid=1, representative="f", source="assembly"),
                   "GCA_4.1": dict(species_taxid=1, representative="f", source="assembly")}  # nor this one's
            with mock.patch.object(ps.os.path, "isfile", side_effect=AssertionError("a genome file looked for")):
                rows, missing = ps.table_rows(got, lambda a: genomes.genome_file(tmp, a))
            self.assertEqual(([(k, a) for k, a, _p in rows], missing),
                             ([("GCA_1.1", "GCA_1.1"), ("GCA_1.1", "GCA_3.1")], ["GCA_2.1"]))

    def test_the_table_positions_and_command(self):
        with tempfile.TemporaryDirectory() as tmp:
            w = World(tmp)
            path, about = w.build()
            folder = w.sketch_folder()
            self.assertEqual(path, os.path.join(folder, ps.SKETCH))
            # the representative first, keyed by its accession; its further assemblies on disk after it (the one
            # pruned left out); the Ascaris model species; not the transcriptome, EukProt's records, the poor genome
            # (its copies left out), nor the species whose genome is gone
            with open(os.path.join(folder, ps.TABLE)) as fh:
                table = [line.rstrip("\n").split("\t") for line in fh]
            self.assertEqual(table, [[YEAST, w.path(YEAST)], [YEAST, w.path(OTHER)], [YEAST, w.path(PANEL)],
                                     [ASCARIS, w.path(ASCARIS)]])
            # each copy's span (the chosen ones and a Duplicated locus' alternate; Missing left out), of the done
            # genomes in either form; the panel's assembly's too; OTHER has no done genome
            with open(os.path.join(folder, ps.POSITIONS)) as fh:
                positions = [line.rstrip("\n").split("\t") for line in fh]
            self.assertEqual(positions, [list(ps.POSITION_COLUMNS),
                                         ["chrI", "100", "900", YEAST, "1at2759"],
                                         ["chrII", "5000", "7200", YEAST, "3at2759"],
                                         ["chrIV", "20", "4020", YEAST, "RPB1"],
                                         ["chrX", "300", "2500", YEAST, "3at2759"],
                                         ["scf7", "1", "800", PANEL, "1at2759"],
                                         ["AL1", "10", "50", ASCARIS, "1at2759"]])
            # protal's command: exactly these arguments, the sketch written beside and renamed once whole
            self.assertEqual(w.ran(), [["sketch", "--genomes", os.path.join(folder, ps.TABLE),
                                        "--out", os.path.join(folder, ps.SKETCH + ps.PARTIAL),
                                        "--gene_positions", os.path.join(folder, ps.POSITIONS),
                                        "--kmers", "5000", "--kmers_mb", "4", "--kmers_exponent", "0.25",
                                        "--kmers_min", "5000", "--kmers_max", "0", "-t", "4"]])
            self.assertFalse(os.path.exists(os.path.join(folder, ps.SKETCH + ps.PARTIAL)))
            with open(path) as fh:
                self.assertEqual(fh.read(), f"PSK 5000 {YEAST},{ASCARIS}")
            self.assertEqual(about, dict(file=ps.IN_PACKAGE, protal=os.path.realpath(w.protal),
                                         version="protal 9.9.9 (stand-in)", kmers=5000, kmers_mb=4, kmers_exponent=0.25,
                                         kmers_min=5000, kmers_max=0, species=2, genomes=4,
                                         gene_spans=6, made=about["made"], state="made"))
            # the log: the species without their genome file, the summary line of protal's echoed
            said = "\n".join(w.said)
            self.assertIn(f"1 species of the package without their genome file (pruned?), not in it (e.g. "
                          f"['{PRUNED}'])", said)
            self.assertIn("  protal sketch: 2 species, 4 in the sketch (0 species with fewer than 5000 own windows)",
                          w.said)
            self.assertIn("6 BUSCO and marker copies' spans left out", said)
            self.assertIn("1 further assemblies without (none called)", said)

    def test_the_memory(self):
        # protal's --memory_gb: the build's memory less this process's resident, in GB of 2^30 rounded down to a tenth,
        # where `BIN sketch --help` names it; an older protal runs as before; the memory is not in the key
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(ps, "resident", return_value=2 ** 30):
            w = World(tmp)
            w.build(protal=w.old, memory=10 * ps.GB)
            self.assertEqual(w.ran()[-1][-2:], ["-t", "4"])
            self.assertIn("takes no --memory_gb (protal 2.5.59 or later)", "\n".join(w.said))
            w.said.clear()
            w.build(memory=10 * ps.GB + ps.GB // 4)  # another binary: made again
            self.assertEqual(w.ran()[-1][-4:], ["-t", "4", "--memory_gb", "9.2"])
            self.assertIn("protal sketch: --memory_gb 9.2 (the build's 11.0 GB less this process's 1.1 GB)", w.said)
            self.assertEqual(len(w.ran()), 2)  # `sketch --help` is not a sketch
            w.said.clear()
            path, about = w.build(memory=50 * ps.GB)
            self.assertEqual((len(w.ran()), about["state"]), (2, "reused"))
            self.assertNotIn("memory_gb", "\n".join(w.said))  # nothing worked out for a sketch kept
            w.said.clear()
            os.remove(path)
            w.build(memory=int(1.5 * ps.GB))  # under MEMORY_LEAST left: none
            self.assertEqual(w.ran()[-1][-2:], ["-t", "4"])
            self.assertIn("leaves under 1 GB: protal sketch runs without --memory_gb", "\n".join(w.said))
        self.assertEqual(ps.memory_for(4 * ps.GB, [].append, held=0), 4.0)
        self.assertIsNone(ps.memory_for(None, [].append))

    def test_a_representative_without_copies_is_said(self):
        with tempfile.TemporaryDirectory() as tmp:
            w = World(tmp)
            store.pack(genomes.done_dir(w.work, YEAST))  # either form read
            os.remove(store.packed(genomes.done_dir(w.work, ASCARIS)))
            _path, about = w.build()
            self.assertEqual(about["gene_spans"], 5)
            self.assertIn(f"no copies known (no done loci.tsv) of 1 representatives (e.g. ['{ASCARIS}']), the sketch "
                          "made without their spans", "\n".join(w.said))

    def test_the_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            w = World(tmp)
            first, made = w.build()
            # the same protal, --kmers, genomes and copies: kept, protal not run again
            again, about = w.build()
            self.assertEqual((again, len(w.ran()), about["state"], about["made"]), (first, 1, "reused", made["made"]))
            self.assertFalse([f for f in os.listdir(w.sketch_folder()) if f.endswith(ps.NEXT)])
            # another --kmers: made again
            _p, about = w.build(kmers=500)
            self.assertEqual((len(w.ran()), w.ran()[-1][w.ran()[-1].index("--kmers") + 1], about["state"]),
                             (2, "500", "made"))
            # another genome size and power for those entries: made again, at least --kmers, no upper bound
            _p, about = w.build(kmers=500, mb=100, exponent=0.5)
            self.assertEqual((len(w.ran()), w.ran()[-1][-12:], about["state"], about["kmers_exponent"]),
                             (3, ["--kmers", "500", "--kmers_mb", "100", "--kmers_exponent", "0.5", "--kmers_min", "500",
                                  "--kmers_max", "0", "-t", "4"], "made", 0.5))
            _p, about = w.build(kmers=500)  # and back: made again
            self.assertEqual(len(w.ran()), 4)
            # a new genome on disk (a further assembly fetched since): made again with it
            with gzip.open(w.path(GONE), "wt") as fh:
                fh.write(">g\nACGT\n")
            _p, about = w.build(kmers=500)
            self.assertEqual((len(w.ran()), about["genomes"]), (5, 5))
            # a further assembly of its table gone, every species' representative there (since 2026-12-23): made again
            # (until then the old sketch was kept, without the species and flagged contigs that are new)
            os.remove(w.path(OTHER))
            _p, about = w.build(kmers=500)
            self.assertEqual((len(w.ran()), about["state"], about["genomes"]), (6, "made", 4))
            # its species' genomes pruned since: kept though stale, and said why; protal not run
            os.remove(w.path(YEAST))
            w.said.clear()
            path, about = w.build(kmers=500)
            self.assertEqual((path, len(w.ran()), about["state"], about["genomes"], about["kmers"]),
                             (os.path.join(w.sketch_folder(), ps.SKETCH), 6, "stale", 4, 500))
            held = about["species"]
            self.assertEqual(about["stale"], "another genome table, other gene positions; the genomes of 1 of its "
                                             f"{held} species gone")
            self.assertTrue(any(s.startswith("WARNING: protal sketch: ") and "kept though stale" in s
                                for s in w.said), w.said)
            with open(os.path.join(w.sketch_folder(), ps.TABLE)) as fh:  # the kept sketch's table, as it was
                self.assertEqual(len(fh.readlines()), 4)
            # a share of its species' genomes gone that is small (a download that failed): made again without them
            with mock.patch.object(ps, "LOST_SHARE", 0.5):
                _p, about = w.build(kmers=500)
            self.assertEqual((len(w.ran()), about["state"], about["species"]), (7, "made", held - 1))
            # no sketch kept: made of the genomes there, the species without one said
            for name in (ps.SKETCH, ps.KEY):
                os.remove(w.sketch_folder(name))
            w.said.clear()
            _p, about = w.build(kmers=500)
            self.assertEqual((len(w.ran()), about["state"], about["species"], about["genomes"]), (8, "made", 1, 1))
            self.assertIn(f"2 species of the package without their genome file (pruned?), not in it (e.g. "
                          f"['{PRUNED}', '{YEAST}'])", "\n".join(w.said))

    def test_another_binary_is_made_again(self):
        with tempfile.TemporaryDirectory() as tmp:
            w = World(tmp)
            w.build()
            other = fx.tool(tmp, "protal2", PROTAL.replace("CALLS", repr(w.calls)))
            _p, about = w.build(protal=other)
            self.assertEqual((len(w.ran()), about["state"], about["protal"]), (2, "made", os.path.realpath(other)))

    def test_a_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            w = World(tmp)
            w.build()
            # protal fails: said with its output, no sketch (the kept one, of other inputs, removed), no partial
            for bad in (w.broken, w.silent):
                w.said.clear()
                self.assertEqual(w.build(protal=bad), (None, None))
                folder = w.sketch_folder()
                self.assertFalse([f for f in os.listdir(folder) if f in (ps.SKETCH, ps.KEY) or ps.PARTIAL in f])
                said = [s for s in w.said if s.startswith("WARNING: protal sketch failed")]
                self.assertEqual(len(said), 1, w.said)
                self.assertIn("exit 3" if bad == w.broken else "no protal_sketch.bin.partial written", said[0])
            with open(w.sketch_folder(ps.LOG)) as fh:
                self.assertEqual(fh.read(), "")  # the silent one's
            self.assertEqual(w.build(protal=w.broken)[0], None)
            self.assertIn("cannot read the genome /x.fna.gz", w.said[-1])
            # nothing on disk: none made, protal not run
            for acc in ON_DISK:
                os.remove(w.path(acc))
            n = len(w.ran())
            self.assertEqual(w.build(), (None, None))
            self.assertEqual(len(w.ran()), n)
            self.assertIn("no genome of the package's species on disk: none made", w.said[-1])

    def test_into_the_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            w = World(tmp)
            path, about = w.build()
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            collected = dict(genomes={YEAST: dict(GENOMES[YEAST], fetched=YEAST, taxid=559292)},
                             copies={YEAST: {}}, features=[], copy_rows=[], taxids=set())
            out = package.write(os.path.join(tmp, "out", "Eukore_2026.11"), "2026.11", ncbi, collected, [],
                                inputs={"protal_sketch": about}, writers=[lambda part: ps.into_package(path, part)])
            self.assertIsNone(package.check(out, deep=True))
            manifest = package.read(out)
            inside = os.path.join(out, ps.IN_PACKAGE)
            self.assertEqual(manifest["files"][ps.IN_PACKAGE], [os.path.getsize(path), util.md5(path)])
            self.assertEqual(manifest["inputs"]["protal_sketch"], about)
            self.assertTrue(os.path.samefile(inside, path))  # a hard link: no second copy
            self.assertIsNone(release.bundle_of(ps.IN_PACKAGE))  # in no bundle: a download of its own

    def test_a_release_download_of_its_own(self):
        # a few GB for all eukaryotes: not in the core, a download of its own as the sourmash sketches are, a hard link
        import tarfile  # noqa: PLC0415
        import test_release  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            pkg = test_release.toy_package(os.path.join(tmp, "out", "Eukore_2026.11"))
            with open(os.path.join(pkg, ps.IN_PACKAGE), "wb") as fh:
                fh.write(b"PSK not BGZF")
            out, said = os.path.join(tmp, "out", "release"), []
            release.write(pkg, out, log=said.append)
            folder = os.path.join(out, "downloads", "Eukore_2026.11")
            with open(os.path.join(out, "data", "downloads.json")) as fh:
                files = {e["key"]: e for e in json.load(fh)["files"]}
            e = files["protal_sketch"]
            path = os.path.join(folder, "Eukore_2026.11_protal_sketch.bin")
            self.assertEqual((e["file"], e["bytes"], e["md5"], e["files"]),
                             (os.path.basename(path), 12, util.md5(path), None))
            self.assertTrue(os.path.samefile(path, os.path.join(pkg, ps.IN_PACKAGE)))
            self.assertEqual(list(files).index("protal_sketch"), list(files).index("sketches") + 1)
            with tarfile.open(os.path.join(folder, "Eukore_2026.11_core.tar.gz"), "r:gz") as tar:
                self.assertNotIn(f"Eukore_2026.11/{ps.IN_PACKAGE}", tar.getnames())
            with open(os.path.join(folder, "MD5SUMS")) as fh:
                self.assertIn(f"{e['md5']}  {e['file']}\n", fh.read())
            # a rerun keeps it (no BGZF end block asked of it)
            stamp = os.stat(path).st_mtime_ns
            said.clear()
            release.write(pkg, out, log=said.append)
            self.assertEqual((os.stat(path).st_mtime_ns, len(said)), (stamp, 1))

    def test_the_builds_step(self):
        import eukore_build  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            w = World(tmp)
            collected = dict(genomes=GENOMES, dropped=[POOR])
            opts = types.SimpleNamespace(protal=None, protal_sketch_kmers=7, protal_sketch_mb=100, protal_sketch_exponent=1,
                                         threads=3, genomes=w.folder, work=w.work, report_minutes=10)
            stages = []
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(eukore_build.protal_step(opts, collected, stages), (None, None, None))
            self.assertIn("protal sketch: none made (no --protal)", out.getvalue())
            self.assertEqual((stages, w.ran()), ([], []))  # not timed, nothing run
            opts.protal = os.path.join(tmp, "no_such_protal")
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(eukore_build.protal_step(opts, collected, stages), (None, None, None))
            self.assertIn("no such program", out.getvalue())
            self.assertEqual(stages, [])  # since 2026-12-09 the program looked for before the step is timed
            opts.protal, opts.memory = w.protal, 8 * ps.GB  # the build's memory: protal's --memory_gb
            opts.no_marker_screen = True
            with contextlib.redirect_stdout(io.StringIO()) as out, \
                    mock.patch.object(ps, "resident", return_value=ps.GB):
                writer, about, contig_rows = eukore_build.protal_step(opts, collected, stages)
            self.assertEqual((about["kmers"], about["species"], [s for s, _t in stages], contig_rows),
                             (7, 2, ["protal genome sketch"], None))
            self.assertNotIn("prokaryote_contigs", about)  # no screen: the manifest says nothing of contigs
            self.assertIn("protal's sketch made without its contigs left out", out.getvalue())
            self.assertEqual(w.ran()[-1][-14:], ["--kmers", "7", "--kmers_mb", "100", "--kmers_exponent", "1.0",
                                                "--kmers_min", "7", "--kmers_max", "0", "-t", "3", "--memory_gb", "7"])
            part = os.path.join(tmp, "part")
            writer(part)
            self.assertTrue(os.path.isfile(os.path.join(part, ps.IN_PACKAGE)))
            # with the prokaryote screen's index (since 2026-12-09): the sketch genomes' contigs screened first, the
            # flagged left out of the sketch whole, the screen's rows returned for metadata/prokaryote_contigs.tsv
            from eukore import prokaryote_screen  # noqa: PLC0415
            screened = [dict(accession=YEAST, contig="bact1", length="5000", flagged="t"),
                        dict(accession=YEAST, contig="c1", length="9000", flagged="f")]
            opts.sources, stages[:] = os.path.join(tmp, "sources"), []
            with contextlib.redirect_stdout(io.StringIO()), \
                    mock.patch.object(ps, "resident", return_value=ps.GB), \
                    mock.patch.object(prokaryote_screen, "screen_all_contigs", return_value=screened) as screen:
                _writer, about, contig_screen = eukore_build.protal_step(opts, collected, stages, {"genomes": 1})
            # the package table's rows (since 2026-12-20 both rules' columns; --no_marker_screen: the k-mer rule's)
            self.assertEqual([(r["contig"], r["flagged"], r["rule"], r["marker_pass"]) for r in contig_screen.rows],
                             [("bact1", "t", "gtdb_kmers", "-"), ("c1", "f", "-", "-")])
            self.assertEqual(list(contig_screen.rows[0]), list(prokaryote_markers.TABLE_COLUMNS))
            self.assertIsNone(contig_screen.markers)
            self.assertIn(YEAST, [a for a, _p in screen.call_args[0][1]])
            self.assertNotIn(POOR, [a for a, _p in screen.call_args[0][1]])  # collect's dropped: not sketched
            self.assertIsNone(screen.call_args.kwargs["share"])  # no --qc_helpers: screened by this node alone
            self.assertEqual(([s for s, _t in stages], about["prokaryote_contigs"]),
                             (["prokaryote contig screen", "protal genome sketch"], 1))
            with open(os.path.join(w.work, ps.FOLDER, ps.POSITIONS)) as fh:
                self.assertIn(f"bact1\t1\t5000\t{YEAST}\t{ps.CONTIG_LOCUS}\n", fh.read())
            # with the marker screen too (since 2026-12-20, format 10): a contig whose marker genes cluster in one
            # order, which the k-mer rule lists not, left out as well; both rules' rows, the genomes screened
            opts.no_marker_screen, stages[:] = False, []
            hits = [("ctg7", 40_000, 120, 120, "o__Mycoplasmatales", "TIGR00001", 61.0)] * 2
            state = dict(release="232.0", genomes=5, proteins=17, orders=5, key="k")
            with contextlib.redirect_stdout(io.StringIO()) as out, \
                    mock.patch.object(ps, "resident", return_value=ps.GB), \
                    mock.patch.object(prokaryote_screen, "screen_all_contigs", return_value=screened), \
                    mock.patch.object(prokaryote_markers, "screen_all",
                                      return_value=({YEAST: (hits, 3, 60_000)}, state)) as markers:
                _writer, about, contig_screen = eukore_build.protal_step(opts, collected, stages, {"genomes": 1})
            self.assertEqual([(r["contig"], r["flagged"], r["rule"], r["marker_order"], r["marker_pass"])
                              for r in contig_screen.rows],
                             [("bact1", "t", "gtdb_kmers", "-", "-"), ("c1", "f", "-", "-", "-"),
                              ("ctg7", "t", "markers", "o__Mycoplasmatales", "1")])
            self.assertEqual([(r["accession"], r["marker_screen"], r["flagged_kmers"], r["flagged_markers"])
                              for r in contig_screen.screened if r["accession"] == YEAST],
                             [(YEAST, str(prokaryote_markers.RULE_VERSION), "1", "1")])
            self.assertEqual((contig_screen.markers["contigs"], contig_screen.markers["reference"]["release"]),
                             (1, "232.0"))
            self.assertIsNone(markers.call_args.kwargs["share"])
            self.assertEqual(([s for s, _t in stages], about["prokaryote_contigs"]),
                             (["prokaryote contig screen", "prokaryote marker screen", "protal genome sketch"], 2))
            self.assertIn("prokaryote contigs: 2 contigs flagged (1 by gtdb_kmers, 1 by markers)", out.getvalue())
            with open(os.path.join(w.work, ps.FOLDER, ps.POSITIONS)) as fh:
                self.assertIn(f"ctg7\t1\t40000\t{YEAST}\t{ps.CONTIG_LOCUS}\n", fh.read())
            # no DIAMOND or GTDB marker files: said, the k-mer rule alone
            stages[:] = []
            with contextlib.redirect_stdout(io.StringIO()) as out, \
                    mock.patch.object(ps, "resident", return_value=ps.GB), \
                    mock.patch.object(prokaryote_screen, "screen_all_contigs", return_value=screened), \
                    mock.patch.object(prokaryote_markers, "screen_all", return_value=(None, "no DIAMOND")):
                _writer, about, contig_screen = eukore_build.protal_step(opts, collected, stages, {"genomes": 1})
            self.assertEqual(([r["contig"] for r in contig_screen.rows], contig_screen.markers), (["bact1", "c1"], None))
            self.assertIn("no marker screen (no DIAMOND): the contigs judged by the k-mer rule alone", out.getvalue())

    def test_the_sketch_job(self):
        # since 2026-12-09 (--protal_job): the sketch made by a job of its own (--stage sketch of the final job's
        # request), waited for by the final job's step, which then finds it kept; a job still pending then is
        # cancelled and the sketch made in the final job, as is one gone without its end; a rerun's final job takes
        # over a job under way on the same request, and cancels one of another
        import shutil  # noqa: PLC0415
        import subprocess  # noqa: PLC0415
        import eukore_build  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            w = World(tmp)
            collected = dict(genomes=GENOMES, dropped=[POOR])
            opts = types.SimpleNamespace(protal=w.protal, protal_job="submit sketch", protal_sketch_kmers=7,
                                         protal_sketch_mb=100, protal_sketch_exponent=1, threads=2, genomes=w.folder,
                                         work=w.work, sources=os.path.join(tmp, "sources"), report_minutes=10,
                                         memory=None)
            calls, state, real_run, real_which = [], {"squeue": "RUNNING\n"}, subprocess.run, shutil.which

            def fake(cmd, **kw):
                if cmd[0] not in ("submit", "squeue", "scancel"):
                    return real_run(cmd, **kw)
                calls.append(cmd[0])
                return subprocess.CompletedProcess(cmd, 0, {"submit": "Submitted batch job\n4720\n",
                                                            "squeue": state["squeue"]}.get(cmd[0], ""), "")

            def which(name, *args, **kw):
                return f"/x/{name}" if name in ("squeue", "scancel") else real_which(name, *args, **kw)
            with contextlib.redirect_stdout(io.StringIO()) as out, \
                    mock.patch.object(eukore_build.subprocess, "run", side_effect=fake), \
                    mock.patch.object(eukore_build.shutil, "which", side_effect=which), \
                    mock.patch.object(eukore_build, "SKETCH_POLL", 0):
                inputs = eukore_build.sketch_inputs(opts, w.protal, GENOMES, [POOR], None)
                job = eukore_build.SketchJob.start(opts, inputs)
                self.assertEqual((job.job, calls), ("4720", ["submit"]))
                # a cancelled job's lock, another node's, not dead yet: waited for (since 2026-12-23: the job ended at
                # once, its work left to the final job)
                lock = eukore_build.util.run_lock(w.work, "sketch")
                with open(lock, "w") as fh:
                    fh.write("elsewhere\t7\n")
                with mock.patch.object(eukore_build.time, "sleep", side_effect=lambda _s: os.path.exists(lock)
                                       and os.remove(lock)):
                    self.assertEqual(eukore_build.sketch_stage(opts), 0)  # the job
                self.assertIn("held by process 7 on elsewhere", out.getvalue())
                self.assertEqual(len(w.ran()), 1)
                _writer, about, contig_rows = eukore_build.protal_step(opts, collected, [], None, job)
                self.assertEqual((about["state"], len(w.ran()), contig_rows, calls), ("reused", 1, None, ["submit"]))
                self.assertIn("protal sketch: job 4720 ended (made", out.getvalue())
                # a rerun's final job, the job of this request under way: taken over, not submitted again
                calls.clear()
                again = eukore_build.SketchJob.start(opts, inputs)
                self.assertEqual((again.job, again.token, calls), ("4720", job.token, ["squeue"]))
                # another request (other entries) while the old job is still listed: it is cancelled, a new one
                # submitted; still pending when the final job's step comes: cancelled, the sketch made here
                calls.clear()
                state["squeue"] = "PENDING\n"
                opts.protal_sketch_kmers = 8
                job = eukore_build.SketchJob.start(opts, eukore_build.sketch_inputs(opts, w.protal, GENOMES, [POOR],
                                                                                    None))
                self.assertEqual(calls, ["squeue", "scancel", "submit"])
                _writer, about, _rows = eukore_build.protal_step(opts, collected, [], None, job)
                self.assertEqual((calls[3:], about["state"], about["kmers"], len(w.ran())),
                                 (["squeue", "scancel"], "made", 8, 2))
                self.assertIn("job 4720 still pending: cancelled, the sketch made here", out.getvalue())
                # gone from squeue without its end (killed): made here
                state["squeue"], opts.protal_sketch_kmers = "", 9
                job = eukore_build.SketchJob.start(opts, eukore_build.sketch_inputs(opts, w.protal, GENOMES, [POOR],
                                                                                    None))
                _writer, about, _rows = eukore_build.protal_step(opts, collected, [], None, job)
                self.assertEqual((about["state"], about["kmers"], len(w.ran())), ("made", 9, 3))
                self.assertIn("WARNING: protal sketch: job 4720 ended without its end", out.getvalue())
                # a worker of the contigs' screen killed (memory): the sketch made without it (since 2026-12-23: the
                # final job ended there)
                with mock.patch.object(eukore_build.prokaryote_screen, "screen_all_contigs",
                                       side_effect=util.WorkerDied("a worker process died")):
                    path, about, screened = eukore_build.sketch_made(opts, dict(inputs, screen=True, markers=False), [])
                self.assertEqual((path, about["kmers"], screened),
                                 (os.path.join(w.sketch_folder(), ps.SKETCH), 7, None))
                self.assertIn("WARNING: prokaryote contig screen failed (WorkerDied", out.getvalue())
                # the marker rule given its reference's state: the plastids' orders (since 2026-12-23)
                known = dict(plastid_orders=["o__Cyanobacteriales"])
                with mock.patch.object(prokaryote_markers, "screen_all", return_value=({}, known)), \
                        mock.patch.object(prokaryote_markers, "merge", return_value=[]) as merge:
                    eukore_build.sketch_made(opts, dict(inputs, markers=True), [])
                self.assertEqual(merge.call_args.kwargs["state"], known)
                # a command that gives no job's id: none, made in the final job
                opts.protal_job = "true"
                self.assertIsNone(eukore_build.SketchJob.start(opts, inputs))
                self.assertIn("WARNING: the sketch job was not submitted (no SLURM job's id", out.getvalue())

    def test_the_options(self):
        import eukore_build  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stderr(io.StringIO()), \
                contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit) as stop:
            eukore_build.main(["--build_dir", tmp, "--out", tmp, "--stage", "sketch"])  # no request written
        self.assertIn("--stage sketch: no request in", str(stop.exception))
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stderr(io.StringIO()) as err, \
                self.assertRaises(SystemExit):
            eukore_build.main(["--build_dir", tmp, "--out", tmp, "--protal_sketch_kmers", "0"])
        self.assertIn("--protal_sketch_kmers 0, --protal_sketch_mb 4: 1 or more each", err.getvalue())
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stderr(io.StringIO()) as err, \
                self.assertRaises(SystemExit):
            eukore_build.main(["--build_dir", tmp, "--out", tmp, "--protal_sketch_exponent", "0"])
        self.assertIn("--protal_sketch_exponent 0.0: above 0", err.getvalue())


if __name__ == "__main__":
    unittest.main()
