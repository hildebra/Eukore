#!/usr/bin/env python3
"""Tests of the prokaryote screen's GTDB releases and whole contigs (since 2026-12-09; eukore/prokaryote_screen.py,
eukore/protal_sketch.py, tools/gtdb_sketches.sh) with small stand-in sketches: two releases indexed together (a genome
in both once, from the newer release's sketch, with the newest metadata), the fetch going on where a release's
sketches are not served or a host's page comes in their place (removed, and left out of the index), a genome's contigs screened (a bacterium's of either release flagged, a eukaryote's not, one
holding a copy with introns never), each genome's screen kept and made again under another index, the flagged
contigs' whole spans in protal's gene positions (the sketch made again with them), and the sketches made from GTDB's
genomes by the tool. Those needing sourmash are skipped without it.

    python3 -m unittest discover -s tests -t tests
"""

import functools
import gzip
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
import zipfile
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from eukore import genomes, prokaryote_screen as ps, protal_sketch  # noqa: E402
import test_protal_fixes as pf  # noqa: E402

HAS_SOURMASH = importlib.util.find_spec("sourmash") is not None
R226, R232 = ps.RELEASES
NEW = pf.seq_of(200_000, 4)  # a bacterium of r232 alone (a sponge's symbiont's relative)
TAXONOMY = "d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Rhizobiales;f__Rhizobiaceae;g__Brucella;"
SPONGIIBACTER = ("d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Spongiibacteraceae;"
                 "g__Spongiibacter;s__Spongiibacter sp052000001")
WOLBACHIA = "d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Rickettsiales;f__Anaplasmataceae;g__Wolbachia;"
# each release's sketches [(name, sequence)] and metadata [(accession, taxonomy, NCBI category)]: Brucella in both (r232
# names it otherwise), Wolbachia in r226's sketches alone (r232's metadata names it), the new bacterium in r232's alone
SKETCHES = {R226: [("GCF_000007125.1 Brucella melitensis", pf.BACTERIUM),
                   ("GCA_000008385.1 Wolbachia sp.", pf.OTHER_BACTERIUM)],
            R232: [("GCF_000007125.2 Brucella melitensis", pf.BACTERIUM),
                   ("GCA_052000001.1 Spongiibacter sp.", NEW)]}
METADATA = {R226: [("RS_GCF_000007125.1", TAXONOMY + "s__Brucella melitensis", "none"),
                   ("GB_GCA_000008385.1", WOLBACHIA + "s__Wolbachia pipientis", "derived from metagenome")],
            R232: [("RS_GCF_000007125.2", TAXONOMY + "s__Brucella abortus", "none"),
                   ("GB_GCA_052000001.1", SPONGIIBACTER, "derived from metagenome"),
                   ("GB_GCA_000008385.1", WOLBACHIA + "s__Wolbachia sp000008385", "derived from metagenome")]}
# a sponge's genome: its own chromosome, a contig of the r232 bacterium (a strain 99% alike), one of Wolbachia (r226),
# one of the r232 bacterium holding a copy with 3 exons (the eukaryote's own), a short one
CONTIGS = [("euk1", pf.EUKARYOTE[:100_000]), ("bact1", pf.mutated(NEW[20_000:80_000], 0.01, 11)),
           ("old1", pf.OTHER_BACTERIUM[10_000:60_000]), ("spliced1", NEW[100_000:160_000]), ("short", "ACGTTGCA" * 10)]


def quiet(*_a):
    pass


def write_release(src_dir, release):
    """A release's stand-in sketches and bacterial metadata in SOURCES/prokaryote_screen/."""
    folder = ps.folder_of(src_dir)
    os.makedirs(folder, exist_ok=True)
    with zipfile.ZipFile(os.path.join(folder, release.sketches), "w") as z:
        for i, (name, seq) in enumerate(SKETCHES[release]):
            z.writestr(f"signatures/{i}.sig.gz", gzip.compress(json.dumps(pf.signature(name, seq)).encode()))
    with gzip.open(os.path.join(folder, release.metadata[0]), "wt") as fh:
        fh.write("accession\tgtdb_taxonomy\tncbi_genome_category\n"
                 + "".join("\t".join(r) + "\n" for r in METADATA[release]))


def fasta(path, contigs, width=80):
    with gzip.open(path, "wt") as fh:
        for name, seq in contigs:
            fh.write(f">{name} a contig\n" + "".join(seq[i:i + width] + "\n" for i in range(0, len(seq), width)))
    return path


def done_genome(work, acc, rows):
    """A done genome's loci.tsv of rows [(locus, status, contig, start, end, exons)]."""
    folder = genomes.done_dir(work, acc)
    os.makedirs(folder, exist_ok=True)
    lines = []
    for locus, status, contig, start, end, exons in rows:
        values = dict.fromkeys(genomes.LOCI_COLUMNS, "-")
        values.update(locus=locus, status=status, contig=contig, start=str(start), end=str(end), exons=str(exons))
        lines.append("\t".join(values[c] for c in genomes.LOCI_COLUMNS) + "\n")
    with open(os.path.join(folder, "loci.tsv"), "w", newline="\n") as fh:
        fh.write("\t".join(genomes.LOCI_COLUMNS) + "\n" + "".join(lines))


class TestReleaseTable(unittest.TestCase):
    def test_names_kept(self):
        # r226's files by their names of before (amend.py, eukore_build.py and the tests import them)
        self.assertEqual((ps.SKETCHES, ps.GTDB_RELEASE, ps.METADATA),
                         ("gtdb-rs226-reps.k31.sig.zip", "226.0",
                          ("bac120_metadata_r226.tsv.gz", "ar53_metadata_r226.tsv.gz")))
        self.assertTrue(ps.SKETCHES_URL.endswith("/gtdb-rs226/gtdb-rs226-reps.k31.sig.zip"))
        self.assertEqual([r.name for r in ps.RELEASES], ["226.0", "232.0"])
        self.assertEqual(R232.sketches_url, "https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db/gtdb-rs232/"
                                            "gtdb-rs232-reps.k31.sig.zip")
        self.assertEqual(f"{R232.url}/{R232.metadata[1]}", "https://data.gtdb.ecogenomic.org/releases/release232/"
                                                           "232.0/ar53_metadata_r232.tsv.gz")

    def test_fetch_goes_on_without_a_releases_sketches(self):
        with tempfile.TemporaryDirectory() as src:
            asked, said = [], []

            def download(url, dest, refuse=(R232.sketches_url,), page=()):
                asked.append(url)
                if url in refuse:
                    raise OSError(f"{url}: not found")
                if url in page:  # a host in maintenance: its page with status 200 for every file (2026-12-09)
                    with open(dest, "w") as fh:
                        fh.write("<html><title>This cluster is currently undergoing scheduled maintenance</title>")
                elif dest.endswith(".zip"):
                    with zipfile.ZipFile(dest, "w") as z:
                        z.writestr("signatures/0.sig.gz", gzip.compress(b"[]"))
                else:
                    with gzip.open(dest, "wt") as fh:
                        fh.write("x")
            self.assertFalse(ps.has_sources(src))
            ps.fetch(src, download, said.append)
            self.assertEqual(len(asked), 6)
            folder = ps.folder_of(src)
            self.assertEqual(sorted(os.listdir(folder)), sorted([R226.sketches, *R226.metadata, *R232.metadata]))
            self.assertTrue(any(s.startswith("WARNING:") and "tools/gtdb_sketches.sh" in s and "232.0" in s
                                for s in said), said)
            self.assertTrue(ps.has_sources(src))
            # what is there not fetched again; r232's sketches asked for again
            asked.clear()
            ps.fetch(src, download, said.append)
            self.assertEqual(asked, [R232.sketches_url])
            # a page served in the sketches' place (status 200): removed, said, not a source
            said.clear()
            ps.fetch(src, functools.partial(download, refuse=(), page=(R232.sketches_url,)), said.append)
            self.assertFalse(os.path.exists(os.path.join(folder, R232.sketches)))
            self.assertTrue(any(s.startswith("WARNING:") and "not a zip file" in s and "232.0" in s for s in said),
                            said)
            # one saved before (by a build of before 2026-12-09): removed, fetched again
            with open(os.path.join(folder, R232.sketches), "w") as fh:
                fh.write("<html>maintenance</html>")
            self.assertNotIn(R232.sketches, [s["file"] for s in ps.sources_of(folder)])
            said.clear()
            ps.fetch(src, functools.partial(download, refuse=()), said.append)
            self.assertTrue(any("is not a zip file" in s and "fetched again" in s for s in said), said)
            self.assertTrue(zipfile.is_zipfile(os.path.join(folder, R232.sketches)))
            # a metadata file that is a page: removed, raised as not fetched
            os.remove(os.path.join(folder, R232.metadata[0]))
            with self.assertRaises(OSError):
                ps.fetch(src, functools.partial(download, refuse=(), page=(f"{R232.url}/{R232.metadata[0]}",)),
                         quiet)
            self.assertFalse(os.path.exists(os.path.join(folder, R232.metadata[0])))
            # r232's sketches alone are sources too; a page alone is not
            os.remove(os.path.join(folder, R226.sketches))
            self.assertTrue(ps.has_sources(src))
            with open(os.path.join(folder, R232.sketches), "w") as fh:
                fh.write("<html>maintenance</html>")
            self.assertFalse(ps.has_sources(src))
            with zipfile.ZipFile(os.path.join(folder, R232.sketches), "w") as z:
                z.writestr("made by tools/gtdb_sketches.sh", b"")
            self.assertTrue(ps.has_sources(src))
            download(f"{R232.url}/{R232.metadata[0]}", os.path.join(folder, R232.metadata[0]))  # the page's case's
            # a metadata file not served: raised, once the others are tried
            os.remove(os.path.join(folder, R226.metadata[0]))
            asked.clear()
            with self.assertRaises(OSError):
                ps.fetch(src, functools.partial(download, refuse=(f"{R226.url}/{R226.metadata[0]}",)), said.append)
            self.assertEqual(asked, [R226.sketches_url, f"{R226.url}/{R226.metadata[0]}"])
            self.assertTrue(os.path.isfile(os.path.join(folder, R226.sketches)))


@unittest.skipUnless(HAS_SOURMASH, "no sourmash")
class TestTwoReleases(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.src = cls.tmp.name
        for release in ps.RELEASES:
            write_release(cls.src, release)
        cls.said = []
        cls.state = ps.index(cls.src, 1, log=cls.said.append)
        cls.idx = ps.Index(cls.src)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_a_genome_in_both_indexed_once(self):
        self.assertEqual(self.state["genomes"], 3)
        self.assertEqual(self.state["gtdb_release"], ["226.0", "232.0"])
        self.assertEqual(self.state["genomes_by_release"], {"226.0": 1, "232.0": 2})
        self.assertEqual(self.state["genomes_in_newer_release"], 1)
        by_accession = {g[0]: (g, r) for g, r in zip(self.idx.genomes, self.idx.releases)}
        # Brucella of r232's sketch, with r232's metadata
        self.assertEqual(by_accession["RS_GCF_000007125.2"],
                         (("RS_GCF_000007125.2", TAXONOMY + "s__Brucella abortus", "isolate"), "232.0"))
        self.assertNotIn("RS_GCF_000007125.1", by_accession)
        # Wolbachia of r226's sketch alone, named by the newest metadata that lists it
        self.assertEqual(by_accession["GB_GCA_000008385.1"],
                         (("GB_GCA_000008385.1", WOLBACHIA + "s__Wolbachia sp000008385", "derived from metagenome"),
                          "226.0"))
        self.assertEqual(by_accession["GB_GCA_052000001.1"][1], "232.0")
        with open(os.path.join(ps.folder_of(self.src), "genomes.tsv")) as fh:
            self.assertEqual({len(line.rstrip("\n").split("\t")) for line in fh}, {len(ps.GENOME_COLUMNS)})
        # state.json: the files it was made of, each with its release
        self.assertEqual([(s["file"], s["release"]) for s in self.state["source"]],
                         [(R226.sketches, "226.0"), (R226.metadata[0], "226.0"), (R232.sketches, "232.0"),
                          (R232.metadata[0], "232.0")])
        self.assertIn("1 of 226.0", "\n".join(self.said))

    def test_kept_and_made_again(self):
        self.assertEqual(ps.index(self.src, 1, log=self.fail), self.state)  # kept: nothing said, nothing made
        with tempfile.TemporaryDirectory() as src:
            write_release(src, R226)
            first = ps.index(src, 1, log=quiet)
            self.assertEqual((first["genomes"], first["gtdb_release"]), (2, ["226.0"]))
            # a page saved in r232's sketches' place (2026-12-09, a host in maintenance): said, left out, not raised
            with open(os.path.join(ps.folder_of(src), R232.sketches), "w") as fh:
                fh.write("<html><title>This cluster is currently undergoing scheduled maintenance</title></html>")
            said = []
            self.assertEqual(ps.index(src, 1, log=said.append), first)
            self.assertTrue(any(s.startswith("WARNING:") and "not a zip" in s and "232.0" in s for s in said), said)
            write_release(src, R232)  # another release's sketches: made again
            said.clear()
            again = ps.index(src, 1, log=said.append)
            self.assertEqual((again["genomes"], again["gtdb_release"]), (3, ["226.0", "232.0"]))
            self.assertTrue(said)
            # an index of the layout before (one release: its source a dict): made again
            with open(os.path.join(ps.folder_of(src), ps.STATE), "w") as fh:
                json.dump(dict(again, source=dict(file=R226.sketches, bytes=1, mtime=1)), fh)
            said.clear()
            self.assertEqual(ps.index(src, 1, log=said.append)["genomes"], 3)
            self.assertTrue(any("indexing GTDB 226.0, 232.0" in s for s in said), said)

    def test_a_window_of_the_newer_release(self):
        got = ps.screen_windows({"1at2759|ctg9|1-60000": pf.mutated(NEW[10_000:70_000], 0.01, 7)},
                                {"1at2759": ("ctg9", 25_001, 26_500)}, self.idx)
        self.assertEqual((got["1at2759"]["flagged"], got["1at2759"]["gtdb_accession"]), ("t", "GB_GCA_052000001.1"))


@unittest.skipUnless(HAS_SOURMASH, "no sourmash")
class TestContigs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.src, self.work = os.path.join(self.tmp.name, "src"), os.path.join(self.tmp.name, "work")
        for release in ps.RELEASES:
            write_release(self.src, release)
        ps.index(self.src, 1, log=quiet)
        self.idx = ps.index_of(self.src)
        self.path = fasta(os.path.join(self.tmp.name, "GX.fna.gz"), CONTIGS)

    def tearDown(self):
        ps._INDEX.pop(self.src, None)
        self.tmp.cleanup()

    def test_screen_contigs(self):
        rows = ps.screen_contigs(self.path, self.idx, {"spliced1"}, "GX")
        by = {r["contig"]: r for r in rows}
        self.assertEqual(sorted(by), ["bact1", "old1", "spliced1"])  # the eukaryote's chromosome holds no GTDB hash
        self.assertTrue(all(set(r) == set(ps.CONTIG_COLUMNS) for r in rows))
        bact = by["bact1"]
        self.assertEqual((bact["accession"], bact["flagged"], bact["spliced"], bact["gtdb_accession"], bact["release"],
                          bact["gtdb_category"], bact["length"]),
                         ("GX", "t", "f", "GB_GCA_052000001.1", "232.0", "derived from metagenome", 60_000))
        self.assertEqual(bact["hashes"], len(ps.sketch(CONTIGS[1][1], self.idx.max_hash)))  # hashed as a window is
        self.assertGreater(bact["ani_estimate"], 0.98)
        self.assertEqual((by["old1"]["flagged"], by["old1"]["release"], by["old1"]["gtdb_accession"]),
                         ("t", "226.0", "GB_GCA_000008385.1"))
        # a copy with introns on it: the eukaryote's own, never flagged though a GTDB genome holds it whole
        self.assertEqual((by["spliced1"]["flagged"], by["spliced1"]["spliced"], by["spliced1"]["share"]),
                         ("f", "t", 1.0))
        # without the copy: flagged
        self.assertEqual({r["contig"]: r["flagged"] for r in ps.screen_contigs(self.path, self.idx)}["spliced1"], "t")
        # hashed in pieces of a few kb (k - 1 bases again with the next): the same rows
        with mock.patch.object(ps, "PIECE", 1000):
            self.assertEqual(ps.screen_contigs(self.path, self.idx, {"spliced1"}, "GX"), rows)
        # a plain FASTA alike
        plain = os.path.join(self.tmp.name, "GX.fna")
        with gzip.open(self.path, "rt") as fh, open(plain, "w") as out:
            out.write(fh.read())
        self.assertEqual(ps.screen_contigs(plain, self.idx, {"spliced1"}, "GX"), rows)

    def test_low_complexity_judged_again(self):
        # a flagged contig's found hashes read again for low complexity: all of them low complexity, no row; the
        # contigs not flagged are not read again
        with mock.patch.object(ps, "low_complexity", return_value=True) as low:
            rows = ps.screen_contigs(self.path, self.idx, {"spliced1"}, "GX")
        self.assertEqual([r["contig"] for r in rows], ["spliced1"])
        self.assertTrue(low.called)

    def test_cache_and_another_index(self):
        done_genome(self.work, "GX", [("1at2759", "Single", "spliced1", 10_001, 13_000, 3),
                                      ("2at2759", "Single", "bact1", 5_001, 6_000, 1),
                                      ("3at2759", "Missing", "-", "-", "-", "-")])
        self.assertEqual(ps.spliced_contigs(self.work, "GX"), {"spliced1"})
        said = []
        rows = ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 1, said.append)
        self.assertEqual(ps.flagged_contigs(rows), {"GX": [("bact1", 60_000), ("old1", 50_000)]})
        self.assertEqual({r["contig"]: r["flagged"] for r in rows}["spliced1"], "f")
        cache = ps.contig_cache(self.work, "GX")
        with open(cache) as fh:
            self.assertEqual(fh.readline().split("\t")[0], ps.CONTIG_KEY)
        self.assertIn("1 genomes screened, 0 kept from before", "\n".join(said))
        summary = ps.contig_summary(rows)
        self.assertEqual((summary["contigs"], summary["genomes"], summary["bases"], summary["by_release"],
                          summary["spliced_kept"]), (2, 1, 110_000, {"232.0": 1, "226.0": 1}, 1))
        # kept: not screened again
        with mock.patch.object(ps, "screen_contigs", side_effect=AssertionError("screened again")):
            said.clear()
            self.assertEqual(ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 1, said.append), rows)
        self.assertIn("0 genomes screened, 1 kept from before", "\n".join(said))
        # by a pool of processes: the same rows
        os.remove(cache)
        self.assertEqual(ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 2, quiet), rows)
        self.assertTrue(os.path.isfile(cache))
        # another index (r232's sketches gone): screened again; r232's bacterium no longer flagged
        os.remove(os.path.join(ps.folder_of(self.src), R232.sketches))
        ps.index(self.src, 1, log=quiet)
        with mock.patch.object(ps, "screen_contigs", wraps=ps.screen_contigs) as screened:
            again = ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 1, quiet)
        self.assertEqual(screened.call_count, 1)
        self.assertEqual(ps.flagged_contigs(again), {"GX": [("old1", 50_000)]})
        # a copy with introns found since (another loci.tsv): screened again too
        done_genome(self.work, "GX", [("1at2759", "Single", "old1", 10_001, 13_000, 2)])
        self.assertEqual(ps.flagged_contigs(ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 1, quiet)),
                         {})

    def test_a_genome_not_read(self):
        bad = os.path.join(self.tmp.name, "GY.fna.gz")
        with open(bad, "wb") as fh:
            fh.write(gzip.compress(b">c1\nACGT\n")[:15])
        said = []
        rows = ps.screen_all_contigs(self.work, [("GY", bad), ("GX", self.path)], self.src, 1, said.append)
        self.assertEqual(sorted(ps.flagged_contigs(rows)), ["GX"])
        self.assertTrue(any(s.startswith("WARNING: prokaryote contigs: 1 genomes not read") for s in said), said)
        self.assertFalse(os.path.exists(ps.contig_cache(self.work, "GY")))
        # no index: None, said
        with tempfile.TemporaryDirectory() as empty:
            self.assertIsNone(ps.screen_all_contigs(self.work, [("GX", self.path)], empty, 1, said.append))


class TestGenePositions(unittest.TestCase):
    def test_flagged_contigs_left_out_whole(self):
        import test_protal_sketch as tps  # noqa: PLC0415
        with tempfile.TemporaryDirectory() as tmp:
            w = tps.World(tmp)

            def build(contigs):
                return protal_sketch.build(w.protal, tps.GENOMES, w.path, w.work, threads=4, left_out=[tps.POOR],
                                           log=w.said.append, contigs=contigs)
            _p, about = w.build()
            self.assertNotIn("prokaryote_contigs", about)  # not screened: said nothing of
            contigs = {tps.YEAST: [("chrIII", 5000)], tps.OTHER: [("ctg9", 1200)], "GCA_NOT_IN_IT.1": [("x", 9)]}
            w.said.clear()
            _p, about = build(contigs)
            self.assertEqual((len(w.ran()), about["state"], about["prokaryote_contigs"]), (2, "made", 2))
            with open(w.sketch_folder(protal_sketch.POSITIONS)) as fh:
                lines = [line.rstrip("\n").split("\t") for line in fh]
            self.assertIn(["chrIII", "1", "5000", tps.YEAST, protal_sketch.CONTIG_LOCUS], lines)
            self.assertIn(["ctg9", "1", "1200", tps.OTHER, protal_sketch.CONTIG_LOCUS], lines)  # no done genome
            self.assertFalse([x for x in lines if x[3] == "GCA_NOT_IN_IT.1"])
            self.assertEqual([x[0] for x in lines if x[3] == tps.YEAST], ["chrI", "chrII", "chrIII", "chrIV", "chrX"])
            self.assertIn("protal sketch: 2 contigs of 2 genomes left out whole", "\n".join(w.said))
            self.assertEqual(about["gene_spans"], 6)  # the copies' spans alone
            # the same contigs: kept
            _p, about = build(contigs)
            self.assertEqual((len(w.ran()), about["state"], about["prokaryote_contigs"]), (2, "reused", 2))
            # none flagged: made again, without their spans
            _p, about = build({})
            self.assertEqual((len(w.ran()), about["state"], about["prokaryote_contigs"]), (3, "made", 0))
            with open(w.sketch_folder(protal_sketch.POSITIONS)) as fh:
                self.assertNotIn(protal_sketch.CONTIG_LOCUS, fh.read())


@unittest.skipUnless(HAS_SOURMASH and shutil.which("sourmash") and shutil.which("curl") and shutil.which("flock")
                     and sys.platform.startswith("linux"), "no sourmash, curl or flock")
class TestSketchTool(unittest.TestCase):
    def test_sketches_named_by_accession(self):
        """tools/gtdb_sketches.sh on a stand-in of GTDB's archive of genomes (a file:// URL): one signature a genome,
        named by its accession, DNA of k 31 at scaled 1,000, in sourmash's zip; again: nothing to do."""
        script = os.path.join(os.path.dirname(HERE), "tools", "gtdb_sketches.sh")
        with tempfile.TemporaryDirectory() as tmp:
            archive = os.path.join(tmp, "gtdb_genomes_reps_r232.tar.gz")
            members = {"GCA_052000001.1": NEW[:60_000], "GCF_000007125.2": pf.BACTERIUM[:60_000]}
            with tarfile.open(archive, "w:gz") as tar:
                for acc, seq in members.items():
                    path = fasta(os.path.join(tmp, f"{acc}_genomic.fna.gz"), [(f"{acc}_c1", seq)])
                    tar.add(path, f"database/{acc[:3]}/{acc[4:7]}/{acc}_genomic.fna.gz")
            out = os.path.join(tmp, "out")
            env = dict(os.environ, URL=f"file://{archive}", LOCK=os.path.join(tmp, "lock"))
            got = subprocess.run(["bash", script, out, "2"], env=env, capture_output=True, text=True)
            self.assertEqual(got.returncode, 0, got.stdout + got.stderr)
            zpath = os.path.join(out, R232.sketches)
            with zipfile.ZipFile(zpath) as z:
                names = [n for n in z.namelist() if n.endswith((".sig", ".sig.gz"))]
            sigs = ps._read_members((zpath, names))
            self.assertEqual(sorted(name for name, _m, _h in sigs), sorted(members))
            self.assertEqual({ps.accession_key(name) for name, _m, _h in sigs}, {"052000001", "000007125"})
            self.assertTrue(all(abs(m - 2 ** 64 / 1000) < 2 ** 64 / 1e6 and len(h) > 10 for _n, m, h in sigs))
            self.assertFalse(os.path.exists(os.path.join(out, "genomes")))  # unpacked genomes deleted
            got = subprocess.run(["bash", script, out], env=env, capture_output=True, text=True)
            self.assertIn("nothing to do", got.stdout)


if __name__ == "__main__":
    unittest.main()
