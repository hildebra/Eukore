#!/usr/bin/env python3
"""Tests of the prokaryote screen's GTDB releases and whole contigs (since 2026-12-09; eukore/prokaryote_screen.py,
eukore/protal_sketch.py, tools/gtdb_sketches.sh) with small stand-in sketches: two releases indexed together (a genome
in both once, from the newer release's sketch, with the newest metadata; r232's read from a YACHT index, read_yacht),
the fetch going on where a release's sketches are not served or a host's page comes in their place (removed, and left
out of the index), a genome's contigs screened (a bacterium's of either release flagged, a eukaryote's not, one
holding a copy with introns never), each genome's screen kept and made again under another index, the flagged
contigs' whole spans in protal's gene positions (the sketch made again with them), and the sketches made from GTDB's
genomes by the tool. Those needing sourmash are skipped without it. Since 2026-12-20 the marker screen too
(eukore/prokaryote_markers.py, a stand-in DIAMOND): its reference of one representative a genus, its rule's passes and
thresholds, the contigs searched, each genome's hits kept, its rows joined with the k-mer rule's, the batches shared
with the helper nodes.

    python3 -m unittest discover -s tests -t tests
"""

import collections
import functools
import gzip
import importlib.util
import io
import itertools
import json
import os
import shutil
import struct
import subprocess
import sys
import tarfile
import tempfile
import unittest
import zipfile
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from eukore import genomes, organelle, prokaryote_markers as pm, prokaryote_screen as ps, protal_sketch, qc  # noqa: E402
import fixtures  # noqa: E402
import test_protal_fixes as pf  # noqa: E402
from test_shared_pass import thread_pool  # noqa: E402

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


def yacht_index(sketches, scaled=50, bucket_bits=4, seed=42):
    """A YACHT run index (format 1, laid out as YACHT's rust/src/format.rs writes it) of sketches [(name, hashes)]
    -> its bytes. 8-byte entries where the hashes' bits above the buckets' fit 32, else 16."""
    n_rows = len(sketches)
    rows = {}
    for r, (_name, hashes) in enumerate(sketches):
        for h in sorted(set(int(h) for h in hashes)):
            rows.setdefault(h, []).append(r)
    key_shift = max(max(rows).bit_length() - bucket_bits, 0)
    key64 = key_shift > 32
    sets, entries, per_bucket = {}, [], [0] * (1 << bucket_bits)
    for h in sorted(rows):
        held = tuple(rows[h])
        val = held[0] if len(held) == 1 else n_rows + sets.setdefault(held, len(sets))
        entries.append((h & ((1 << key_shift) - 1), val))
        per_bucket[h >> key_shift] += 1
    weights = collections.Counter(tuple(rows[h]) for h in rows if len(rows[h]) > 1)
    names = [n.encode() for n, _h in sketches]
    unique = [sum(1 for h in rows if rows[h] == [r]) for r in range(n_rows)]
    set_list = sorted(sets, key=sets.get)
    parts = dict(
        sizes=struct.pack(f"<{n_rows}I", *[len(set(map(int, h))) for _n, h in sketches]),
        unique=struct.pack(f"<{n_rows}I", *unique),
        name_offsets=struct.pack(f"<{n_rows + 1}Q", *itertools.accumulate([0] + [len(n) for n in names])),
        name_bytes=b"".join(names),
        dir=struct.pack(f"<{len(per_bucket) + 1}I", *itertools.accumulate([0] + per_bucket)),
        entries=b"".join(struct.pack("<QII", k, v, 0) if key64 else struct.pack("<II", k, v) for k, v in entries),
        set_offsets=struct.pack(f"<{len(set_list) + 1}Q", *itertools.accumulate([0] + [len(s) for s in set_list])),
        set_members=struct.pack(f"<{sum(map(len, set_list))}I", *[r for s in set_list for r in s]),
        set_weights=struct.pack(f"<{len(set_list)}I", *[weights[s] for s in set_list]))
    body, at = b"", {}
    for name, data in parts.items():
        body += b"\0" * (-(256 + len(body)) % 64)
        at[name] = 256 + len(body)
        body += data
    head = ps.YACHT_MAGIC + struct.pack("<II", ps.YACHT_VERSION, ps.YACHT_FLAGS["key64"] if key64 else 0)
    head += struct.pack("<8Q", 31, scaled, n_rows, len(entries), len(set_list), sum(map(len, set_list)), bucket_bits,
                        key_shift) + b"\0" * 32
    head += struct.pack("<12Q", at["sizes"], at["unique"], at["name_offsets"], at["name_bytes"],
                        len(parts["name_bytes"]), at["dir"], at["entries"], at["set_offsets"], at["set_members"],
                        at["set_weights"], 256 + len(body), seed)
    return head + b"\0" * (256 - len(head)) + body


def write_yacht(path, sketches, compress=zipfile.ZIP_STORED, **how):
    """A YACHT database's zip (its index stored, beside a manifest, as YACHT's) of sketches [(name, hashes)]."""
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("db/db_processed_manifest.tsv", "organism_name\n" + "".join(f"{n}\n" for n, _h in sketches),
                   compress_type=zipfile.ZIP_DEFLATED)
        z.writestr("db/db_index.yidx", yacht_index(sketches, **how), compress_type=compress)


def write_release(src_dir, release):
    """A release's stand-in sketches and bacterial metadata in SOURCES/prokaryote_screen/: r226's sourmash's
    signatures, r232's YACHT's index of them (as RELEASES names)."""
    folder = ps.folder_of(src_dir)
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, release.sketches)
    sigs = [(name, pf.signature(name, seq)) for name, seq in SKETCHES[release]]
    if release is R232:
        write_yacht(path, [(name, sig[0]["signatures"][0]["mins"]) for name, sig in sigs])
    else:
        with zipfile.ZipFile(path, "w") as z:
            for i, (_name, sig) in enumerate(sigs):
                z.writestr(f"signatures/{i}.sig.gz", gzip.compress(json.dumps(sig).encode()))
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
        # r232's: YACHT's index on Zenodo (sourmash publishes no r232)
        self.assertEqual((R232.sketches, R232.sketches_url),
                         ("gtdb-rs232-reps.k31_0.995_pretrained.zip", "https://zenodo.org/api/records/23818260/files/"
                          "gtdb-rs232-reps.k31_0.995_pretrained.zip/content"))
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


class TestYacht(unittest.TestCase):
    """YACHT's index read back genome by genome (read_yacht), without sourmash: a genome's own hashes, hashes two or
    three genomes share, empty buckets, both entry widths, chunks that cut buckets and shared sets."""
    GENOMES = [("GCA_000000001.1 Alpha bacterium", [5, 9, 1 << 33, (1 << 34) + 7, 70]),
               ("GCA_000000002.1 Beta bacterium", [9, 11, (1 << 35) + 1, (1 << 34) + 7]),
               ("GCF_000000003.2 Gamma archaeon", [11, 9, 3 << 34, (1 << 35) + 1])]

    def test_read_back(self):
        want = [(n, ps.max_hash_of(50), sorted(set(h))) for n, h in self.GENOMES]
        with tempfile.TemporaryDirectory() as tmp:
            for bucket_bits in (4, 2):  # hashes under 2**36: keys of 32 bits (8-byte entries), of 34 (16-byte)
                path = os.path.join(tmp, f"bits{bucket_bits}.zip")
                write_yacht(path, self.GENOMES, bucket_bits=bucket_bits)
                for chunk in (ps.YACHT_CHUNK, 1, 3):
                    with mock.patch.object(ps, "YACHT_CHUNK", chunk):
                        got = [(n, m, h.tolist()) for n, m, h in ps.release_sketches(path)]
                    self.assertEqual(got, want, (bucket_bits, chunk))
                    self.assertTrue(all(h.dtype == np.uint64 for _n, _m, h in ps.read_yacht(path)))
            self.assertIsNone(ps.unreadable(path))

    def test_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            for what, how in {"another seed": dict(seed=7), "compressed": dict(compress=zipfile.ZIP_DEFLATED),
                              "another k": dict(ksize=21)}.items():
                path = os.path.join(tmp, "y.zip")
                if what == "another k":  # the header's k: its first count
                    data = bytearray(yacht_index(self.GENOMES))
                    data[16:24] = struct.pack("<Q", 21)
                    with zipfile.ZipFile(path, "w") as z:
                        z.writestr("db/db_index.yidx", bytes(data))
                else:
                    write_yacht(path, self.GENOMES, **how)
                self.assertIn("cannot be read", ps.unreadable(path) or "", what)
                with self.assertRaises(ValueError):
                    list(ps.read_yacht(path))
            # a genome's hashes other than its count: a damaged index
            data = bytearray(yacht_index(self.GENOMES))
            at = struct.unpack_from("<Q", data, 112)[0]  # SIZES
            data[at:at + 4] = struct.pack("<I", 6)
            with zipfile.ZipFile(path, "w") as z:
                z.writestr("db/db_index.yidx", bytes(data))
            with self.assertRaises(ValueError):
                list(ps.read_yacht(path))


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
        self.assertIn("1 genomes screened here, 0 by other nodes, 0 kept", "\n".join(said))
        summary = ps.contig_summary(rows)
        self.assertEqual((summary["contigs"], summary["genomes"], summary["bases"], summary["by_release"],
                          summary["spliced_kept"]), (2, 1, 110_000, {"232.0": 1, "226.0": 1}, 1))
        # kept: not screened again
        with mock.patch.object(ps, "screen_contigs", side_effect=AssertionError("screened again")):
            said.clear()
            self.assertEqual(ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 1, said.append), rows)
        self.assertIn("0 genomes screened here, 0 by other nodes, 1 kept", "\n".join(said))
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

    def test_shared_with_helpers(self):
        # since 2026-12-09 the genomes are shared with the helper nodes (qc.write_pass), each under its claim: a genome
        # a helper holds is awaited, its rows read from its screen; the pass taken back at the end
        import pickle  # noqa: PLC0415
        import threading  # noqa: PLC0415
        from eukore import qc  # noqa: PLC0415
        mine = ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 1, quiet)
        cache = ps.contig_cache(self.work, "GX")
        os.remove(cache)
        folder = os.path.join(self.work, "qc", "prokaryote_contigs_pass")
        held = genomes.claim_file(ps.contig_claim(self.work, "GX"))  # a helper's
        shared, taken_back, said = [], [], []

        def helper():  # the helper's screen ends: its file written, its claim let go
            key = ps.contig_key(self.idx.state, self.path, set())
            ps.write_contig_cache(cache, key, ps.screen_contigs(self.path, self.idx, (), "GX"))
            os.remove(held)

        def share(run, args, items):
            path = qc.write_pass(folder, run, args, items)
            with open(path, "rb") as fh:
                shared.append((run, args, pickle.load(fh)["items"]))
            threading.Timer(0.3, helper).start()
            return lambda: (qc.end_pass(folder), taken_back.append(1))
        with mock.patch.object(qc, "PASS_POLL", 0.1):
            rows = ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 1, said.append, share=share)
        self.assertEqual(rows, mine)
        # awaited, not screened here (taken as the helper's, or as kept where its file came between two looks)
        self.assertIn("0 genomes screened here, ", "\n".join(said))
        self.assertEqual((shared[0][0], shared[0][1]), ("eukore.prokaryote_screen:screen_genome_contigs", ()))
        self.assertEqual(shared[0][2], [(os.path.abspath(self.work), "GX", os.path.abspath(self.path),
                                         os.path.abspath(self.src))])
        self.assertEqual(taken_back, [1])
        self.assertFalse(os.path.exists(os.path.join(folder, qc.PASS)))
        # a helper's part (qc.help_pass, the task by its name): the genome screened there, then kept here
        os.remove(cache)
        path = qc.write_pass(folder, *shared[0])
        self.assertEqual(qc.help_pass(path, 1, said.append), (1, True))
        said.clear()
        self.assertEqual(ps.screen_all_contigs(self.work, [("GX", self.path)], self.src, 1, said.append), mine)
        self.assertIn("0 genomes screened here, 0 by other nodes, 1 kept", "\n".join(said))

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


# The marker screen's stand-in GTDB (r232's file names): its species representatives' marker proteins, one genome a
# genus chosen (MYCO, not MYCO_TWIN of its genus, nor NOT_REP, which is no representative and has no proteins)
MYCO, MYCO_TWIN, NOT_REP = "RS_GCF_000000010.1", "RS_GCF_000000020.1", "GB_GCA_000000005.1"
RHIZO, ENTERO, BACI, ARCH = "RS_GCF_000000030.1", "RS_GCF_000000040.1", "RS_GCF_000000050.1", "GB_GCA_000000060.1"
CYANO = "RS_GCF_000000080.1"
LINEAGES = {MYCO: "d__Bacteria;p__Bacillota;c__Bacilli;o__Mycoplasmatales;f__Mycoplasmataceae;g__Spiroplasma;s__S a",
            MYCO_TWIN: "d__Bacteria;p__Bacillota;c__Bacilli;o__Mycoplasmatales;f__Mycoplasmataceae;g__Spiroplasma;s__S b",
            NOT_REP: "d__Bacteria;p__Bacillota;c__Bacilli;o__Mycoplasmatales;f__Mycoplasmataceae;g__Spiroplasma;s__S c",
            RHIZO: TAXONOMY + "s__Brucella melitensis",
            ENTERO: "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__E;g__Escherichia;s__E",
            BACI: "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus x",
            CYANO: "d__Bacteria;p__Cyanobacteriota;c__Cyanobacteriia;o__Cyanobacteriales;f__N;g__Nostoc;s__Nostoc x",
            ARCH: "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__M;g__Methanobrevibacter;"
                  "s__M x"}
MARKERS = {"bac120": ["TIGR00001", "TIGR00002", "PF00003.1", "PF00004.2"], "ar53": ["PF00005.3"]}
REPS = {"bac120": [MYCO, MYCO_TWIN, RHIZO, ENTERO, BACI, CYANO], "ar53": [ARCH]}


def marker_protein(acc, marker):
    """A genome's protein of a marker: 120 amino acids of its own."""
    return fixtures.protein(int(acc.split("_")[2].split(".")[0]) * 100 + sum(map(ord, marker)))


def write_markers(src_dir):
    """The stand-in GTDB's marker genes (its two packed files, faa and fna members, proteins ending in *) and its
    metadata (gtdb_representative) in SOURCES/prokaryote_screen/, as prokaryote_markers.reference_files names them."""
    folder = ps.folder_of(src_dir)
    os.makedirs(folder, exist_ok=True)
    for (s, markers), (name, _url) in zip(MARKERS.items(), pm.source_files()):
        with tarfile.open(os.path.join(folder, name), "w:gz") as tar:
            for marker in markers:
                for part, text in (("fna", ">x\nACGT\n"),
                                   ("faa", "".join(f">{a}\n{marker_protein(a, marker)}*\n" for a in REPS[s]))):
                    data = text.encode()
                    info = tarfile.TarInfo(f"{name[:-7]}/{part}/{marker}.{part}")
                    info.size = len(data)
                    tar.addfile(info, io.BytesIO(data))
    for s, name in zip(MARKERS, pm.RELEASE.metadata):
        with gzip.open(os.path.join(folder, name), "wt") as fh:
            fh.write("accession\tgtdb_representative\tgtdb_taxonomy\tncbi_genome_category\n")
            for acc in ([NOT_REP] if s == "bac120" else []) + REPS[s]:
                fh.write(f"{acc}\t{'f' if acc == NOT_REP else 't'}\t{LINEAGES[acc]}\tnone\n")


def coding(acc, marker, half=False):
    """A genome's marker gene as a contig holds it (whole, or its first half alone)."""
    p = marker_protein(acc, marker)
    return fixtures.cds_of(p[:len(p) // 2] if half else p)


filler = pf.seq_of  # random bases (n, seed)


# a host's genome: a symbiont's contigs (two of 3 and 2 Mycoplasmatales markers, whole: pass 1; one of a whole and a
# half: pass 2), the host's own (4 markers of 4 orders, whole; a Mycoplasmatales marker whole beside two halves of
# others), an organelle the organelle pass found (3 Enterobacterales markers), and contigs not searched: a titled
# mitochondrion, one too large (MAX_CONTIG patched to 30 kb), one too short
B, A = "bac120", "ar53"
MARKER_CONTIGS = [
    ("sym1 a symbiont", filler(2000, 1) + coding(MYCO, "TIGR00001") + filler(800, 2) + coding(MYCO, "TIGR00002")
     + filler(800, 3) + coding(MYCO, "PF00003.1") + filler(2000, 4)),
    ("sym2", filler(1500, 5) + coding(MYCO, "PF00004.2") + filler(900, 6) + coding(MYCO, "TIGR00001") + filler(1500, 7)),
    ("sym3", filler(1200, 8) + coding(MYCO, "TIGR00002") + filler(700, 9) + coding(MYCO, "PF00003.1", half=True)
     + filler(1200, 10)),
    ("host1", filler(3000, 11) + coding(RHIZO, "TIGR00001") + filler(3000, 12) + coding(ENTERO, "TIGR00002")
     + filler(3000, 13) + coding(BACI, "PF00003.1") + filler(3000, 14) + coding(ARCH, "PF00005.3") + filler(3000, 15)),
    ("host2", filler(2000, 16) + coding(MYCO, "PF00004.2") + filler(2000, 17) + coding(RHIZO, "TIGR00002", half=True)
     + filler(2000, 18) + coding(BACI, "TIGR00001", half=True) + filler(2000, 19)),
    ("cand1", filler(1000, 20) + coding(ENTERO, "TIGR00001") + coding(ENTERO, "PF00003.1")
     + coding(ENTERO, "PF00004.2") + filler(1000, 21)),
    ("mt1 mitochondrion, complete genome", coding(MYCO, "TIGR00001") + coding(MYCO, "TIGR00002")
     + coding(MYCO, "PF00004.2") + filler(2000, 22)),
    ("big1", filler(30_000, 23) + coding(MYCO, "TIGR00001") + coding(MYCO, "TIGR00002") + coding(MYCO, "PF00004.2")),
    ("short1", coding(MYCO, "TIGR00001")[:600]),
]
SEARCHED = ["sym1", "sym2", "sym3", "host1", "host2", "cand1"]


@mock.patch.object(pm, "MAX_CONTIG", 30_000)
class TestMarkers(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.src, self.work = os.path.join(self.tmp.name, "src"), os.path.join(self.tmp.name, "work")
        self.bin = os.path.join(self.tmp.name, "bin")
        os.makedirs(self.bin)
        self.diamond = fixtures.diamond(self.bin)
        self.calls = functools.partial(fixtures.diamond_calls, self.bin)
        write_markers(self.src)
        with open(os.path.join(self.tmp.name, "GX.fna"), "w") as fh:  # a plain FASTA (gzipped ones: the k-mer tests)
            fh.writelines(f">{name}\n" + "".join(seq[i:i + 70] + "\n" for i in range(0, len(seq), 70))
                          for name, seq in MARKER_CONTIGS)
        self.path = fh.name

    def tearDown(self):
        self.tmp.cleanup()

    def test_reference(self):
        said = []
        state = pm.reference(self.src, self.diamond, 1, said.append)
        # one representative a genus: the Spiroplasma's first representative, not its twin nor the genome that is none
        self.assertEqual((state["genomes"], state["orders"], state["proteins"], state["release"]), (6, 6, 21, "232.0"))
        self.assertEqual(state["plastid_orders"], ["o__Cyanobacteriales"])
        with open(os.path.join(ps.folder_of(self.src), pm.REFERENCE)) as fh:  # the stand-in's database: its FASTA
            text = fh.read()
        self.assertIn(f">o__Mycoplasmatales|{MYCO}|TIGR00001\n{marker_protein(MYCO, 'TIGR00001')}\n", text)
        self.assertIn(f">o__Methanobacteriales|{ARCH}|PF00005.3\n", text)
        self.assertNotIn(MYCO_TWIN, text)
        self.assertNotIn("*", text)
        self.assertEqual(self.calls(), {"makedb": 1, "blastx": 0})
        # kept: made once for its files
        self.assertEqual(pm.reference(self.src, self.diamond, 1, said.append), state)
        self.assertEqual(self.calls()["makedb"], 1)
        # one without its plastids' orders (made before 2026-12-23): made again, its key (the kept hits') the same
        with open(os.path.join(ps.folder_of(self.src), pm.REFERENCE_STATE), "w") as fh:
            json.dump({k: v for k, v in state.items() if k != "plastid_orders"}, fh)
        self.assertEqual(pm.reference(self.src, self.diamond, 1, said.append), state)
        self.assertEqual(self.calls()["makedb"], 2)
        # another release's metadata (another size): made again
        meta = os.path.join(ps.folder_of(self.src), pm.RELEASE.metadata[1])
        with gzip.open(meta, "at") as fh:
            fh.write(f"GB_GCA_000000070.1\tf\t{LINEAGES[ARCH]}\tnone\n")
        self.assertEqual(pm.reference(self.src, self.diamond, 1, said.append)["genomes"], 6)
        self.assertEqual(self.calls()["makedb"], 3)
        # a marker file missing: no reference, no screen (said why)
        os.remove(os.path.join(ps.folder_of(self.src), pm.source_files()[1][0]))
        self.assertIsNone(pm.reference(self.src, self.diamond, 1, said.append))
        found, why = pm.screen_all(self.work, [("GX", self.path)], self.src, 1, said.append, diamond=self.diamond)
        self.assertIsNone(found)
        self.assertIn("no GTDB marker genes", why)

    def test_rule(self):
        def hits(contig, bases, *orders, aligned=120):
            return [(contig, bases, aligned, 120, o, "m", 70.0) for o in orders]
        found = (hits("a", 200_000, "o__X", "o__X")             # pass 1: 2 whole hits, 1 a 100 kb
                 + hits("b", 200_001, "o__X", "o__X")           # too sparse for pass 1; pass 2: all in a resident order
                 + hits("c", 5_000, "o__X", "o__X", "o__Y", "o__Y")  # half of its whole hits: pass 1, X before Y
                 + hits("d", 5_000, "o__X", "o__X", "o__Y", "o__Z", "o__Z")  # X holds under half
                 + hits("e", 5_000, "o__X") + hits("e", 5_000, "o__Y", aligned=60)  # pass 2: whole hits half its hits
                 + hits("f", 5_000, "o__X") + hits("f", 5_000, "o__Y", "o__Y", aligned=60)  # whole under half
                 + hits("g", 5_000, "o__X") + hits("g", 5_000, "o__X", "o__X", aligned=59)  # under 60 aa not counted
                 + hits("h", 5_000, "o__Y", "o__Y", "o__Y")      # pass 1 (X found on a and c: resident; Y on h alone)
                 + hits("i", 5_000, "o__Y", aligned=95)           # no whole hit: none
                 + hits("j", 5_000, "o__Y", "o__Y")               # pass 1: Y resident too
                 + hits("k", 500_000, "o__X", "o__X", "o__Y"))    # whole hits of two resident orders: not pass 2's
        by_1 = {"a": ("o__X", 2, 2, 1), "c": ("o__X", 4, 2, 1), "h": ("o__Y", 3, 3, 1), "j": ("o__Y", 2, 2, 1)}
        self.assertEqual(pm.rule(found), dict(by_1, b=("o__X", 2, 2, 2), e=("o__X", 2, 1, 2), g=("o__X", 1, 1, 2)))
        # an organelle the organelle pass found: its hits counted nowhere (X then on a alone: b, e and g not resident)
        self.assertEqual(pm.rule(found, exempt={"c"}), {k: v for k, v in by_1.items() if k != "c"})
        # the eukaryote's own (a copy with introns on it) and the plastids' orders open no pass 2
        self.assertEqual(pm.rule(found, own={"c"}), by_1)
        self.assertEqual(pm.rule(found, plastid_orders=["o__X"]), by_1)

    def test_screen_all(self):
        said = []
        found, state = pm.screen_all(self.work, [("GX", self.path)], self.src, 1, said.append, diamond=self.diamond)
        hits, contigs, bases = found["GX"]
        # the organelle titled, the contig of MAX_CONTIG or more and the one under MIN_CONTIG not searched
        self.assertEqual(contigs, len(SEARCHED))
        self.assertEqual(bases, sum(len(s) for n, s in MARKER_CONTIGS if n.split()[0] in SEARCHED))
        self.assertEqual(sorted({h[0] for h in hits}), sorted(SEARCHED))
        self.assertIn("1 to search", "\n".join(said))
        self.assertEqual(self.calls(), {"makedb": 1, "blastx": 1})
        # the rule applied as the rows are made: the symbiont's contigs, the host's not; the organelle the organelle
        # pass found (its file's seqids) left out
        self.assertEqual(pm.organelle_contigs(self.work, "GX"), set())
        folder = os.path.join(self.work, "organelle", "assembly")
        os.makedirs(folder)
        with open(os.path.join(folder, "GX.tsv"), "w") as fh:
            fh.write("#searched\tx\n" + "\t".join(organelle.ASSEMBLY_COLUMNS) + "\n"
                     + "\t".join("cand1" if c == "seqid" else "-" for c in organelle.ASSEMBLY_COLUMNS) + "\n")
        self.assertEqual(pm.organelle_contigs(self.work, "GX"), {"cand1"})

        def flagged(rows):
            return {r["contig"]: (r["marker_order"], r["marker_hits"], r["marker_whole"], r["marker_pass"], r["rule"])
                    for r in rows if r["flagged"] == "t"}
        rows = pm.merge(None, found, exempt_of=functools.partial(pm.organelle_contigs, self.work), genomes=["GX"])
        self.assertEqual(flagged(rows), {"sym1": ("o__Mycoplasmatales", "3", "3", "1", "markers"),
                                         "sym2": ("o__Mycoplasmatales", "2", "2", "1", "markers"),
                                         "sym3": ("o__Mycoplasmatales", "2", "1", "2", "markers")})
        self.assertTrue(all(list(r) == list(pm.TABLE_COLUMNS) for r in rows))
        self.assertEqual({(r["hashes"], r["share"], r["gtdb_accession"]) for r in rows}, {("-", "-", "-")})
        self.assertEqual(flagged(pm.merge(None, found))["cand1"][0], "o__Enterobacterales")  # not exempt: taken
        # a plastid in two contigs the organelle pass does not know: taken, the host's gene of plastid origin not
        plastid = [(c, 9000, 120, 120, "o__Cyanobacteriales", m, 80.0)
                   for c, m in (("pt1", "a"), ("pt1", "b"), ("pt2", "c"), ("pt2", "d"), ("chr1", "e"))]
        self.assertEqual(sorted(flagged(pm.merge(None, {"GP": (plastid, 3, 27_000)}, state=state))), ["pt1", "pt2"])
        # joined with the k-mer rule's rows: a contig both flag, one the k-mer rule lists unflagged, one a copy with
        # introns keeps (the marker rule's columns said, not flagged; sym1 alone opens no pass 2 for sym3)
        kmer = [dict(dict.fromkeys(ps.CONTIG_COLUMNS, "-"), accession="GX", contig=c, length=n, hashes=40,
                     prokaryote_hashes=p, top_hashes=p, share=p / 40, flagged=f, spliced="f")
                for c, n, p, f in (("sym1", 9000, 30, "t"), ("host1", 21000, 1, "f"))]
        rows = pm.merge(kmer, found, spliced_of=lambda _a: {"sym2"}, genomes=["GX", "GY"])
        self.assertEqual(flagged(rows), {"sym1": ("o__Mycoplasmatales", "3", "3", "1", "gtdb_kmers,markers"),
                                         "cand1": ("o__Enterobacterales", "3", "3", "1", "markers")})
        by = {r["contig"]: r for r in rows}
        self.assertEqual((by["sym2"]["flagged"], by["sym2"]["spliced"], by["sym2"]["marker_pass"], by["sym2"]["rule"]),
                         ("f", "t", "1", "-"))
        self.assertEqual((by["host1"]["rule"], by["host1"]["marker_order"], by["cand1"]["hashes"], by["cand1"]["share"]),
                         ("-", "-", "-", "0.0"))
        self.assertEqual([r["contig"] for r in rows], ["sym1", "host1", "cand1", "sym2"])  # k-mer rows first
        summary = ps.contig_summary(rows)
        self.assertEqual((summary["contigs"], summary["contigs_with_hits"], summary["by_rule"], summary["spliced_kept"]),
                         (2, 2, {"gtdb_kmers,markers": 1, "markers": 1}, 0))
        marker = pm.summary(rows, found, state)
        self.assertEqual((marker["contigs"], marker["also_kmers"], marker["by_pass"], marker["spliced_kept"],
                          marker["genomes_searched"], marker["rules"]["version"]),
                         (2, 1, {"1": 2}, 1, 1, pm.RULE_VERSION))
        self.assertEqual(pm.screened(["GX", "GY"], True, found, state, rows),
                         [dict(accession="GX", kmer_screen="t", marker_screen=str(pm.RULE_VERSION),
                               marker_release="232.0", contigs_searched="6", bases_searched=str(bases),
                               flagged_kmers="1", flagged_markers="2"),
                          dict(accession="GY", kmer_screen="t", marker_screen="-", marker_release="-",
                               contigs_searched="-", bases_searched="-", flagged_kmers="0", flagged_markers="-")])
        # copies with introns on contigs a GTDB genome holds: an isolate's is a prokaryote's all the same (as the copy
        # screen's kind_of has it), by both rules and for pass 2 (sym3), a MAG's the eukaryote's own
        kmer = [dict(kmer[0], contig=c, flagged="f", spliced="t", gtdb_category=of)
                for c, of in (("sym2", "isolate"), ("host1", "derived from metagenome"))]
        rows = pm.merge(kmer, found, spliced_of=lambda _a: {"sym2", "host1"}, genomes=["GX"])
        self.assertEqual({c: r[-1] for c, r in flagged(rows).items()},
                         {"sym1": "markers", "sym2": "gtdb_kmers,markers", "sym3": "markers", "cand1": "markers"})
        self.assertEqual([r["spliced"] for r in rows if r["contig"] == "sym2"], ["t"])
        self.assertEqual((ps.contig_summary(rows)["spliced_kept"], pm.summary(rows, found, state)["spliced_kept"]),
                         (1, 0))
        # kept: neither the reference made nor the genome searched again
        said.clear()
        self.assertEqual(pm.screen_all(self.work, [("GX", self.path)], self.src, 1, said.append,
                                       diamond=os.path.join(self.bin, "no_such_diamond")), (found, state))
        self.assertIn("1 kept, 0 to search", "\n".join(said))
        # another assembly in its place (another size): searched again
        with open(self.path, "a") as fh:
            fh.write(">sym4\n" + filler(1000, 30) + coding(MYCO, "TIGR00001") + coding(MYCO, "TIGR00002") + "\n")
        again, _s = pm.screen_all(self.work, [("GX", self.path)], self.src, 1, quiet, diamond=self.diamond)
        self.assertEqual((again["GX"][1], self.calls()), (7, {"makedb": 1, "blastx": 2}))
        # DIAMOND failing: said, the genome left out, searched by the next run
        os.remove(pm.cache_path(self.work, "GX"))
        broken = fixtures.tool(self.bin, "broken", "#!/bin/sh\necho no >&2\nexit 3\n")
        said.clear()
        got, _s = pm.screen_all(self.work, [("GX", self.path)], self.src, 1, said.append, diamond=broken)
        self.assertEqual(got, {})
        self.assertTrue(any("1 genomes not searched" in s for s in said), said)

    def test_batches(self):
        todo = [("A", "a.fna.gz"), ("B", "b.fna"), ("C", "c.fna"), ("D", "d.fna.gz")]
        # by query bases (a gzipped file's size times GZ_RATIO), the largest first, one over the limit alone
        with mock.patch.object(pm, "GZ_RATIO", 2):
            self.assertEqual(pm.batches(todo, [30, 50, 15, 5], most=60),
                             [[("A", "a.fna.gz")], [("B", "b.fna")], [("C", "c.fna"), ("D", "d.fna.gz")]])
        self.assertEqual(pm.block_size(4e9), 0.25)
        self.assertEqual(pm.block_size(24e9), 2.0)
        self.assertEqual(pm.block_size(200e9), 4.0)

    def test_shared_with_helpers(self):
        # the batches shared with the helper nodes (qc.write_pass, a batch at a time on each: at_once 1); this node's
        # own share in a pool of one; a helper's part (qc.help_pass, the task by its name) kept for this node. The pools
        # of threads: a worker forkserver starts (Python 3.14's default) would not see the patched MAX_CONTIG
        import pickle  # noqa: PLC0415
        mine, _s = pm.screen_all(self.work, [("GX", self.path)], self.src, 1, quiet, diamond=self.diamond)
        os.remove(pm.cache_path(self.work, "GX"))
        folder = os.path.join(self.work, "qc", "prokaryote_markers_pass")
        shared, taken_back = [], []

        def share(run, args, items, at_once=None):
            path = qc.write_pass(folder, run, args, items, at_once)
            with open(path, "rb") as fh:
                shared.append(pickle.load(fh))
            return lambda: (qc.end_pass(folder), taken_back.append(1))
        with mock.patch.object(qc, "PASS_POLL", 0.1), mock.patch.object(pm.util, "process_pool", thread_pool):
            found, _s = pm.screen_all(self.work, [("GX", self.path)], self.src, 1, quiet, diamond=self.diamond,
                                      share=share)
        self.assertEqual((found, taken_back), (mine, [1]))
        got = shared[0]
        self.assertEqual((got["run"], got["args"], got["at_once"], len(got["items"])),
                         ("eukore.prokaryote_markers:search_batch", (), 1, 1))
        work, database, diamond, threads, _name, part = got["items"][0]
        self.assertEqual((work, diamond, threads, [(a, p) for a, p, _k in part]),
                         (os.path.abspath(self.work), self.diamond, None, [("GX", os.path.abspath(self.path))]))
        os.remove(pm.cache_path(self.work, "GX"))
        path = qc.write_pass(folder, got["run"], got["args"], got["items"], got["at_once"])
        with mock.patch.object(qc.util, "process_pool", thread_pool):
            self.assertEqual(qc.help_pass(path, 4, quiet), (1, True))
        said = []
        self.assertEqual(pm.screen_all(self.work, [("GX", self.path)], self.src, 1, said.append,
                                       diamond=self.diamond)[0], mine)
        self.assertIn("1 kept, 0 to search", "\n".join(said))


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
            zpath = os.path.join(out, "gtdb-rs232-reps.k31.sig.zip")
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
