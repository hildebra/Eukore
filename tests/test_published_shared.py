#!/usr/bin/env python3
"""Tests of the package stage's single-node steps spread out (since 2026-11-12): the published reads' annotation in
fixed batches every run on the WORK shares by claims (eukore_build.annotate_published: an array's tasks, then the
final job), its done batches a line each in one file a process; the 18S types of each species by a pool of
processes (rrna.species_types), the pairs the q-gram lemma rules out not aligned (rrna.types_of's two filters), the
types the same.

    python3 -m unittest discover -s tests -t tests
"""

import collections
import concurrent.futures
import os
import random
import sys
import tempfile
import threading
import time
import types
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np  # noqa: E402

import eukore_build  # noqa: E402
from eukore import rrna  # noqa: E402
import fixtures as fx  # noqa: E402


def mutate(seq, rate, rng):
    out = []
    for c in seq:
        r = rng.random()
        if r < rate / 3:
            continue  # a deletion
        if r < 2 * rate / 3:
            out.append(rng.choice("ACGT"))  # an insertion
        out.append(rng.choice("ACGT".replace(c, "")) if rate / 3 * 2 <= r < rate else c)
    return "".join(out)


def types_before(exons):
    """types_of as it was until 2026-11-12: every pair aligned."""
    reps, out = [], {}
    for seq, _n in sorted(collections.Counter(exons).items(), key=lambda kv: (-kv[1], -len(kv[0]), kv[0])):
        for i, rep in enumerate(reps):
            if rrna.identity(seq, rep) >= rrna.SAME_TYPE:
                out[seq] = i + 1
                break
        else:
            reps.append(seq)
            out[seq] = len(reps)
    return out


class TypesTest(unittest.TestCase):
    def setUp(self):
        rng = random.Random(7)
        bases = ["".join(rng.choice("ACGT") for _ in range(rng.randint(300, 600))) for _ in range(4)]
        # around the 99% line: copies 0-3% apart, some cut short (identity over the shorter)
        self.seqs = []
        for b in bases:
            for _ in range(25):
                s = mutate(b, rng.choice([0, 0.003, 0.008, 0.01, 0.012, 0.02, 0.03]), rng)
                self.seqs.append(s[rng.randint(0, 30):] if rng.random() < 0.2 else s)

    def test_the_filters_never_rule_out_a_pair_that_reaches_it(self):
        # each pair typed alone, the first the type: the second its type's exactly where identity says so
        aligned, real = [], rrna.identity

        def counted(a, b):
            aligned.append((a, b))
            return real(a, b)
        same = {(a, b): real(b, a) >= rrna.SAME_TYPE for a in self.seqs[:40] for b in self.seqs[:40] if a != b}
        with mock.patch.object(rrna, "identity", counted):
            for (a, b), reaches in same.items():
                self.assertEqual(rrna.types_of({a: 2, b: 1})[b] == 1, reaches, (a, b))
        # most pairs of other types ruled out before they are aligned
        others = sum(1 for reaches in same.values() if not reaches)
        self.assertLess(sum(1 for b, a in aligned if not same[(a, b)]), others / 4)
        self.assertEqual([rrna.max_edits(m, 0.99) for m in (50, 99, 100, 101, 1800)], [0, 0, 1, 1, 18])
        # the second filter's sets: a q-gram held three times (two further copies) and those holding another base
        # apart; the bits counted alike without numpy 2's bitwise_count
        bits, more, copies, other = rrna.gram_set("ACGTACGTACGT" + "N" + "ACGTACGT")
        self.assertEqual((int(rrna._popcount(bits)), more.tolist(), copies.tolist(), other), (4, [0x1B1B], [2], 8))
        rows = np.random.default_rng(3).integers(0, 2 ** 63, (5, 1024), dtype=np.uint64)
        self.assertEqual(rrna._popcount(rows).tolist(), rrna._byte_bits(rows).tolist())
        with mock.patch.object(rrna, "_popcount", rrna._byte_bits):
            self.assertEqual(rrna.types_of(self.seqs), types_before(self.seqs))

    def test_the_same_types_on_random_inputs(self):
        # since 2026-12-09 the second filter against many types at once, TYPE_CHUNK at a time: near-identical copies,
        # ties (as many copies, as long), copies cut short, Ns and lower case, empty and very short sequences, the
        # first match beyond the first chunk; typed as with every pair aligned
        for seed in range(4):
            rng = random.Random(seed)
            base = "".join(rng.choice("ACGT") for _ in range(rng.randint(150, 400)))
            seqs = []
            for _ in range(70):
                s = mutate(base, rng.choice([0, 0.004, 0.007, 0.01, 0.013, 0.02]), rng)
                if rng.random() < 0.2:
                    s = s[rng.randint(0, 40):] if rng.random() < 0.5 else s[:len(s) - rng.randint(1, 40)]
                if rng.random() < 0.05:
                    s = s.lower()
                if rng.random() < 0.05:
                    s = s[:30] + "N" * rng.randint(1, 5) + s[35:]
                seqs += [s] * rng.choice([1, 1, 1, 2, 3])
            seqs += ["", "ACG", "ACGTACG", base[:12], base[:12]]
            for chunk in (rrna.TYPE_CHUNK, 2):
                with mock.patch.object(rrna, "TYPE_CHUNK", chunk):
                    self.assertEqual(rrna.types_of(seqs), types_before(seqs), (seed, chunk))

    def test_the_types_are_the_same(self):
        self.assertEqual(rrna.types_of(self.seqs), types_before(self.seqs))
        a, b, c = "ACGT" * 30, "ACGT" * 29 + "ACGA", "TTTT" * 30
        self.assertEqual(rrna.types_of([a, a, b, c]), {a: 1, b: 1, c: 2})

    def test_the_first_filter_against_every_type_at_once(self):
        # since 2026-11-12 (later): the 4-gram lemma against every type at once (short_grams) rules a pair out before
        # the 8-gram filter and identity; an assembly's error-rich copies (each its own type), Ns, lower case and fragments
        # typed as every pair aligned
        rng = random.Random(11)
        base = "".join(rng.choice("ACGT") for _ in range(500))
        rich = [mutate(base, 0.02, rng) for _ in range(60)]
        odd = [s.lower() if i % 7 == 0 else s[:200] + "NN" + s[202:] if i % 5 == 0 else s[50:250] if i % 4 == 0
               else s for i, s in enumerate(self.seqs)] + ["", "ACG"]
        for seqs in (rich, odd, rich + self.seqs):
            self.assertEqual(rrna.types_of(seqs), types_before(seqs))
        self.assertEqual(len(set(rrna.types_of(rich).values())), 60)
        counts, other = rrna.short_grams("ACGTnACGTA")
        self.assertEqual((int(counts.sum()), other), (3, 4))  # ACGT, CGTA... the four holding n apart
        self.assertEqual(int(counts[0b00011011]), 2)  # ACGT twice
        self.assertEqual((int(rrna.short_grams("ACG")[0].sum()), rrna.short_grams("ACG")[1]), (0, 0))

    def test_species_typed_by_a_pool(self):
        parts = {1: self.seqs[:50], 2: self.seqs[50:], 3: [self.seqs[0]], 4: [self.seqs[1]] * 3}
        one = rrna.species_types(parts, 1)
        self.assertEqual(one, rrna.species_types(parts, 3))
        self.assertEqual(one[1], types_before(self.seqs[:50]))
        self.assertEqual(one[4], {self.seqs[1]: 1})
        # since 2026-12-09 checks run at once type a group of the same 18S (each as often) once, whatever its order:
        # the screen's genome as its species, a group of two checks typed by the first, the other waiting
        typed, real = [], rrna.timed_types

        def counted(counts):
            typed.append(sum(counts.values()))
            return real(counts)
        genomes = {"g1": list(reversed(self.seqs[:50])), "g2": self.seqs[50:] + [self.seqs[0]], "g3": self.seqs[:50]}
        shared = rrna.Typings()
        said = []
        with mock.patch.object(rrna, "timed_types", counted):
            self.assertEqual(rrna.species_types(parts, 1, typings=shared), one)
            self.assertEqual(rrna.species_types(genomes, 1, said.append, "genome", shared),
                             rrna.species_types(genomes, 1))
        self.assertEqual(typed[:3], [50, 50, 51])  # g1 and g3 as species 1: g2 alone typed again
        self.assertEqual(said, ["  rRNA 99% types of 2 of 3 genome groups (100 18S): as another check typed them"])
        # a check whose typing fails: the check waiting for its group told, not left waiting
        started, failing = threading.Event(), rrna.Typings()

        def fails(counts):
            started.set()
            time.sleep(0.2)
            raise OSError("no memory")
        with mock.patch.object(rrna, "timed_types", fails), concurrent.futures.ThreadPoolExecutor(1) as other:
            first = other.submit(rrna.species_types, {1: self.seqs[:50]}, 1, None, "species", failing)
            self.assertTrue(started.wait(10))
            with self.assertRaisesRegex(OSError, "no memory"):
                rrna.species_types({"g": self.seqs[:50]}, 1, None, "genome", failing)
            self.assertRaises(OSError, first.result)


BARRNAP = """#!/bin/sh
echo "$$" >> "$(dirname "$0")/calls.txt"
echo '##gff-version 3'
"""
AUDIT = eukore_build.audit_mod.audit_text((0, 200, [], ["no_rrna"], (0, 0)))  # a 200-base read's without rRNA


class Threads(concurrent.futures.ThreadPoolExecutor):
    """util.process_pool's stand-in: no processes started (seconds a run)."""
    def __init__(self, workers):
        super().__init__(workers)
        self.size = workers


IN_THREADS = mock.patch.object(eukore_build.util, "process_pool", Threads)


class SharedBatchesTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = os.path.join(self.tmp.name, "WORK")
        self.barrnap = fx.tool(self.tmp.name, "barrnap", BARRNAP)
        rng = random.Random(3)
        self.reads = [(f"EUK_{i}", "".join(rng.choice("ACGT") for _ in range(200)), 4932, "EUKARYOME", "species",
                       "-") for i in range(5)]
        self.opts = types.SimpleNamespace(work=self.work, threads=1, report_minutes=10,
                                          usage=types.SimpleNamespace(line=lambda: ""))
        self.patches = [mock.patch.object(eukore_build, "PUBLISHED_BATCH", 2),
                        mock.patch.object(eukore_build, "PUBLISHED_POLL", 0.05),
                        mock.patch.object(eukore_build.rrna, "itsx_groups", return_value="all"),
                        mock.patch.object(eukore_build.shutil, "which",
                                          side_effect=lambda t: self.barrnap if t == "barrnap" else None),
                        mock.patch.object(eukore_build, "say", lambda _t: None)]
        for p in self.patches:
            p.start()
        self.folder = os.path.join(self.work, "published")
        self.batches = eukore_build.published_batches(self.reads, None)

    def tearDown(self):
        for p in self.patches:
            p.stop()
        self.tmp.cleanup()

    def calls(self):
        path = os.path.join(self.tmp.name, "calls.txt")
        if not os.path.exists(path):
            return 0
        with open(path) as fh:
            return len(fh.read().split())

    def claim(self, key, age=0):
        os.makedirs(self.folder, exist_ok=True)
        path = os.path.join(self.folder, f".{key}.claim")
        with open(path, "w") as fh:
            fh.write("othernode\t123\n")
        os.utime(path, (time.time() - age,) * 2)
        return path

    def test_batches_fixed_for_every_run(self):
        self.assertEqual([len(b) for _k, b in self.batches], [2, 2, 1])
        self.assertEqual(self.batches, eukore_build.published_batches(list(reversed(self.reads)), None))

    def test_an_array_task_leaves_the_batches_others_hold_and_the_final_job_awaits_them(self):
        first = self.batches[0][0]
        other = self.claim(first)  # another live run's
        known, unread = eukore_build.annotate_published(self.opts, self.reads, None, wait=False)
        self.assertEqual((len(known), unread, self.calls()), (3, set(), 2))
        self.assertTrue(os.path.exists(other))

        def other_run():  # its batch annotated, its lines and its done mark written, its claim removed
            time.sleep(0.3)
            with open(os.path.join(self.folder, eukore_build.published_file()[:-4] + ".othernode-123.tsv"), "w") as fh:
                fh.writelines(f"{n}\t-\tf\t+\t{eukore_build.read_digest(s)}\t{AUDIT}\n"
                              for n, s, _t in self.batches[0][1])
            with open(os.path.join(self.folder, "done.othernode-123.txt"), "w") as fh:
                fh.write(first + "\n")
            os.remove(other)
        t = threading.Thread(target=other_run)
        t.start()
        known, unread = eukore_build.annotate_published(self.opts, self.reads, None, wait=True)
        t.join()
        self.assertEqual((len(known), unread, self.calls()), (5, set(), 2))  # none annotated twice
        names = sorted(os.listdir(self.folder))
        self.assertFalse([n for n in names if n.endswith(".claim")])
        self.assertEqual(len(names), 4)  # a regions file and a done file a process: no file a batch
        # all known: a rerun annotates nothing
        self.assertEqual(eukore_build.annotate_published(self.opts, self.reads, None)[0].keys(), known.keys())
        self.assertEqual(self.calls(), 2)

    def test_a_dead_runs_batch_taken_over(self):
        self.claim(self.batches[1][0], age=3600)
        known, unread = eukore_build.annotate_published(self.opts, self.reads, None, wait=True)
        self.assertEqual((len(known), unread, self.calls()), (5, set(), 3))
        self.assertEqual(eukore_build.published_done(self.folder), {k: 1 for k, _b in self.batches})

    def lines(self, change):
        """The regions files' lines rewritten, each by change (None: gone)."""
        for name in os.listdir(self.folder):
            if name.startswith("regions."):
                with open(os.path.join(self.folder, name)) as fh:
                    kept = [change(line) for line in fh]
                with open(os.path.join(self.folder, name), "w", newline="\n") as fh:
                    fh.writelines(line for line in kept if line)

    @IN_THREADS
    def test_a_done_batch_without_a_line_is_not_done(self):
        # since 2026-12-23: a done batch's read whose line was lost or cut went into the package as an 18S of its whole
        # length, on the strand it came in, in this package and in every later one
        eukore_build.annotate_published(self.opts, self.reads, None)
        lost, cut = self.batches[0][1][0][0], self.batches[2][1][0][0]
        path = os.path.join(self.folder, next(n for n in os.listdir(self.folder) if n.startswith("regions.")))

        def damage():  # one read's line lost, the other's the file's last, killed within its audit's last number
            with open(path) as fh:
                lines = sorted((s for s in fh if not s.startswith(lost + "\t")), key=lambda s: s.startswith(cut + "\t"))
            with open(path, "w", newline="\n") as fh:
                fh.write("".join(lines)[:-1])  # a whole line but for its end
        damage()
        known, unread = eukore_build.annotate_published(self.opts, self.reads, None)
        self.assertEqual((len(known), unread, self.calls()), (5, set(), 3 + 2))
        self.assertEqual({known[n][4].split("|")[0] for n in (lost, cut)}, {AUDIT.split("|")[0]})
        self.assertEqual(eukore_build.published_done(self.folder)[self.batches[0][0]], 2)
        # still without a line after their batches (written nowhere): left out, said; never a default 18S
        damage()
        said, whole = [], eukore_build._annotate_batch
        with mock.patch.object(eukore_build, "say", said.append), \
                mock.patch.object(eukore_build, "_annotate_batch", lambda *args: ({}, whole(*args)[1])):
            known, unread = eukore_build.annotate_published(self.opts, self.reads, None)
        self.assertEqual((len(known), unread), (3, {lost, cut}))
        self.assertIn("2 reads left out of this package", said[-1])

    @IN_THREADS
    def test_an_older_audit_is_made_again_alone(self):
        # since 2026-12-23: a read audited by an older AUDIT_RECORD was audited by each package stage, in one process
        # and kept nowhere; its regions (ITSx, most of the time) stay, its batch shared as any other
        eukore_build.annotate_published(self.opts, self.reads, None)
        self.lines(lambda s: "\t".join(s.split("\t")[:5] + ["1|0|200||no_rrna\n"]).replace("\t-\tf", "\t18S:0-200\tf"))
        said = []
        with mock.patch.object(eukore_build, "say", said.append):
            known, unread = eukore_build.annotate_published(self.opts, self.reads, None)
        self.assertIn("published reads: 0 to annotate (barrnap, ITSx), 5 to audit again, 3 batches", said[0])
        self.assertEqual((len(known), unread, self.calls()), (5, set(), 3))  # barrnap not run again
        self.assertEqual({(line[0], line[4]) for line in known.values()}, {("18S:0-200", AUDIT.replace("no_rrna", ""))})
        eukore_build.annotate_published(self.opts, self.reads, None)
        self.assertEqual({n for n in eukore_build.published_done(self.folder).values()}, {2})  # kept: not made again

    @IN_THREADS
    def test_regions_without_itsx_not_taken_with_it(self):
        # since 2026-12-23: a run without ITSx kept barrnap's borders under the name of a run with it
        eukore_build.annotate_published(self.opts, self.reads, None)
        with mock.patch.object(eukore_build.shutil, "which", side_effect=lambda t: "/x/" + t):
            self.assertEqual(eukore_build.published_file(), eukore_build.PUBLISHED_REGIONS)  # those kept stay good
            self.assertEqual(eukore_build.published_known(self.folder, self.reads), {})
            self.assertFalse({k for k, _b in self.batches} & {
                k for k, _b in eukore_build.published_batches(self.reads, None)})

    def test_a_failed_batch_left_out(self):
        fx.tool(self.tmp.name, "barrnap", "#!/bin/sh\nexit 3\n")
        known, unread = eukore_build.annotate_published(self.opts, self.reads, None, wait=True)
        self.assertEqual((len(known), len(unread)), (0, 5))  # every batch failed, none awaited for ever


if __name__ == "__main__":
    unittest.main()
