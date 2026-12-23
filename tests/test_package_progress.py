#!/usr/bin/env python3
"""Tests of the package stage's reports (since 2026-11-11: a step of hours, the copies' vsearch checks, said nothing):
each step said when it begins and ends and while it runs (eukore_build.timed), and qc.check's loci searched reported
by a progress (util.Progress), its checks the same with or without one.

    python3 -m unittest discover -s tests -t tests
"""

import contextlib
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import types
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import eukore_build  # noqa: E402
from eukore import genomes, ncbi as ncbi_mod, qc, util  # noqa: E402
import fixtures as fx  # noqa: E402

YEAST, PARADOXUS, LACTIS = 4932, 27291, 28985


class TimedTest(unittest.TestCase):
    def test_a_step_is_said_begun_running_and_ended(self):
        said, stages = [], []
        usage = types.SimpleNamespace(line=lambda: "; 3 cores busy")
        opts = types.SimpleNamespace(report_minutes=1 / 60, usage=usage)  # a report every second
        with mock.patch.object(eukore_build, "say", said.append):
            with eukore_build.timed(stages, "BUSCO copies and their checks", opts):
                time.sleep(1.5)
        self.assertEqual(said[0], "package: BUSCO copies and their checks ..")
        self.assertEqual(said[1], "  BUSCO copies and their checks: 1s so far; 3 cores busy")
        self.assertRegex(said[-1], r"^package: BUSCO copies and their checks: took 1s; 3 cores busy$")
        self.assertEqual([s for s, _t in stages], ["BUSCO copies and their checks"])
        # without opts (a caller of before): said begun and ended, no reports while it runs
        said.clear()
        with mock.patch.object(eukore_build, "say", said.append):
            with eukore_build.timed(stages, "FCS-GX"):
                pass
        self.assertEqual(said, ["package: FCS-GX ..", "package: FCS-GX: took 0s"])
        # a step that fails: its reports stop, nothing more said
        said.clear()
        with mock.patch.object(eukore_build, "say", said.append), self.assertRaises(ValueError):
            with eukore_build.timed(stages, "organelle genes", opts):
                raise ValueError("x")
        self.assertEqual(said, ["package: organelle genes .."])


class CheckProgressTest(unittest.TestCase):
    def test_the_loci_searched_are_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
            vsearch = fx.vsearch(tmp)
            gene = fx.cds_of(fx.protein(3))
            other = fx.cds_of(fx.protein(4))
            copies = {("A", "L1"): gene, ("B", "L1"): gene, ("C", "L1"): gene,
                      ("A", "L2"): other, ("B", "L2"): other,
                      ("A", "L3"): gene}  # one species alone: not searched
            species = {"A": YEAST, "B": PARADOXUS, "C": LACTIS}
            said, made = [], []

            def progress(what, weights):
                made.append(weights)
                return util.Progress(what, weights, said.append, every=0, unit="")
            got = qc.check(copies, species, ncbi, vsearch, 1, progress=progress)
            self.assertEqual(got, qc.check(copies, species, ncbi, vsearch, 1))
            # each locus by its bases squared (since 2026-12-09: qc.weight; until then its copies squared)
            self.assertEqual(made, [[(3 * len(gene)) ** 2, (2 * len(other)) ** 2]])
            self.assertEqual(len(said), 2)
            self.assertRegex(said[-1], r"^  2/2 loci searched \(vsearch\) \(0 failed\), 0 left; took \d+s$")
            # no vsearch: no progress made
            made.clear()
            qc.check(copies, species, ncbi, None, 1, progress=progress)
            self.assertEqual(made, [])


class SearchesTest(unittest.TestCase):
    """qc.check's searches kept in a folder and shared with helper nodes (qc.searched_loci; since 2026-11-11)."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        tmp = self.tmp.name
        self.ncbi = ncbi_mod.Ncbi(fx.taxdump(os.path.join(tmp, "taxdump.tar.gz")))
        self.vsearch = fx.vsearch(tmp)
        self.root = os.path.join(tmp, "WORK", "qc")
        self.folder = os.path.join(self.root, "busco")
        genes = [fx.cds_of(fx.protein(s)) for s in (3, 4, 5)]
        self.copies = {(a, f"L{i}"): g for i, g in enumerate(genes) for a in "ABC"}
        self.copies[("C", "L2")] = genes[2][:-30] + "A" * 30  # a copy apart
        self.species = {"A": YEAST, "B": PARADOXUS, "C": LACTIS}
        self.alone = qc.check(self.copies, self.species, self.ncbi, self.vsearch, 1)

    def tearDown(self):
        self.tmp.cleanup()

    def check(self, helpers=None, vsearch=None, copies=None):
        return qc.check(copies or self.copies, self.species, self.ncbi, vsearch or self.vsearch, 1,
                        searches={"folder": self.folder, "helpers": helpers})

    def hits(self):
        return sorted(n for n in os.listdir(self.folder) if n.endswith(".hits.gz"))

    def test_kept_and_read_again(self):
        self.assertEqual(self.check(), self.alone)
        kept = self.hits()
        self.assertEqual(len(kept), 3)
        self.assertEqual(sorted(os.listdir(self.folder)), kept)  # no inputs, claims or listing left
        # read again, vsearch not run (a stand-in that fails)
        broken = fx.tool(self.tmp.name, "broken", "#!/bin/sh\nexit 3\n")
        # a killed helper's half-written hits removed, those another helper writes now not (since 2026-12-23)
        dead, live = (os.path.join(self.folder, f".node{i}-7.{kept[0]}.partial") for i in (1, 2))
        for path in (dead, live):
            with open(path, "w"):
                pass
        os.utime(dead, (1, 1))
        self.assertEqual(self.check(vsearch=broken), self.alone)
        self.assertEqual((os.path.exists(dead), os.path.exists(live)), (False, True))
        os.remove(live)
        # a locus whose copies changed is searched again, its old search removed
        changed = {**self.copies, ("B", "L1"): self.copies[("A", "L2")]}
        self.assertEqual(self.check(copies=changed), qc.check(changed, self.species, self.ncbi, self.vsearch, 1))
        now = self.hits()
        self.assertEqual(len(now), 3)
        self.assertEqual(len(set(now) & set(kept)), 2)

    def test_helpers_search_the_loci(self):
        searched, stopped = [], []

        def helpers(n):  # another node, through before this one claims any locus
            self.assertEqual(n, 3)
            listing = os.path.join(self.folder, "todo.tsv")
            with open(listing) as fh:
                weights = [int(line.split("\t")[1]) for line in fh]
            self.assertEqual(weights, sorted(weights, reverse=True))  # the largest first
            searched.append(qc.help_search(self.root, self.vsearch, 1, log=lambda _t: None))
            return lambda: stopped.append(True)
        self.assertEqual(self.check(helpers), self.alone)
        self.assertEqual((searched, stopped), ([3], [True]))
        self.assertEqual(len(self.hits()), 3)
        # nothing left: a helper started late ends at once
        self.assertEqual(qc.help_search(self.root, self.vsearch, 1, log=lambda _t: None), 0)
        # helpers not started (None): this node searches them all
        shutil.rmtree(self.folder)
        self.assertEqual(self.check(lambda n: None), self.alone)
        # the helper's command, another process: its claims its own
        shutil.rmtree(self.folder)
        runs = []

        def command(_n):
            runs.append(subprocess.run([sys.executable, "-m", "eukore.qc", "helper", self.root, "--vsearch",
                                        self.vsearch, "-t", "1"], cwd=os.path.dirname(HERE), capture_output=True,
                                       text=True, check=False))
            return None
        self.assertEqual(self.check(command), self.alone)
        self.assertEqual(runs[0].returncode, 0, runs[0].stderr)
        self.assertIn("3 loci searched here; none left", runs[0].stdout)

    def test_another_nodes_locus_awaited_and_a_dead_ones_taken_over(self):
        todo = [(f"L{i}", {a: self.copies[(a, f"L{i}")] for a in "ABC"}, None) for i in range(3)]
        os.makedirs(self.folder)
        bases = [qc.search_base(l, q) for l, q, _d in todo]
        live, dead = (qc.search_files(self.folder, b)[3] for b in bases[:2])
        for path in (live, dead):
            with open(path, "w") as fh:
                fh.write("othernode\t123\n")
        os.utime(dead, (time.time() - 3600,) * 2)  # its node dead: taken over

        def other_node():  # the live claim's node ends its search
            time.sleep(0.3)
            q, _d, hits, claim = qc.search_files(self.folder, bases[0])
            qc.write_inputs(self.folder, bases[0], todo[0][1])
            out = hits[:-3]
            util.vsearch_files(self.vsearch, q, q, out, qc.MIN_ID, 1, *qc.SEARCH_LIMITS, qc.SEARCH_OPTIONS)
            with open(out, "rb") as src, gzip.open(hits, "wb") as dst:
                dst.write(src.read())
            os.remove(claim)
        t = threading.Thread(target=other_node)
        t.start()
        said = []
        got = qc.searched_loci(todo, self.vsearch, 1, self.folder, poll=0.05,
                               progress=lambda w, ws: util.Progress(w, ws, said.append, every=0, unit=""))
        t.join()
        self.assertEqual(sorted(got), ["L0", "L1", "L2"])
        self.assertTrue(all(got.values()))
        self.assertIn("searched by other nodes", "".join(said))
        self.assertFalse(any(n.endswith(".claim") for n in os.listdir(self.folder)))

    def test_a_straggler_searched_here_too(self):
        # since 2026-11-15 (the audit's C1): a locus another node holds, its claim touched every few moments by its
        # heartbeat, is searched here too once this node has seen it held longer than STRAGGLER_MIN (until then the
        # claim's file time, its heartbeat's, never grew old); a window-screen part is never searched too
        todo = [(f"L{i}", {a: self.copies[(a, f"L{i}")] for a in "ABC"}, None) for i in range(2)]
        os.makedirs(self.folder)
        claim = qc.search_files(self.folder, qc.search_base(*todo[0][:2]))[3]
        with open(claim, "w") as fh:
            fh.write("othernode\t123\n")
        stop = threading.Event()

        def heartbeat():
            while not stop.wait(0.05):
                with contextlib.suppress(OSError):
                    os.utime(claim)
        t = threading.Thread(target=heartbeat, daemon=True)
        t.start()
        said = []
        try:
            with mock.patch.object(qc, "STRAGGLER_MIN", 0.3):
                got = qc.searched_loci(todo, self.vsearch, 1, self.folder, poll=0.05, log=said.append)
        finally:
            stop.set()
            t.join()
        self.assertEqual(sorted(got), ["L0", "L1"])
        self.assertTrue(got["L0"])
        self.assertTrue(any("held by othernode" in s and "searched here too" in s for s in said), said)
        self.assertFalse(qc.can_search_too(qc.MapParams(150)))
        self.assertFalse(qc.can_search_too(qc.UchimeParams()))
        self.assertTrue(qc.can_search_too(qc.DEFAULT))
        # since 2026-12-09: held twice its time here, at the pace of this node's own searches ([seconds, weight]), at
        # least STRAGGLER_MIN (until then twice this node's longest search, whatever the held one's weight) ...
        self.assertEqual(qc.straggler_after(10 ** 9, [0.0, 0]), qc.STRAGGLER_MIN)  # none searched here yet
        self.assertEqual(qc.straggler_after(10 ** 6, [600.0, 10 ** 5]), 2 * 6000)
        self.assertEqual(qc.straggler_after(10 ** 3, [600.0, 10 ** 5]), qc.STRAGGLER_MIN)
        # ... and the search here ends once the holder's hits are there, not at its own end
        base = qc.search_base(*todo[1][:2])
        hits = qc.search_files(self.folder, base)[2]
        slow = fx.tool(self.tmp.name, "slow", "#!/bin/sh\nexec sleep 60\n")

        def holder():
            time.sleep(0.3)
            with gzip.open(hits, "wt") as fh:
                fh.write("A\tB\t99.0\n")
        t = threading.Thread(target=holder)
        os.remove(hits)
        began = time.time()
        t.start()
        with mock.patch.object(qc, "STOP_POLL", 0.05):
            self.assertTrue(qc.search_too(self.folder, base, slow, 1, todo[1][1:]))
        t.join()
        self.assertLess(time.time() - began, 30)
        self.assertEqual(qc.read_hits(self.folder, base), [("A", "B", 99.0)])  # the holder's, not overwritten

    def test_the_build_starts_and_stops_its_helpers(self):
        said = []
        opts = types.SimpleNamespace(work=os.path.join(self.tmp.name, "WORK"), qc_helpers="false")
        with mock.patch.object(eukore_build, "say", said.append):
            searches = eukore_build.qc_searches(opts, "busco")
            self.assertEqual(searches["folder"], self.folder)
            self.assertIsNone(searches["helpers"](3))  # refused: this node alone
            self.assertIn("WARNING: the helpers were not started (exit 1", said[-1])
            # a command whose job squeue cannot tell: started for each search, stopped at its end (as before)
            opts = types.SimpleNamespace(work=os.path.join(self.tmp.name, "WORK"), qc_helpers="echo 4711")
            no_squeue = {"scancel": "/bin/scancel"}.get
            with mock.patch.object(eukore_build.shutil, "which", side_effect=no_squeue), \
                    mock.patch.object(eukore_build.subprocess, "run", wraps=subprocess.run) as run:
                stop = eukore_build.qc_searches(opts, "busco")["helpers"](3)
                self.assertIn("helpers: job 4711", said[-1])
                with mock.patch.object(eukore_build.subprocess, "run") as cancel:
                    stop()
                cancel.assert_called_once_with(["scancel", "4711"], capture_output=True, check=False)
                self.assertEqual(run.call_args_list[0].args[0], ["echo", "4711"])
            # SLURM's (since 2026-11-15): one array for every search while squeue has it, stopped by close()
            opts = types.SimpleNamespace(work=os.path.join(self.tmp.name, "WORK"), qc_helpers="echo 4712")
            calls, state, real_run = [], {"squeue": "RUNNING\n"}, subprocess.run

            def fake(cmd, **kw):
                calls.append(cmd[0])
                if cmd[0] == "squeue":
                    return subprocess.CompletedProcess(cmd, state.get("code", 0), state["squeue"], "")
                if cmd[0] == "scancel":
                    return subprocess.CompletedProcess(cmd, 0, "", "")
                return real_run(cmd, **kw)
            with mock.patch.object(eukore_build.shutil, "which", return_value="/bin/tool"), \
                    mock.patch.object(eukore_build.subprocess, "run", side_effect=fake):
                first = eukore_build.qc_searches(opts, "busco")["helpers"](3)
                second = eukore_build.qc_searches(opts, "rrna")["helpers"](5)
                self.assertEqual(calls, ["echo", "squeue"])  # submitted once; the second search found it running
                self.assertIn("the helpers of job 4712 take them", said[-1])
                first(), second()  # a search's end leaves the array to the next
                self.assertNotIn("scancel", calls)
                state.update(code=1, squeue="")  # squeue fails, the controller busy: no second array (2026-12-23)
                eukore_build.qc_searches(opts, "organelle")["helpers"](2)
                self.assertEqual(calls[-1], "squeue")
                state["code"] = 0
                state["squeue"] = ""  # its helpers idle too long: gone, submitted again for the next search
                eukore_build.qc_searches(opts, "organelle")["helpers"](2)
                self.assertEqual(calls[-2:], ["squeue", "echo"])
                eukore_build.helper_pool(opts).close()
                self.assertEqual(calls[-1], "scancel")
                self.assertTrue(os.path.isfile(os.path.join(opts.work, "qc", qc.STOP)))
                eukore_build.HelperPool(opts)  # the next final job's: an old stop removed
                self.assertFalse(os.path.isfile(os.path.join(opts.work, "qc", qc.STOP)))
        self.assertIsNone(eukore_build.qc_searches(types.SimpleNamespace(work="W", qc_helpers=None), "x")["helpers"])

    def test_a_helper_waits_for_the_next_search_and_stops(self):
        # since 2026-11-15: a helper with idle_for looks again for the final job's next searches, and stops at
        # WORK/qc/helpers.stop (or idle_for after its last search)
        root = os.path.join(self.tmp.name, "WORK", "qc")
        os.makedirs(root, exist_ok=True)
        began = time.time()
        self.assertEqual(qc.help_search(root, self.vsearch, 1, log=lambda _t: None, idle_for=0.3, poll=0.05), 0)
        self.assertGreaterEqual(time.time() - began, 0.3)
        with open(os.path.join(root, qc.STOP), "w"):
            pass
        began = time.time()
        self.assertEqual(qc.help_search(root, self.vsearch, 1, log=lambda _t: None, idle_for=60, poll=0.05), 0)
        self.assertLess(time.time() - began, 5)

    def test_a_helper_takes_the_folder_with_the_fewest_left_first(self):
        # since 2026-11-17: until then a folder's whole listing before the next folder, in their names' order (the
        # 2026-11-16 build's helpers at cmalign's 97 parts while the final job searched the rRNA checks' alone)
        root = os.path.join(self.tmp.name, "WORK2", "qc")
        genes = [fx.cds_of(fx.protein(s)) for s in range(3, 9)]

        def listed(kind, loci):  # a search's folder as qc.searched_loci leaves it for the helpers
            folder = os.path.join(root, kind)
            os.makedirs(folder)
            lines = []
            for locus, gene in loci:
                queries = {"A": gene, "B": gene}
                base = qc.search_base(locus, queries)
                qc.write_inputs(folder, base, queries)
                lines.append(qc.todo_line(base, qc.weight(queries)))
            with open(os.path.join(folder, "todo.tsv"), "w", newline="\n") as fh:
                fh.writelines(lines)

        def helped(refresh):
            shutil.rmtree(root, ignore_errors=True)
            listed("cmalign", [(f"long{i}", genes[i]) for i in range(3)])  # the first by name
            listed("rrna_own", [("short", genes[3])])
            said = []

            def log(text):
                said.append(text.split(".")[0])
                if len(said) == 2:  # while it searches the long one: the final job's next search
                    listed("rrna_screen", [("next", genes[4])])
            n = qc.help_search(root, self.vsearch, 1, log=log, refresh=refresh)
            self.assertEqual(n, 5)
            return said[:5]
        self.assertEqual(helped(0), ["short", "long0", "next", "long1", "long2"])
        # the folders looked at again every `refresh` seconds alone: the next search seen once those known are made
        self.assertEqual(helped(3600), ["short", "long0", "long1", "long2", "next"])
        # a search another node holds is left to it, the others made; none without its program (cmsearch's here)
        shutil.rmtree(root)
        listed("busco", [("held", genes[0]), ("free", genes[1])])
        held = qc.search_base("held", {"A": genes[0], "B": genes[0]})
        with genomes.claimed_file(qc.search_files(os.path.join(root, "busco"), held)[3]):
            got = qc.waiting(root, lambda params: self.vsearch)
            self.assertEqual([([e[0].split(".")[0] for e in free], [e[0].split(".")[0] for e in theirs])
                              for _folder, free, theirs in got], [(["free"], ["held"])])
            self.assertEqual(qc.help_search(root, self.vsearch, 1, log=lambda _t: None), 1)
        self.assertEqual(qc.waiting(root, lambda params: None), [(os.path.join(root, "busco"), [], [])])
        self.assertEqual(qc.help_search(root, self.vsearch, 1, log=lambda _t: None), 1)  # let go of: made now

    def test_a_large_locus_in_parts(self):
        # since 2026-11-15 (qc.split_todo): a locus of qc.PART_MIN queries or more searched in parts against its copies
        # (Shared), the parts' hits the whole search's
        rng = __import__("random").Random(4)
        base = fx.cds_of(fx.protein(7))
        seqs = {}
        for i in range(40):
            s = list(base)
            for j in rng.sample(range(len(s)), 3 + i % 7):
                s[j] = rng.choice("ACGT")
            seqs[f"G{i}"] = "".join(s)
        species = {a: (YEAST, PARADOXUS, LACTIS)[i % 3] for i, a in enumerate(seqs)}
        copies = {(a, "L0"): s for a, s in seqs.items()}
        whole = qc.check(copies, species, self.ncbi, self.vsearch, 1)
        with mock.patch.object(qc, "PART_MIN", 10):
            parts, locus_of = qc.split_todo([("L0", seqs, None)], nodes=3)
            self.assertEqual(len(parts), 4)  # 40 // 10, under 3 nodes' 9
            self.assertTrue(all(isinstance(db, qc.Shared) and len(db.seqs) == 40 for _n, _q, db in parts))
            self.assertEqual(set(locus_of.values()), {"L0"})
            split = qc.check(copies, species, self.ncbi, self.vsearch, 1,
                             searches={"folder": self.folder, "helpers": None, "nodes": 3})
            self.assertEqual(split, whole)
            self.assertEqual(len([n for n in os.listdir(self.folder) if n.endswith(".hits.gz")]), 4)
            # since 2026-12-09 the pass after the searches a locus a task, by a pool where the hits are kept files
            # (its tasks reading them, sent the species' lineages alone): the same results, the species pairs' too,
            # one species left out after the searches
            two = {**copies, **{(a, "L1"): s[30:] for a, s in seqs.items()}}  # two loci: two tasks

            def run(threads, searches=None):
                found = {}
                got = qc.check(two, species, self.ncbi, self.vsearch, threads, searches=searches, pairs=found,
                               drop=lambda _p: {LACTIS})
                return got, {k: list(v) for k, v in found["identities"].pairs().items()}, found["loci"], \
                    found["dropped"]
            alone = run(1)
            self.assertTrue(alone[1] and alone[3] == {LACTIS})
            with mock.patch.object(util, "forked_pool", wraps=util.forked_pool) as pool:
                self.assertEqual(run(2, {"folder": self.folder, "helpers": None, "nodes": 3}), alone)
            self.assertEqual(pool.call_args.args, (2,))
        sub = qc.lineages(self.ncbi, {str(YEAST)})  # a taxid as text too: groups.classify reads it as a number
        self.assertEqual((sub.rank_ids(YEAST), qc.clade_key(sub, str(YEAST))),
                         (self.ncbi.rank_ids(YEAST), qc.clade_key(self.ncbi, str(YEAST))))
        small, _ = qc.split_todo([("L1", dict(list(seqs.items())[:5]), None)], nodes=3)
        self.assertEqual(small[0][0], "L1")  # a small locus searched whole, its kept search unchanged
        # since 2026-12-09 a search weighs its queries' bases times its database's, each sequence's up to CHECK_BASES
        # (qc.weight; until then its queries squared): a part of 10 against 40 before a whole locus of 15, the
        # heaviest first in todo.tsv (the helpers' order) as here
        self.assertEqual(qc.weight(parts[0][1], parts[0][2]), qc.bases(parts[0][1]) * qc.bases(seqs))
        self.assertEqual(qc.weight({"a": "A" * 6000, "b": "A" * 100}), 5100 ** 2)
        listed, folder = [], os.path.join(self.root, "order")

        def helpers(_n):
            with open(os.path.join(folder, "todo.tsv")) as fh:
                listed.extend(line.split(".")[0] for line in fh)
        fifteen = dict(list(seqs.items())[:15])
        got = qc.searched_loci([("whole", fifteen, None), parts[0]], self.vsearch, 1, folder, helpers=helpers)
        self.assertEqual(listed, ["L0_1", "whole"])
        self.assertEqual(sorted(got), ["L0~1", "whole"])

    def test_the_nodes_searching(self):
        # this node and its helpers (--qc_tasks; a guess where only --qc_helpers is given): the rRNA searches' parts
        def nodes(**kw):
            return eukore_build.qc_searches(types.SimpleNamespace(work="W", **kw), "rrna")["nodes"]
        self.assertEqual(nodes(qc_helpers=None), 1)
        self.assertEqual(nodes(qc_helpers=None, qc_tasks=8), 1)  # no helpers started
        self.assertEqual(nodes(qc_helpers="bash eukore.sh qc", qc_tasks=12), 13)
        self.assertEqual(nodes(qc_helpers="bash eukore.sh qc", qc_tasks=0), 1 + eukore_build.QC_TASKS_GUESS)


if __name__ == "__main__":
    unittest.main()
