#!/usr/bin/env python3
"""Tests of protal's species groups (eukore/species_groups.py; since 2026-12-09, format 9): star groups of species
whose copies are 99% alike or more within a genus, 99.5% across genera of one family, over 100 shared loci, one kept
name a group (a model species, a RefSeq genome, never a crossed, isolate or named hybrid's name), species_pairs' keep
following them.

    python3 -m unittest discover -s tests -t tests
"""

import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from eukore import species_groups as sg  # noqa: E402

TAURUS, INDICUS, GAURUS, FRONTALIS, BISON, CROSS, BOS_SP = 9913, 9915, 9903, 30520, 9902, 30522, 1000
SCROFA, CEBIFRONS, VERRUCOSUS, OTHER = 9823, 58960, 30513, 2000
PIPERITA, AQUATICA = 34256, 190902
NAMES = {TAURUS: "Bos taurus", INDICUS: "Bos indicus", GAURUS: "Bos gaurus", FRONTALIS: "Bos frontalis",
         BISON: "Bison bonasus", CROSS: "Bos indicus x Bos taurus", BOS_SP: "Bos sp. X1", SCROFA: "Sus scrofa",
         CEBIFRONS: "Sus cebifrons", VERRUCOSUS: "Sus verrucosus", OTHER: "Hippopotamus amphibius",
         PIPERITA: "Mentha x piperita", AQUATICA: "Mentha aquatica"}


def pair(a, b, identity, rank="genus", loci=120):
    return dict(taxid_a=a, name_a=NAMES[a], taxid_b=b, name_b=NAMES[b], median_identity=identity, loci_shared=loci,
                shared_rank=rank, keep_accession="-", keep_name="-", note="-")


class GroupsTest(unittest.TestCase):
    def setUp(self):
        self.pairs = [
            pair(TAURUS, INDICUS, 99.6), pair(TAURUS, GAURUS, 99.2), pair(GAURUS, FRONTALIS, 99.4),
            pair(TAURUS, FRONTALIS, 99.3), pair(TAURUS, BISON, 99.6, "family"), pair(GAURUS, BISON, 99.3, "family"),
            pair(INDICUS, CROSS, 99.9), pair(TAURUS, BOS_SP, 99.9),
            pair(SCROFA, CEBIFRONS, 99.4), pair(CEBIFRONS, VERRUCOSUS, 99.1), pair(SCROFA, VERRUCOSUS, 98.5),
            pair(SCROFA, OTHER, 99.9, "order"), pair(SCROFA, BISON, 99.9, "genus", loci=80),
            pair(PIPERITA, AQUATICA, 99.8)]
        self.info = {TAURUS: dict(accession="GCA_1", fetched="GCF_1", tier="genome", loci=130),
                     INDICUS: dict(accession="GCA_2", fetched="GCF_2", tier="genome", loci=130),
                     GAURUS: dict(accession="GCA_3", fetched="GCA_3", tier="genome", loci=130, type_material="t"),
                     PIPERITA: dict(accession="GCA_4", fetched="GCF_4", tier="genome", loci=130),
                     AQUATICA: dict(accession="GCA_5", fetched="GCA_5", tier="draft", loci=100)}
        self.rows = sg.groups(self.pairs, self.info, model={TAURUS, SCROFA})
        self.by = {}
        for r in self.rows:
            self.by.setdefault(r["kept_name"], []).append(r["name"])

    def test_one_name_a_group(self):
        # cattle: B. taurus (a model species) kept, the others its members; Bison across genera at 99.5% or more; the
        # cross and the isolate never in a group (left out of the package, or dropped as twins)
        self.assertEqual(self.by["Bos taurus"][0], "Bos taurus")
        self.assertEqual(sorted(self.by["Bos taurus"][1:]), ["Bison bonasus", "Bos frontalis", "Bos gaurus",
                                                             "Bos indicus"])
        names = {r["name"] for r in self.rows}
        self.assertNotIn("Bos indicus x Bos taurus", names)
        self.assertNotIn("Bos sp. X1", names)
        kept = [r for r in self.rows if r["role"] == "kept"]
        self.assertEqual({r["name"] for r in kept}, {"Bos taurus", "Sus scrofa", "Mentha aquatica"})
        self.assertEqual(next(r for r in kept if r["name"] == "Bos taurus")["kept_by"], "a model species")

    def test_stars_not_chains(self):
        # S. verrucosus is 99.1% to S. cebifrons but 98.5% to S. scrofa: not in S. scrofa's group, and its one link
        # (cebifrons) taken: no group of its own; across families and under 100 loci: no link
        self.assertEqual(sorted(self.by["Sus scrofa"]), ["Sus cebifrons", "Sus scrofa"])
        self.assertNotIn("Sus verrucosus", {r["name"] for r in self.rows})
        self.assertNotIn("Hippopotamus amphibius", {r["name"] for r in self.rows})

    def test_named_hybrid_never_kept(self):
        # Mentha x piperita has the RefSeq genome, but a named hybrid is no kept name: M. aquatica kept
        self.assertEqual(sorted(self.by["Mentha aquatica"]), ["Mentha aquatica", "Mentha x piperita"])

    def test_pairs_keep_their_group(self):
        sg.harmonize(self.pairs, self.rows, self.info)
        gf = next(r for r in self.pairs if {r["taxid_a"], r["taxid_b"]} == {GAURUS, FRONTALIS})
        self.assertEqual((gf["keep_name"], gf["keep_accession"], gf["note"]), ("Bos taurus", "GCA_1", sg.NOTE))
        sv = next(r for r in self.pairs if {r["taxid_a"], r["taxid_b"]} == {SCROFA, VERRUCOSUS})
        self.assertEqual(sv["keep_name"], "-")  # not one group: the pair's own keep
        s = sg.summary(self.rows)
        self.assertEqual((s["groups"], s["species"], s["across_genera"]), (3, 9, 1))
        self.assertEqual(s["largest"][0], "Bos taurus (5)")


if __name__ == "__main__":
    unittest.main()
