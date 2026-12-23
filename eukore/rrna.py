"""Eukore's rRNA (since 2026-11-05; from protal's genome_18s.py and rdna_freeze.py, made complete and KSGP-free): every
18S span and complete rDNA operon of the build's genomes and of the published long reads (EUKARYOME 2.1, ROD v1.2),
labelled by NCBI taxid, checked without any KSGP.

- A genome's units: windows around conserved 18S sites (SEEDS) reaching DOWN bases past them on the 18S's strand;
  barrnap (--kingdom euk) finds the 18S, 5.8S, 28S and 5S; an 18S cut by introns is one span. A unit is the 18S span's
  start to its 28S's end, uncut (protal cut its records at 8,191 bases), with its 5.8S; ITSx gives the ITS1/5.8S/ITS2
  borders and the 28S's start where installed. A 5S in the same block (within GAP_5S of the 28S's end or of the 18S's
  start, on either strand, as in some fungi's and protists' repeats) extends the extraction's unit and is one of its
  regions (copy_numbers.tsv counts it); a 5S elsewhere in the genome is not taken. Since 2026-11-20 the record is the
  unit's 18S to its 28S, the spacer's 5S left out (unit_core). `lsu_complete`: barrnap's 28S hit is not partial.
- Published records: ROD's operon variants by their own NCBI taxid; EUKARYOME's long reads by their species name
  matched to NCBI's names and synonyms (else their genus's), its compromised-quality ids left out. Their regions as a
  genome's units'.
- Checks, each a column (a record failing one is kept and flagged): ambiguous bases, the longest homopolymer, the 99%
  18S type within its species, and own_species: a genome's 18S types against every other source's 18S (vsearch),
  agreeing to the family or deeper with its NCBI lineage (t); FOREIGN_ID or more like another class' or phylum's,
  its own clade's 18S MARGIN farther and the other clade's other species holding it (f, a contaminant's rDNA: the
  18S' own rule, verdict(), since 2026-11-10: a lone lineage's 18S, 98% like another class', is not); else
  undecided (-); a published read's (since 2026-11-10) against the genomes' 18S alone (f: a misnamed read, a
  contaminant's operon in ROD's assembly).
"""

import array
import collections
import concurrent.futures
import hashlib
import os
import random
import re
import subprocess
import tempfile
import threading
import time

import numpy as np

from . import util, versions
from .copies import revcomp  # IUPAC's codes too (the copies' and the records' one table)

MOTIFS = ("GTGCCAGCAGCCGCGGTAA", "AAACTTAAAGGAATTGACGG", "GGTGGTGCATGGCCGTTCTTAGTT")  # 18S ~570, ~1,140, ~1,200
SEED = 12
UP = 3000           # a window's bases before a seed on its 18S's strand
DOWN = 15000        # and after it: the whole 28S (human's ends ~9.5 kb past the 18S's start) and an inline 5S
MAX_INTRON = 1500   # an 18S cut by introns: pieces this close are one span
MIN_LEN = 1200      # an 18S span this long at least
# an 18S of more bases is no one 18S (since 2026-11-13): a run of 18S-like pieces each within MAX_INTRON of the next,
# chained by joined into one "18S" of up to 847 kb, or a published read whose regions were not found (EUKARYOME's
# 32,759-base ones), taken whole. Not typed, searched or screened (one such query held a vsearch part an hour, its
# alignments' cost the product of the lengths), and low: flag too_long. A real 18S, its group I introns too, is
# 1.6-5 kb; a long read's "18S" with no 5.8S found 6-9 kb (MAX_ITS1's note)
MAX_SSU_LEN = 10000
# joined's limits (since 2026-11-13; until then pieces each within MAX_INTRON of the next were one span whatever their
# number, a run of 18S-like hits one "18S" of up to 847 kb): a span takes a piece only while the pieces' shares of the
# model add up to JOIN_SHARE at most (one molecule's pieces, cut by introns, cover it about once; a little overlap
# allowed) and the span stays within MAX_SSU_LEN (an 18S) or MAX_LSU_SPAN (a 28S: ~3.4-5.5 kb, its introns too)
JOIN_SHARE = 1.3
MAX_LSU_SPAN = 15000
# the saved extractions' 18S records of joined pieces extracted again from their own sequence with these limits
# (resplit): the step rrna_join's MAJOR (versions.STEPS)
JOIN_RECORD = versions.major("rrna_join")
MAX_ITS = 3000      # the 5.8S's end to the 28S: at most (EUKARYOME 2.1's longest by barrnap: 2,551, Phaeocystis)
# the 18S's end to the 5.8S: at most (since 2026-11-10; until then MAX_ITS: of EUKARYOME 2.1's long reads 24 have an
# ITS1 of 3,030-4,272 by barrnap, opossum 3.1 kb, fungus gnats 3.1 kb, Trinematidae 3.4-3.8 kb, Ceramium 3.0 kb,
# Mougeotia 4.3 kb, and were no unit: each an "18S" record of its whole 6-9 kb; Pinaceae's 15 there are 1.8-2.8 kb).
# Not more: an 18S whose own 5.8S is not found must not reach the next unit's, a 28S and an 18S further on
MAX_ITS1 = 4500
GAP_5S = 3000       # an inline 5S: this close to the unit's ends
SAME_TYPE = 0.99
NEAR = 0.5
FOREIGN_ID = 97.0
RELATED = 90.0      # an 18S this like a copy: of its clade's relatives that hold it (qc.verdict's related; 2026-11-10)
# the 18S' own rule (verdict; since 2026-11-10, the simulation on EUKARYOME's species-labelled reads of that day)
OWN_RANKS = ("family", "order", "class")  # a record's own clade: the deepest of them another holder is of
MARGIN = 2.0        # another clade's only where its own clade's best is this far under the top
SHARED_ID = 99.5    # one sequence in two clades: a lone lineage's another phylum's at this or more
WITH_INTRONS = "%s|with_introns"  # own_species' name of a record's 18S span beside its exons
OWN_SEARCH = (0.8, 32, 256)  # own_species' vsearch: identity, --maxaccepts, --maxrejects
PREFIX = 1000       # a published read's first bases: its 18S, for the own-species pool
ITSX_FIELD = re.compile(r"(SSU|ITS1|5\.8S|ITS2|LSU): (\d+)-(\d+)")
# ITSx 1.1.3 without both of the 5.8S's ends still writes ITS1 and ITS2, their inner borders guessed (an ITS2 45
# bases after the 5.8S start where it found no end: Arabidopsis with set T, Blastocystis, 2026-11-06)
ITSX_58_PROBLEM = re.compile(r"5\.8S: (No start|No end|Not found|Overlap SSU|Overlap LSU)")
RECORD_COLUMNS = ("record", "kind", "taxid", "species_taxid", "accession", "source", "regions", "length",
                  "lsu_complete", "ambiguous", "homopolymer", "type", "own_species", "screen", "label_from",
                  "contig", "start", "end", "strand", "contig_edge", "introns", "gaps", "confidence", "flags",
                  # since 2026-11-09 (format 6): the other clade's species its 18S is shared with (qc.verdict); the
                  # SSU model its 18S scores best by (regions.ssu_models: eukarya, else bacteria or archaea: not a
                  # nucleus' 18S; - unscored)
                  "cross", "ssu_model",
                  # since 2026-11-14 (format 7): a published record's file (EUKARYOME_long, EUKARYOME_SSU) and its own
                  # label (its source's), its longest telomere repeat; every record's rank, NCBI and EUKARYOME
                  # lineages (package.lineages); what the audit cut off a published record (audit.py, chimeras.py)
                  "via", "source_label", "telomere", "rank", "ncbi_lineage", "eukaryome_lineage", "eukaryome_match",
                  "trimmed")
GAP_MIN = 10        # a run of Ns this long: an assembly gap (or a read's)
EDGE = 1000         # a genome's record this close to its contig's end: maybe cut, or joined to another sequence
MAX_AMBIGUOUS = 0.005
HOMOPOLYMER = 36

SEEDS = sorted({s[i:i + SEED] for m in MOTIFS for s in (m, revcomp(m)) for i in range(len(m) - SEED + 1)})
FORWARD = {m[i:i + SEED] for m in MOTIFS for i in range(len(m) - SEED + 1)}


class BarrnapError(RuntimeError):
    pass


class ItsxError(RuntimeError):
    pass


def check_itsx(itsx, threads=2):
    """Why ITSx cannot be used (it fails on a short sequence, every profile set searched), or None."""
    try:
        run_itsx(["ACGTTGCA" * 40], itsx, threads)
    except (ItsxError, OSError) as e:
        return str(e)
    return None


def barrnap_gff(barrnap, fasta, threads=1, kingdom="euk"):
    """barrnap's GFF of a FASTA (written by barrnap_fasta), ALPHABET_GUARD's lines left out."""
    command = [barrnap, "--kingdom", kingdom, "--threads", str(threads), "--quiet", fasta]
    run = subprocess.run(command, capture_output=True, text=True, check=False)
    if run.returncode != 0:
        raise BarrnapError(f"barrnap failed (exit {run.returncode}): {run.stderr.strip()[-200:]}")
    return "".join(line for line in run.stdout.splitlines(keepends=True) if not line.startswith(ALPHABET_GUARD + "\t"))


# nhmmer (barrnap's search) guesses its target's alphabet from the start of the FASTA's first sequence (HMMER's Easel)
# and stops ("Unable to guess alphabet for target sequence database file") where that start lacks a base: a window at
# a chromosome's end, its first thousands of bases the telomere's repeat. Since 2026-11-12 (until then a genome's
# windows went in their contigs' order: every backfilled genome of 2026-11-11 failed so, Eupithecia's (TTAGG)n, its
# first window's first 4,000 bases with no G): the first sequence whose start holds each base (GUESS_SHARE of it at
# least) goes first, the others in their order; where none does, ALPHABET_GUARD before them all (a random sequence of
# all four, no rRNA's: barrnap_gff drops its lines).
GUESS_BASES = 4000
GUESS_SHARE = 0.05
ALPHABET_GUARD = "eukore_alphabet_guard"
_GUARD_RNG = random.Random(ALPHABET_GUARD)
_GUARD_SEQUENCE = "".join(_GUARD_RNG.choice("ACGT") for _ in range(1000))


def guessable(seq):
    """Whether a sequence's start (GUESS_BASES) holds each of A, C, G and T, GUESS_SHARE of it at least."""
    head = seq[:GUESS_BASES].upper()
    return len(head) >= 100 and all(head.count(b) >= GUESS_SHARE * len(head) for b in "ACGT")


def alphabet_first(records):
    """[(name, sequence)] -> the same, the first guessable one first, the others in their order; ALPHABET_GUARD first
    where none is guessable."""
    records = list(records)
    good = next((i for i, (_n, s) in enumerate(records) if guessable(s)), None)
    if good is None:
        return [(ALPHABET_GUARD, _GUARD_SEQUENCE)] + records if records else records
    return [records[good]] + records[:good] + records[good + 1:]


_NOT_BASE = re.compile(r"[^ACGTN]")


def dna_text(seq):
    """A sequence as nhmmer reads DNA: upper case, every letter but A, C, G, T and N an N (the same length: barrnap's
    and nhmmer's places on it are its places). Since 2026-11-16: HMMER's Easel takes a sequence of other letters (IUPAC's
    R, Y, K, M, S, W, ... beyond a share of it) for no alphabet, "Unable to guess alphabet", and barrnap failed: the
    build of 2026-11-16 stopped so on one record of joined 18S pieces (resplit), and a batch of 250 published reads was
    left out."""
    return _NOT_BASE.sub("N", seq.upper())


def barrnap_fasta(path, records):
    """records [(name, sequence)] written as barrnap's input (and the audit's nhmmer's), their letters dna_text's,
    nhmmer's alphabet guessable (alphabet_first)."""
    with open(path, "w", newline="\n") as fh:
        fh.writelines(f">{n}\n{s}\n" for n, s in alphabet_first((n, dna_text(s)) for n, s in records))


# an organelle molecule's FASTA title (organelle.py's too, and metadata.py's), its word read as the organelle by
# organelle_of (since 2026-11-10; until then each read any word but mitochondrion as a plastid, so that a word of
# another organelle added here, a kinetoplast's, would have made it one). Since 2026-11-10 every word of
# ORGANELLE_WORDS (until then mitochondrion, chloroplast, plastid, apicoplast): a kinetoplastid's maxicircle and
# Paulinella's chromatophore were searched as nuclear DNA, no organelle genes found on them. Of NCBI's eukaryote
# records in an assembly titled by a word added (2026-11-10: 19 kinetoplast or maxicircle, 18-60 kb, Leishmania,
# Trypanosoma, Crithidia; Paulinella micropora's chromatophore, 977 kb; no minicircle or cyanelle) none is nuclear.
# Since 2026-12-23 also DDBJ's "mitochondrial DNA" (until then not the nucleus', by NOT_NUCLEAR, and no organelle's:
# Galdieria partita's AP025530.1). "mitochondrial" alone is not taken: a title may name a nuclear gene's product by it
# (a clone "... gene for mitochondrial ribosomal protein", "mitochondrial DNA polymerase gamma"), so only
# "mitochondrial DNA" or "mitochondrial genome" where the title's part ends
ORGANELLE_WORDS = {"mitochondrion": "mitochondrion", "kinetoplast": "mitochondrion", "maxicircle": "mitochondrion",
                   "minicircle": "mitochondrion", "chloroplast": "plastid", "plastid": "plastid",
                   "apicoplast": "plastid", "chromatophore": "plastid", "cyanelle": "plastid"}
ORGANELLE_TITLE = re.compile(r"\b(" + "|".join(ORGANELLE_WORDS)
                             + r")\b|\bmitochondrial\s+(?:DNA|genome)\s*(?:[,;]|$)", re.IGNORECASE)


def organelle_of(title, pattern=ORGANELLE_TITLE):
    """The organelle a FASTA title names (the first word of pattern's in it: ORGANELLE_WORDS; without one, its
    "mitochondrial DNA") -> mitochondrion, plastid, or None (none named; a word of pattern's ORGANELLE_WORDS does not
    hold, a nucleomorph's)."""
    m = pattern.search(title)
    return ORGANELLE_WORDS.get((m.group(1) or "mitochondrion").lower()) if m else None
# not the nucleus either: a cryptophyte's or chlorarachniophyte's nucleomorph (Guillardia theta, Bigelowiella natans),
# the endosymbiont's red or green algal nucleus with rDNA operons of its own (until 2026-11-06 labelled the host's);
# since 2026-11-10 the organelles' other titles too (until then read as the nucleus', their SSU an 18S): a
# kinetoplastid's mitochondrial DNA (kinetoplast, maxicircle, minicircle), Paulinella's chromatophore, a glaucophyte's
# cyanelle, and DDBJ's "mitochondrial DNA, complete genome": every title of an organelle molecule (ORGANELLE_TITLE)
NOT_NUCLEAR = re.compile(ORGANELLE_TITLE.pattern + r"|\bnucleomorph\b", re.IGNORECASE)


_CODE = np.full(256, 4, dtype=np.uint8)  # a base's 2 bits (either case); 4: not ACGT, no seed across it
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _CODE[_b + 32] = _i
_SEED_KIND = None  # every 12-mer's code -> 0 no seed, 1 a forward seed, 2 a reverse one (built once a process)
SEED_BATCH = 1 << 24  # bases scanned at a time


def _seed_kinds():
    global _SEED_KIND
    if _SEED_KIND is None:
        table = np.zeros(1 << (2 * SEED), dtype=np.uint8)
        for s in SEEDS:
            code = 0
            for c in s:
                code = code * 4 + "ACGT".index(c)
            table[code] = 1 if s in FORWARD else 2
        _SEED_KIND = table
    return _SEED_KIND


def seed_hits(data):
    """The seeds in a stretch of bases (bytes, no line ends) -> (positions of their first base, kinds 1 forward, 2
    reverse), of every 12-mer wholly inside it. One numpy pass (since 2026-11-08: a str.find per seed, 60 passes over
    each contig, ~66 s a Gb)."""
    c = _CODE[np.frombuffer(bytes(data), dtype=np.uint8)]
    n = len(c) - SEED + 1
    if n <= 0:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.uint8)
    bits = (c & 3).astype(np.uint32)
    k = bits[:n].copy()
    for j in range(1, SEED):
        k <<= 2
        k |= bits[j:j + n]
    bad = np.concatenate(([0], np.cumsum(c > 3, dtype=np.int64)))
    kind = _seed_kinds()[k]
    kind[bad[SEED:SEED + n] != bad[:n]] = 0
    pos = np.nonzero(kind)[0]
    return pos, kind[pos]


def _spans_of(hits, length):
    """Seed hits [(position, kind)] on a sequence of `length` -> merged [start, end) windows around them."""
    sites = sorted((max(0, i - (UP if k == 1 else DOWN)), min(length, i + (DOWN if k == 1 else UP)))
                   for i, k in ((int(p), int(k)) for p, k in hits))
    spans = []
    for a, b in sites:
        if spans and a <= spans[-1][1]:
            spans[-1][1] = max(spans[-1][1], b)
        else:
            spans.append([a, b])
    return spans


def windows(seq):
    """Merged [start, end) windows around the seeds in a sequence."""
    pos, kind = seed_hits(seq.encode("ascii", "replace") if isinstance(seq, str) else seq)
    return _spans_of(zip(pos.tolist(), kind.tolist()), len(seq))


class SeedScan:
    """The seeds of a genome's sequences fed in turn (start, feed, finish), scanned in batches of SEED_BATCH bases
    across sequences (an N between two: no seed across them), so that a fragmented assembly's millions of contigs
    are not millions of numpy calls -> finish(): {sequence: merged [start, end) windows}, and lengths {sequence: its
    length}."""

    def __init__(self):
        self.buf, self.marks, self.hits, self.lengths = bytearray(), [], collections.defaultdict(list), {}
        self.name = None

    def start(self, name):
        self.name = name
        self.lengths[name] = 0
        self.buf += b"N"
        self.marks.append((len(self.buf), name, 0))

    def feed(self, data):
        self.buf += data
        self.lengths[self.name] += len(data)
        if len(self.buf) >= SEED_BATCH:
            self._scan(keep=True)

    def _scan(self, keep=False):
        pos, kind = seed_hits(self.buf)
        if len(pos):
            at = np.array([m[0] for m in self.marks])
            which = np.searchsorted(at, pos, side="right") - 1
            for p, k, w in zip(pos.tolist(), kind.tolist(), which.tolist()):
                start, name, offset = self.marks[w]
                self.hits[name].append((offset + p - start, k))
        if keep and self.name is not None:  # the current sequence's last bases: a seed may start in them
            start, name, offset = self.marks[-1]
            carry = min(SEED - 1, len(self.buf) - start)
            self.buf = self.buf[len(self.buf) - carry:]
            self.marks = [(0, name, self.lengths[name] - carry)]
        else:
            self.buf, self.marks = bytearray(), []

    def finish(self):
        self._scan()
        return {n: _spans_of(h, self.lengths[n]) for n, h in self.hits.items()}, self.lengths


ALIGNED = re.compile(r"aligned only (\d+) percent")
WHOLE = 0.8         # barrnap's own: a hit of this share of its model or more is not partial


def parse_gff(gff):
    """barrnap's GFF -> {window: {feature name: [(start, end, strand, partial, share of the model aligned)]}} (1-based
    inclusive)."""
    out = collections.defaultdict(lambda: collections.defaultdict(list))
    for line in gff.splitlines():
        f = line.split("\t")
        if line.startswith("#") or len(f) < 9:
            continue
        name = f[8].split("Name=", 1)[1].split(";", 1)[0] if "Name=" in f[8] else ""
        partial = "aligned only" in f[8] or "partial" in f[8]
        share = ALIGNED.search(f[8])
        out[f[0]][name].append((int(f[3]), int(f[4]), f[6], partial,
                                int(share.group(1)) / 100 if share else 0.5 if partial else 1.0))
    return out


def joined(features, gap=MAX_INTRON, max_share=JOIN_SHARE, max_span=None):
    """Features (parse_gff's) on a strand this close one span -> [[start, end, strand, share of the model]]: an rRNA cut
    by introns (barrnap's pieces each partial; their shares summed), a piece taken only while the shares stay within
    max_share and the span within max_span bases (since 2026-11-13: a run of pieces one span however long)."""
    out = []
    for strand in "+-":
        for f in sorted(f for f in features if f[2] == strand):
            start, end = f[0], f[1]
            share = f[4] if len(f) > 4 else 0.5 if f[3] else 1.0  # a feature of (start, end, strand, partial)
            if out and out[-1][2] == strand and start - out[-1][1] <= gap and out[-1][3] + share <= max_share \
                    and (max_span is None or max(out[-1][1], end) - out[-1][0] + 1 <= max_span):
                out[-1][1] = max(out[-1][1], end)
                out[-1][3] += share
            else:
                out.append([start, end, strand, share])
    return out


def units_of(seq, feats):
    """A window's (or a read's) 18S spans and their units -> [dict(span (start, end, strand), sequence (the span,
    its strand), exons (the 18S pieces joined), unit (sequence or None), regions [(name, start, end)] on the unit,
    lsu_complete, its stretch for ITSx and where that starts, unit_span (a, b) in `seq`)]. Coordinates 1-based in
    `seq`. A 28S cut by introns (barrnap's pieces, each partial) is one, whole where its pieces' shares make WHOLE
    (until 2026-11-06 the unit ended at its first piece). A 5S is one unit's at most (until 2026-11-06 a tandem
    array's spacer 5S was both its neighbours'): the unit whose 28S it follows within GAP_5S, else whose 18S it
    precedes; a unit keeps one of its own, the nearest after its 28S, else the nearest before its 18S."""
    out, cores = [], []
    s18 = feats.get("18S_rRNA", [])
    lsu_spans = joined(feats.get("28S_rRNA", []), max_span=MAX_LSU_SPAN)
    for start, end, strand, _share in joined(s18, max_span=MAX_SSU_LEN):
        pieces = [f for f in s18 if f[2] == strand and start <= f[0] and f[1] <= end]
        span = seq[start - 1:end]
        exons = "".join(seq[f[0] - 1:f[1]] for f in sorted(pieces))
        if strand == "-":
            span, exons = revcomp(span), revcomp(exons)
        # the 18S's introns: the gaps between its pieces, on the span ([start, end) on its strand)
        ordered = sorted(pieces)
        cuts = [(x[1] + 1, y[0] - 1) for x, y in zip(ordered, ordered[1:]) if y[0] > x[1] + 1]
        on_span = sorted((a - start, b - start + 1) if strand == "+" else (end - b, end - a + 1) for a, b in cuts)
        item = dict(span=(start, end, strand), sequence=span, exons=exons, unit=None, regions=None,
                    lsu_complete=False, introns=[("18S",) + x for x in on_span])
        out.append(item)
        fwd = strand == "+"
        s58 = [f for f in feats.get("5_8S_rRNA", []) if f[2] == strand and
               (0 < f[0] - end <= MAX_ITS1 if fwd else 0 < start - f[1] <= MAX_ITS1)]
        if not s58:
            continue
        f58 = min(s58, key=lambda f: f[0]) if fwd else max(s58, key=lambda f: f[1])
        lsu = [f for f in lsu_spans if f[2] == strand and
               ((f[1] > f58[1] + 100 and f[0] <= f58[1] + MAX_ITS) if fwd else
                (f[0] < f58[0] - 100 and f[1] >= f58[0] - MAX_ITS))]
        if lsu:
            f28 = min(lsu, key=lambda f: f[0]) if fwd else max(lsu, key=lambda f: f[1])
            cores.append((item, start, end, fwd, f58, f28, cuts) + ((start, f28[1]) if fwd else (f28[0], end)))
    five_of = {}  # unit -> ((rank, gap), its 5S)
    for f in feats.get("5S_rRNA", []):  # inline: in the same block, either strand
        best = None
        for i, (_item, _s, _e, fwd, _f58, _f28, _cuts, a, b) in enumerate(cores):
            after, before = (f[0] - b, a - f[1]) if fwd else (a - f[1], f[0] - b)  # past the 28S, before the 18S
            for rank, gap in ((0, after), (1, before)):
                if 0 <= gap <= GAP_5S and (best is None or (rank, gap) < best[0]):
                    best = ((rank, gap), i)
        # of a unit's several the one after its 28S before one before its 18S, then the nearer (since 2026-11-10;
        # until then the nearer whatever its side: an array's first unit, no unit before it to take the spacer's 5S
        # before its 18S, took that one where it lay nearer than the one after its 28S, and began with a 5S while
        # the array's other units ended with theirs)
        if best and (best[1] not in five_of or best[0] < five_of[best[1]][0]):
            five_of[best[1]] = (best[0], f)
    for i, (item, start, end, fwd, f58, f28, cuts, a, b) in enumerate(cores):
        five = [five_of[i][1]] if i in five_of else []
        a = min([a] + [f[0] for f in five])
        b = max([b] + [f[1] for f in five])
        unit = seq[a - 1:b]
        if not fwd:
            unit = revcomp(unit)

        def at(x1, x2, a=a, b=b, fwd=fwd):  # a feature's [start, end) on the unit
            return (x1 - a, x2 - a + 1) if fwd else (b - x2, b - x1 + 1)

        r18, r58 = ("18S",) + at(start, end), ("5.8S",) + at(f58[0], f58[1])
        r28 = ("28S",) + at(f28[0], f28[1])
        # barrnap's 28S model can reach back over the 5.8S (Drosophila's units): the 28S starts after it
        r28 = ("28S", max(r28[1], r58[2]), r28[2])
        regions = [r18, ("ITS1", r18[2], r58[1]), r58, r28] + [("5S",) + at(f[0], f[1]) for f in five]
        if r28[1] > r58[2]:
            regions.insert(3, ("ITS2", r58[2], r28[1]))
        item.update(unit=unit, regions=sorted(regions, key=lambda r: r[1]), lsu_complete=f28[3] >= WHOLE,
                    unit_span=(a, b), unit_introns=sorted(("18S",) + at(x1, x2) for x1, x2 in cuts),
                    its=unit[max(0, r18[2] - 300):min(len(unit), r58[2] + 3300)],
                    its_at=max(0, r18[2] - 300))
    return out


# ITSx 1.1.3's profile sets by the NCBI taxon each stands for (checked against NCBI's taxdump of 2026-11-05). ITSx
# searches every set with -t all, in turn and without HMMER's filters (--max): ~50 core-minutes per 2,000 published
# reads (the 2026-11-05 trial). A record gets its lineage's sets; one in none of them (Blastocystis, Cryptista, ...)
# all of them.
ITSX_SETS = {33630: "A", 3208: "B", 2836: "C", 554915: "D", 33682: "E", 4751: "F", 3041: "G", 2763: "H", 2870: "I",
             3195: "L", 33208: "M", 6029: "N", 4762: "O", 2830: "P", 38410: "Q", 543769: "R", 33859: "S", 58023: "T",
             5747: "U", 554296: "X", 5719: "Y"}


def itsx_groups(ncbi, taxid):
    """ITSx's -t for a taxon: the profile sets of its lineage (comma-separated), else "all"."""
    if taxid in (None, "", "-"):
        return "all"
    taxid = int(taxid)
    sets = sorted({ITSX_SETS[a] for a in ncbi.ancestors(ncbi.merged.get(taxid, taxid)) if a in ITSX_SETS})
    return ",".join(sets) or "all"


_EMPTY_SETS = {}  # {ITSx's path: its profile sets without profiles} (empty_sets), once per process


def empty_sets(itsx):
    """ITSx's profile sets without profiles: an empty or missing <set>.hmm in the ITSx_db/HMMs beside it (bioconda's
    ITSx 1.1.3 of 2017: N.hmm, Microsporidia's, of 0 bytes; -t all searches the others, a microsporidian's -t F,N failed
    every run) -> their letters; none where that folder is not found (the sets left as they are)."""
    if itsx not in _EMPTY_SETS:
        out = set()
        for base in dict.fromkeys((os.path.dirname(itsx), os.path.dirname(os.path.realpath(itsx)))):
            folder = os.path.join(base, "ITSx_db", "HMMs")
            if os.path.isdir(folder):
                for letter in set(ITSX_SETS.values()):
                    path = os.path.join(folder, f"{letter}.hmm")
                    if not os.path.isfile(path) or os.path.getsize(path) == 0:
                        out.add(letter)
                break
        _EMPTY_SETS[itsx] = out
    return _EMPTY_SETS[itsx]


def usable_sets(sets, itsx):
    """An ITSx -t (itsx_groups) without the sets ITSx has no profiles of (empty_sets; since 2026-11-11), "all" where
    none is left, as for a taxon of no set."""
    if sets == "all":
        return sets
    empty = empty_sets(itsx)
    return ",".join(s for s in sets.split(",") if s not in empty) or "all"


def run_itsx(stretches, itsx, threads=1, groups=None):
    """{stretch: ITSx's positions {region: (begin, end) 1-based}} for each distinct stretch. groups: {stretch: ITSx's
    -t (itsx_groups)}, one ITSx run per distinct -t; none given: all sets. A set ITSx has no profiles of is left out
    (usable_sets)."""
    if not stretches or not itsx:
        return {}
    groups = groups or {}
    by_set = collections.defaultdict(list)
    for s in dict.fromkeys(stretches):
        by_set[usable_sets(groups.get(s, "all"), itsx)].append(s)
    out = {}
    for sets, part in sorted(by_set.items()):
        out.update(_itsx(part, itsx, threads, sets))
    return out


def _itsx(stretches, itsx, threads, sets):
    with tempfile.TemporaryDirectory() as tmp:
        fasta, prefix = os.path.join(tmp, "its.fasta"), os.path.join(tmp, "itsx")
        names = {}
        with open(fasta, "w") as fh:
            for s in stretches:
                if s not in names:
                    names[s] = f"u{len(names)}"
                    fh.write(f">{names[s]}\n{s}\n")
        # run inside tmp (since 2026-11-16): ITSx makes its own folder, ITSx_temp_directory__<-o, its slashes "-">,
        # in its working directory (its --temp's default "."), which was the build's: the job's submission folder,
        # where a killed run's folder stayed; here it goes with tmp
        run = subprocess.run([itsx, "-i", fasta, "-o", prefix, "-t", sets, "--cpu", str(max(1, threads)),
                              "--save_regions", "none", "--preserve", "T", "--complement", "F", "--graphical", "F",
                              "--summary", "F"], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
                             cwd=tmp)
        # ITSx with --cpu over 1 exits 0 when HMMER fails on a profile set (a damaged ITSx_db): its stderr tells
        if run.returncode or "ERROR" in run.stderr:
            lines = [x for x in run.stderr.splitlines() if "rror" in x or "not found" in x]
            raise ItsxError(f"ITSx failed (exit {run.returncode}): {' | '.join(lines[:4]) or run.stderr[-300:]}")
        found = {}
        if os.path.isfile(prefix + ".positions.txt"):
            with open(prefix + ".positions.txt") as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    got = {m.group(1): (int(m.group(2)), int(m.group(3)))
                           for m in (ITSX_FIELD.match(x) for x in f[2:]) if m}
                    problem = [m.group(1) for m in (ITSX_58_PROBLEM.match(x) for x in f[2:]) if m]
                    if problem:
                        got["5.8S problem"] = problem[0]
                    found[f[0]] = got
        return {s: found.get(n, {}) for s, n in names.items()}


def refine(item, found):
    """A unit's ITS1/5.8S/ITS2/28S borders from ITSx where it found ITS1 and ITS2 (barrnap's otherwise); the 5.8S's
    start (ITS1's end) and end (ITS2's start) ITSx's only where it found them (ITSX_58_PROBLEM), barrnap's otherwise."""
    if not item.get("unit") or not all(k in found for k in ("ITS1", "ITS2")):
        return item
    regions = {r[0]: r for r in item["regions"]}
    problem = found.get("5.8S problem")
    at = item["its_at"]
    its1 = (at + found["ITS1"][0] - 1, at + found["ITS1"][1] if problem in (None, "No end") else regions["5.8S"][1])
    its2 = (at + found["ITS2"][0] - 1 if problem in (None, "No start") else regions["5.8S"][2], at + found["ITS2"][1])
    if not its1[0] <= its1[1] < its2[0] <= its2[1]:
        return item
    end28 = regions["28S"][2]
    new = [r for r in item["regions"] if r[0] not in ("18S", "ITS1", "5.8S", "ITS2", "28S")]
    new += [("18S", regions["18S"][1], its1[0]), ("ITS1",) + its1, ("5.8S", its1[1], its2[0]), ("ITS2",) + its2,
            ("28S", its2[1], end28)]
    item["regions"] = sorted(new, key=lambda r: r[1])
    return item


def regions_text(regions):
    return ",".join(f"{n}:{a}-{b}" for n, a, b in regions) if regions else "-"


def extract_genome(path, barrnap, itsx=None, threads=1, itsx_sets="all"):
    """A genome's rRNA -> [dict(kind 18S or rDNA, contig, start, end, strand, sequence, exons, regions, lsu_complete)]:
    each 18S span (MIN_LEN at least), and each unit with its 5.8S and 28S as an rDNA record, uncut. itsx_sets: ITSx's
    -t for the genome's taxon (itsx_groups). Organelle molecules are left out: barrnap's eukaryote models call a
    mitochondrial SSU an 18S (Arabidopsis' BK010421.1, 2026-11-06), whose bacterial kind then takes bacterial reads;
    organelle.py takes their rRNA."""
    from . import metadata, placement  # noqa: PLC0415
    # two passes, neither holding a sequence whole (since 2026-11-08: each contig was held 2-3 times, a 5 Gb
    # chromosome ~15 GB): the seeds (SeedScan, over igzip's output where there), then the windows' bases alone
    scan, keep = SeedScan(), False
    for title, data in metadata._pieces_of(path):  # noqa: SLF001 (the package's own FASTA reader)
        if title is not None:
            text = title.decode("utf-8", "replace")
            keep = not NOT_NUCLEAR.search(text)
            if keep:
                scan.start((text.split() or [""])[0])
        elif keep:
            scan.feed(data.translate(None, b"\n\r \t"))
    found, lengths = scan.finish()
    spans = placement.read_spans(path, {n: [(a + 1, b) for a, b in w] for n, w in found.items()}) if found else {}
    seqs, origin = {}, {}
    order = {n: i for i, n in enumerate(lengths)}
    for name in sorted(found, key=order.get):
        for a, b in found[name]:
            wid = f"w{len(seqs)}"
            seqs[wid], origin[wid] = spans[name][a:b].upper(), (name, a)
    return window_rows(seqs, origin, lengths, barrnap, itsx, threads, itsx_sets)


def window_rows(seqs, origin, lengths, barrnap, itsx=None, threads=1, itsx_sets="all"):
    """extract_genome's rows of its windows: seqs {window: sequence}, origin {window: (contig, offset of its first
    base)}, lengths {contig: its length} (since 2026-11-13 apart: resplit's records are windows of their own)."""
    with tempfile.TemporaryDirectory() as tmp:
        win = os.path.join(tmp, "windows.fna")
        barrnap_fasta(win, seqs.items())  # a telomere's window not first (since 2026-11-12)
        gff = barrnap_gff(barrnap, win, threads) if seqs else ""
    feats = parse_gff(gff)
    items = []
    for wid, f in feats.items():
        for item in units_of(seqs[wid], f):
            contig, offset = origin[wid]
            item.update(contig=contig, start=offset + item["span"][0], end=offset + item["span"][1],
                        strand=item["span"][2], contig_length=lengths.get(contig))
            if item.get("unit_span"):
                item["unit_at"] = (offset + item["unit_span"][0], offset + item["unit_span"][1])
            items.append(item)
    stretches = [i["its"] for i in items if i.get("unit")]
    found = run_itsx(stretches, itsx, threads, dict.fromkeys(stretches, itsx_sets))
    rows = []
    for item in items:
        if len(item["sequence"]) >= MIN_LEN:
            rows.append(dict(kind="18S", contig=item["contig"], start=item["start"], end=item["end"],
                             strand=item["strand"], sequence=item["sequence"], exons=item["exons"], regions=None,
                             lsu_complete=False, contig_length=item["contig_length"], introns=item["introns"]))
        if item.get("unit"):
            refine(item, found.get(item["its"], {}))
            rows.append(dict(kind="rDNA", contig=item["contig"], start=item["unit_at"][0], end=item["unit_at"][1],
                             strand=item["strand"], sequence=item["unit"], exons=item["exons"],
                             regions=item["regions"], lsu_complete=item["lsu_complete"],
                             contig_length=item["contig_length"], introns=item["unit_introns"]))
    return rows


RESPLIT_THREADS = 2  # barrnap's (and ITSx's) threads of each saved record extracted again (resplit)


def _inside(outer, inner):
    return (outer["contig"] == inner["contig"] and outer["strand"] == inner["strand"]
            and outer["start"] <= inner["start"] and inner["end"] <= outer["end"])


def joined_groups(rows):
    """A genome's saved rows -> {index of a holder: [indexes of the rows inside it]}: each row of 18S pieces joined (its
    introns; one saved before format 4 has none known) with the longest row holding it (an 18S span's unit), and every
    row inside that (the span itself)."""
    holders = set()
    for r in rows:
        if r.get("introns"):
            holders.add(max((j for j, o in enumerate(rows) if _inside(o, r)),
                            key=lambda j: (rows[j]["end"] - rows[j]["start"], -j)))
    holders = {h for h in holders if not any(o != h and _inside(rows[o], rows[h]) for o in holders)}
    return {h: [j for j, o in enumerate(rows) if _inside(rows[h], o)] for h in sorted(holders)}


def _reextract(item):
    """A pool's task: (sequence, ITSx's sets, barrnap, ITSx) -> its rows extracted from it alone (window_rows), their
    coordinates on it (1-based, its strand +)."""
    seq, sets, barrnap, itsx = item
    try:
        got = window_rows({"r": seq}, {"r": ("r", 0)}, {"r": len(seq)}, barrnap, itsx, RESPLIT_THREADS, sets)
    except (BarrnapError, ItsxError) as e:  # since 2026-11-16: one record's failure stopped the build
        return f"{type(e).__name__}: {e}"
    return [{k: r[k] for k in ("kind", "start", "end", "strand", "regions", "lsu_complete", "introns", "sequence")}
            for r in got]


def placed(new, holder):
    """A row extracted again from a holder's sequence (_reextract's) on the holder's contig."""
    if holder["strand"] == "+":
        start, end, strand = holder["start"] + new["start"] - 1, holder["start"] + new["end"] - 1, new["strand"]
    else:
        start, end = holder["end"] - new["end"] + 1, holder["end"] - new["start"] + 1
        strand = "-" if new["strand"] == "+" else "+"
    return dict(new, contig=holder["contig"], start=start, end=end, strand=strand,
                contig_length=holder.get("contig_length"),
                regions=[tuple(x) for x in new["regions"]] if new["regions"] else None,
                introns=[tuple(x) for x in new["introns"]] if new["introns"] is not None else None)


def resplit(saved, sets_of, barrnap, itsx=None, threads=1, work=None, log=None):
    """The saved extractions {accession: rows} with joined's limits (since 2026-11-13): each holder of 18S pieces
    joined (joined_groups) extracted again from its own sequence (barrnap on it alone: the genome is not needed, the
    record holding every piece), its rows in place of the group's -> {accession: rows}. sets_of: {accession: ITSx's
    sets}. Each holder's rows are kept under work/rrna/joined.<digest of joined's limits> (a line a holder: its
    sequence's digest and the rows), so that each is extracted once."""
    import json  # noqa: PLC0415
    groups = {acc: joined_groups(rows) for acc, rows in saved.items()}
    groups = {acc: g for acc, g in groups.items() if g}
    if not groups or not barrnap:
        if groups and log:
            log(f"WARNING: no barrnap: {sum(map(len, groups.values()))} saved 18S records of joined pieces kept as "
                f"they were (joined's limits since 2026-11-13 not applied)")
        return saved
    limits = "\n".join(map(str, (JOIN_RECORD, JOIN_SHARE, MAX_SSU_LEN, MAX_LSU_SPAN, MAX_INTRON, MIN_LEN, MAX_ITS,
                                 MAX_ITS1) + (() if itsx else ("no ITSx",))))  # its borders barrnap's: kept apart
    stem = os.path.join(work, "rrna", f"joined.{hashlib.md5(limits.encode()).hexdigest()[:10]}") if work else None
    cache = util.cache_read(stem) if stem else {}

    def key(seq, sets):
        return hashlib.md5(f"{sets}\n{seq}".encode()).hexdigest()
    todo = {}
    for acc, g in groups.items():
        for h in g:
            seq, sets = saved[acc][h]["sequence"], sets_of.get(acc, "all")
            if key(seq, sets) not in cache:
                todo[key(seq, sets)] = (seq, sets, barrnap, itsx)
    began = time.time()
    failed = []  # (holder's digest, why): kept as saved, not cached (a rerun tries again)
    if todo:
        out = util.cache_open(stem) if stem else None
        try:
            items = list(todo.items())
            for (k, _item), rows in zip(items, util.ordered(_reextract, [i for _k, i in items],
                                                              workers=max(1, threads // RESPLIT_THREADS))):
                if isinstance(rows, str):  # barrnap or ITSx failed on it (_reextract)
                    failed.append((k, rows))
                    continue
                cache[k] = json.dumps(rows, separators=(",", ":"))
                if out:
                    out.write(f"{k}\t{cache[k]}\n")
                    out.flush()
        finally:
            if out:
                out.close()
    result, before, after = dict(saved), 0, 0
    for acc, g in groups.items():
        rows, inside = saved[acc], {j for js in g.values() for j in js}
        new = []
        for i, r in enumerate(rows):
            if i in g:
                k = key(r["sequence"], sets_of.get(acc, "all"))
                if k not in cache:  # its extraction failed: the holder and its pieces as saved
                    new += [rows[j] for j in sorted(set(g[i]) | {i})]
                    continue
                got = [placed(x, r) for x in json.loads(cache[k])]
                before += len(g[i])
                after += len(got)
                new += got
            elif i not in inside:
                new.append(r)
        result[acc] = new
    if log:
        log(f"  rRNA: {sum(map(len, groups.values())):,} saved records of joined 18S pieces in {len(groups):,} "
            f"genomes extracted again with joined's limits ({len(todo):,} by barrnap now, the rest kept from before): "
            f"{before:,} records now {after:,}; took {util.duration(time.time() - began)}")
        if failed:
            log(f"WARNING: rRNA: {len(failed):,} records of joined 18S pieces not extracted again (e.g. "
                f"{failed[0][1][:200]}): kept as they were saved, tried again by the next run")
    return result


def published_regions(reads, barrnap, itsx=None, threads=1, sets=None):
    """Published long reads [(name, sequence)] -> {name: (regions, lsu_complete, 18S exons, strand)}: each read as a
    window, its regions on the record (the read itself on +, its reverse complement on -: on_record); a read without
    an operon (since 2026-11-14) its longest 18S alone. sets: {name: ITSx's -t for its taxon (itsx_groups)}, else all
    sets."""
    if not reads:
        return {}
    with tempfile.TemporaryDirectory() as tmp:
        fasta = os.path.join(tmp, "reads.fna")
        barrnap_fasta(fasta, reads)
        gff = barrnap_gff(barrnap, fasta, threads)
    feats = parse_gff(gff)
    seqs = dict(reads)
    items = {}
    for name, f in feats.items():
        every = units_of(seqs[name], f)
        units = [u for u in every if u.get("unit")]
        if units:
            items[name] = max(units, key=lambda u: len(u["unit"]))
        elif every:  # an 18S without its operon (since 2026-11-14: EUKARYOME's SSU set): its longest 18S alone
            u = max(every, key=lambda u: len(u["sequence"]))
            start, end, _strand = u["span"]
            items[name] = dict(u, unit=u["sequence"], unit_span=(start, end), regions=[("18S", 0, end - start + 1)],
                               its=None)
    sets = sets or {}
    found = run_itsx([u["its"] for u in items.values() if u.get("its")], itsx, threads,
                     {u["its"]: sets.get(n, "all") for n, u in items.items() if u.get("its")})
    return {n: (on_record(refine(u, found.get(u["its"], {})) if u.get("its") else u, len(seqs[n])),
                u["lsu_complete"], u["exons"], u["span"][2]) for n, u in items.items()}


def on_record(unit, length):
    """A read's unit's regions (on the unit: units_of) on its record, the read on the unit's strand (its reverse
    complement on -) of `length` bases (until 2026-11-06 the regions were the unit's, the record the read: a read whose
    18S began at base 150 had them 149 bases early, one on - mirrored)."""
    a, b = unit["unit_span"]
    shift = a - 1 if unit["span"][2] == "+" else length - b
    return [(name, s + shift, e + shift) for name, s, e in unit["regions"]]


# --- labels by NCBI taxid ----------------------------------------------------------------------------------------

class NameIndex(dict):
    """name_index's {lower-case name: taxid}, with `homonyms` {name: [taxids]}: the names unrelated taxa share, which
    the dict does not hold (eukaryome_taxid chooses among them by a label's lineage)."""
    homonyms = {}


def name_index(ncbi):
    """{lower-case name: taxid} of NCBI's scientific names and synonyms. A name several taxa share is the one's among
    them that holds all the others (since 2026-11-10: NCBI names a genus and its nominate subgenus alike, Aedes, Culex,
    Anopheles and ~160 more, a phylum and its class; until then every shared name was dropped, and EUKARYOME's records
    of such a genus had no label). Unrelated taxa's (homonyms: Morus the plant and the bird): none, as before, but
    kept as the NameIndex's homonyms (since 2026-11-10)."""
    index, shared = NameIndex(), {}
    index.homonyms = {}
    for taxid, name in ncbi.name.items():
        for n in [name] + ncbi.synonyms.get(taxid, []):
            key = n.lower()
            if index.setdefault(key, taxid) != taxid:
                shared.setdefault(key, {index[key]}).add(taxid)
    for key, taxids in shared.items():
        holder = set.intersection(*(set(ncbi.ancestors(t)) for t in taxids)) & taxids  # one at most
        if holder:
            index[key] = holder.pop()
        else:
            index.homonyms[key] = sorted(taxids)
            del index[key]
    return index


LINEAGE_RANKS = "kpcof"  # a EUKARYOME label's ranks above its genus (k__ .. f__), its lineage


def by_lineage(candidates, lineage, required, ncbi, fits):
    """A name's taxon among candidates (index.homonyms', or the one NCBI taxon of a name EUKARYOME marks as a homonym)
    chosen by a label's lineage (its names) -> the candidate (`fits` it: its rank) whose NCBI lineage holds the most
    of the label's names and one of `required` (its k__ .. f__ names) at least, or None (none does, two hold as many;
    since 2026-11-10: Drosophila the fly, k__Metazoa, not the fungus; Uronema the ciliate, k__Alveolata and
    g__Uronema, not the green alga, g__Uronema alone). A label of no rank NCBI names (EUKARYOME's mitochondrion set:
    all unclassified, its g__Alaria(Metazoa) kelps) gets none."""
    wanted = {n.lower() for n in lineage if n}
    must = {n.lower() for n in required if n and n.lower() != "unclassified"}
    scored = []
    for t in candidates:
        if fits(t):
            names = {ncbi.name.get(a, "").lower() for a in ncbi.ancestors(t) if a != t}
            if must & names:
                scored.append((len(wanted & names), t))
    scored.sort(reverse=True)
    if scored and (len(scored) == 1 or scored[1][0] < scored[0][0]):
        return scored[0][1]
    return None


def species_name(genus, species):
    """A EUKARYOME species' whole name: its genus and its s__ epithet ("" for unclassified); an s__ that already starts
    with its genus as it is."""
    species = species.replace("_", " ").strip()
    genus = re.sub(r"\(.*?\)", "", genus).strip()  # EUKARYOME's homonyms: Drosophila(Metazoa)
    if not species or species.lower() in ("unclassified", "unidentified") or species.endswith(" sp."):
        return ""
    if genus and not species.lower().startswith(genus.lower() + " ") and " " not in species:
        return f"{genus} {species}"
    return species


def eukaryome_taxid(label, index, ncbi):
    """A EUKARYOME label (k__...;g__Genus;s__epithet) -> (taxid, how) by its species name, else its genus's;
    (None, None) where neither is NCBI's. EUKARYOME 2.1's s__ is the epithet alone (g__Geotrupes;s__spiniger), or
    unclassified: until format 4 it was read as the whole name, and every record was labelled by its genus. A name
    unrelated taxa share (index.homonyms), and a genus EUKARYOME marks as a homonym (g__Lactarius(Fungi)), is the
    one's whose lineage holds the label's (by_lineage; since 2026-11-10, until then no label)."""
    parts = {p[:1]: p[3:].replace("_", " ") for p in label.split(";") if "__" in p}
    # EUKARYOME's own homonyms, g__Lactarius(Fungi): the genus without its bracket, a name of its lineage; until
    # 2026-11-10 looked up with the bracket, and found never
    hint = re.findall(r"\((.*?)\)", parts.get("g", ""))
    genus = re.sub(r"\(.*?\)", "", parts.get("g", "")).strip()
    sp = species_name(genus, parts.get("s", ""))
    ranks = [parts.get(k, "") for k in LINEAGE_RANKS]
    homonyms = getattr(index, "homonyms", {})

    def is_species(t):
        return ncbi.rank.get(ncbi.species_of(t)) == "species"

    def is_genus(t):
        return ncbi.rank.get(t) == "genus"
    if sp:
        t = index.get(sp.lower()) or by_lineage(homonyms.get(sp.lower(), ()), hint + ranks + [genus], ranks, ncbi,
                                                is_species)
        if t and is_species(t):
            return ncbi.species_of(t), "eukaryome_name"
    if genus:
        key = genus.lower()
        if hint:  # a homonym by EUKARYOME's word: NCBI's one taxon of the name may be the other one (Amphisiella)
            t = by_lineage(homonyms.get(key) or ([index[key]] if key in index else ()), hint + ranks, ranks, ncbi,
                           is_genus)
        else:
            t = index.get(key) or by_lineage(homonyms.get(key, ()), ranks, ranks, ncbi, is_genus)
        if t and is_genus(t):
            return t, "eukaryome_genus"
    return None, None


# a label's ranks, EUKARYOME's k__ .. s__ (and KSGP's), deepest last; the rank a record is labelled at (format 7)
LABEL_RANKS_ALL = (("k", "kingdom"), ("p", "phylum"), ("c", "class"), ("o", "order"), ("f", "family"),
                   ("g", "genus"), ("s", "species"))
UNNAMED_LABEL = re.compile(r"^(|\?|unclassified|unidentified|unknown|incertae.sedis)$|_\?$|_X+$|\.incertae\.sedis$",
                           re.IGNORECASE)
ORGANELLE_TAG = re.compile(r":(plas|mito|nucl|apic)$")


def ksgp_label(label):
    """A KSGP label (k__ .. s__, its species Genus_epithet, `?` and `Genus_?` for none, PR2's `Order_X`, a genus
    homonym `Cryptococcus(Fungi)`, a genus of no true genus `(Candida)(Debaryomycetaceae)`, an organelle's ranks
    `:plas`) -> the same in EUKARYOME's form (eukaryome_taxid's: s__ its epithet, `unclassified` for none, a
    bracketed genus Candida(Debaryomycetaceae))."""
    out = []
    parts = {}
    for p in label.split(";"):
        if "__" in p:
            k, v = p.split("__", 1)
            parts[k.strip()[-1:]] = ORGANELLE_TAG.sub("", v.strip())
    genus = parts.get("g", "")
    m = re.match(r"^\(([^)]+)\)(\(.*\))?$", genus)
    if m:  # KSGP's genus of no true genus: (Candida)(Debaryomycetaceae)
        genus = m.group(1) + (m.group(2) or "")
    for letter, _rank in LABEL_RANKS_ALL:
        v = genus if letter == "g" else parts.get(letter, "")
        if letter == "s" and v and not UNNAMED_LABEL.search(v):
            v = re.sub(r"^\(([^)]+)\)", r"\1", v)            # (Candida)(Family)_epithet
            v = re.sub(r"^([A-Za-z-]+)\([^)]*\)", r"\1", v)  # Genus(Group)_epithet
            v = re.sub(r"\([^)]*\)", "", v)
            plain = re.sub(r"\(.*?\)", "", genus).strip()
            if plain and v.lower().startswith(plain.lower() + "_"):
                v = v[len(plain) + 1:]
        out.append(f"{letter}__{'unclassified' if UNNAMED_LABEL.search(v) else v}")
    return ";".join(out)


def label_rank(label):
    """The deepest rank a k__ .. s__ label names (EUKARYOME's form: ksgp_label), or None."""
    parts = {p.split("__", 1)[0][-1:]: p.split("__", 1)[1].strip() for p in label.split(";") if "__" in p}
    deepest = None
    for letter, rank in LABEL_RANKS_ALL:
        v = parts.get(letter, "")
        if letter == "s":
            from .labels import is_species_name  # noqa: PLC0415
            v = species_name(parts.get("g", ""), v.replace("_", " ")) if v and not UNNAMED_LABEL.search(v) else ""
            if v and not is_species_name(v):
                v = ""
        if v and not UNNAMED_LABEL.search(v):
            deepest = rank
    return deepest


def is_eukaryote(ncbi, taxid):
    return 2759 in ncbi.ancestors(ncbi.merged.get(taxid, taxid))


def label_taxon(label, index, ncbi, source="eukaryome", to_ncbi=None):
    """A k__ .. s__ label (EUKARYOME's form) -> (NCBI taxid, how, the rank the label reaches) (since 2026-11-14,
    format 7): its species, else its genus (eukaryome_taxid), else upward: its family's, order's, class',
    phylum's, kingdom's name NCBI holds above the genus (deepest first; a EUKARYOME name of a deep lineage by
    data/eukaryome_names.tsv's NCBI name, `to_ncbi`: {name key: NCBI name}; homonyms by the label's lineage), else
    Eukaryota (2759: EUKARYOME's own lineages NCBI does not name, Eukaryota.reg112b). how: <source>_name,
    <source>_genus, <source>_upward. A taxon not of the eukaryotes is not taken (a genus a bacterium shares); a
    label of an organelle's set, or naming no rank, gets (None, None, rank)."""
    rank = label_rank(label)
    if rank is None or re.search(r"k___?mitochondri|k__.*:(mito|plas)", label, re.IGNORECASE):
        return None, None, rank
    t, how = eukaryome_taxid(label, index, ncbi)
    if t and is_eukaryote(ncbi, t):
        return t, how.replace("eukaryome", source), rank
    parts = {p.split("__", 1)[0][-1:]: re.sub(r"\(.*?\)", "", p.split("__", 1)[1]).strip()
             for p in label.split(";") if "__" in p}
    lineage = [parts.get(k, "") for k in LINEAGE_RANKS]
    homonyms = getattr(index, "homonyms", {})

    def above_genus(t):
        return ncbi.rank.get(t) not in ("genus", "species", "subgenus", "strain", "subspecies", "varietas",
                                        "forma", "no rank") and is_eukaryote(ncbi, t) and t != 2759
    for letter in "focpk":
        name = parts.get(letter, "")
        if not name or UNNAMED_LABEL.search(name):
            continue
        from .labels import key  # noqa: PLC0415
        for n in [name] + ([to_ncbi[key(name)]] if to_ncbi and key(name) in to_ncbi else []):
            t = index.get(n.lower())
            if not (t and above_genus(t)):
                t = by_lineage(homonyms.get(n.lower(), ()), lineage, lineage, ncbi, above_genus)
            if t and above_genus(t):
                return t, f"{source}_upward", rank
    return 2759, f"{source}_upward", rank


# --- checks ------------------------------------------------------------------------------------------------------

TELOMERE_UNITS = ("TTAGGG", "TTAGG", "TTTAGGG", "TTGGGG", "TTTTGGGG")  # vertebrates' and fungi's, insects', plants',
TELOMERE = 6                                                          # ciliates' (Tetrahymena's, Oxytricha's)
# each unit on either strand: its run of TELOMERE - 1 units (which a run of TELOMERE in any phase holds), and the
# runs of its phases
_TELOMERE = [((s * (TELOMERE - 1)), [re.compile(f"(?:{s[i:] + s[:i]}){{{TELOMERE},}}") for i in range(len(s))])
             for unit in TELOMERE_UNITS for s in (unit, revcomp(unit))]


def telomere(seq):
    """A record's longest run of a telomere repeat (TELOMERE_UNITS, either strand, TELOMERE units or more; since
    2026-11-14: KSGP masked 133 bases of one in EUKARYOME's EUK1400052): an rRNA joined to a chromosome's end, 0 for
    none."""
    seq = seq.upper()
    return max((len(m.group(0)) for core, phases in _TELOMERE if core in seq for p in phases
                for m in p.finditer(seq)), default=0)


def homopolymer(seq):
    """A sequence's longest run of one character (by numpy since 2026-11-08: ~40x a regex's, ~0.08 s a Mb, minutes
    on one core over every record)."""
    if not seq:
        return 0
    a = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
    edges = np.concatenate(([0], np.flatnonzero(a[1:] != a[:-1]) + 1, [len(a)]))
    return int(np.diff(edges).max())


def ambiguous(seq):
    """A sequence's share of characters other than ACGT."""
    return (len(seq) - sum(seq.count(c) for c in "ACGT")) / max(1, len(seq))


def identity(a, b):
    """1 - edits / the shorter's length, the shorter aligned to its best stretch of the longer (Myers' bit-vector)."""
    if len(a) > len(b):
        a, b = b, a
    if not a:
        return 0.0
    m = len(a)
    peq = {}
    for i, c in enumerate(a):
        peq[c] = peq.get(c, 0) | (1 << i)
    mask, high = (1 << m) - 1, 1 << (m - 1)
    pv, mv, score, best = mask, 0, m, m
    for c in b:
        eq = peq.get(c, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (mask & ~(xh | pv))
        mh = pv & xh
        if ph & high:
            score += 1
        elif mh & high:
            score -= 1
        ph, mh = (ph << 1) & mask, (mh << 1) & mask
        pv, mv = mh | (mask & ~(xv | ph)), ph & xv
        best = min(best, score)
    return 1 - best / m


def max_edits(m, threshold):
    """The most edits a shorter sequence of m bases may have for identity's 1 - edits / m to reach threshold (as
    identity's floats compare)."""
    e = int((1 - threshold) * m)
    while 1 - (e + 1) / m >= threshold:
        e += 1
    while e >= 0 and 1 - e / m < threshold:
        e -= 1
    return e


PRE_Q = 4  # the q-grams of types_of's first filter, against every type at once
TYPE_Q = 8  # the q-grams of its second filter, against the types the first leaves
TYPE_CHUNK = 64  # the types the second filter takes at once, in their order (a sequence's first match ends it)
_BASE = np.full(256, 4, dtype=np.int64)
_BASE[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(4)
_BYTE_BITS = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)


def _encoded(seq):
    """A sequence's characters, upper case, as 0-3 (A, C, G, T) and 4 (any other)."""
    return _BASE[np.frombuffer(seq.upper().encode("ascii", "replace"), dtype=np.uint8)]


def _gram_codes(a, q):
    """An encoded sequence's q-grams of A, C, G and T as numbers (0 to 4**q - 1), and how many of its q-grams hold
    another character."""
    n = len(a) - q + 1
    if n <= 0:
        return np.zeros(0, dtype=np.int64), 0
    other = np.convolve(a == 4, np.ones(q, dtype=np.int64), "valid") > 0
    code = np.zeros(n, dtype=np.int64)
    for i in range(q):
        code = code * 4 + (a[i:i + n] & 3)
    return code[~other], int(other.sum())


def short_grams(seq, q=PRE_Q, a=None):
    """A sequence's q-grams of A, C, G and T (upper case) as counts (4**q of them), and how many of its q-grams hold
    another character (types_of's first filter counts each of those as shared). a: the sequence _encoded."""
    codes, other = _gram_codes(_encoded(seq) if a is None else a, q)
    return np.bincount(codes, minlength=4 ** q).astype(np.int32), other


def gram_set(seq, a=None):
    """types_of's second filter's view of a sequence (since 2026-12-09): its TYPE_Q-grams of A, C, G and T (upper
    case) as a set of bits (packed in uint64s), those it holds more than once and their further copies, and how many
    of its TYPE_Q-grams hold another character. a: the sequence _encoded."""
    codes, other = _gram_codes(_encoded(seq) if a is None else a, TYPE_Q)
    bits = np.zeros(4 ** TYPE_Q, dtype=bool)
    bits[codes] = True
    more = copies = np.zeros(0, dtype=np.int64)
    if len(codes) > np.count_nonzero(bits):
        more, copies = np.unique(codes, return_counts=True)
        more, copies = more[copies > 1], copies[copies > 1] - 1
    return np.packbits(bits, bitorder="little").view(np.uint64), more, copies, other


def _byte_bits(x):
    """The bits set in each row of x (uint64s), by a table of bytes (numpy before 2 has no bitwise_count)."""
    return _BYTE_BITS[x.view(np.uint8)].sum(axis=-1, dtype=np.int64)


def _popcount(x):
    """The bits set in each row of x (uint64s)."""
    if hasattr(np, "bitwise_count"):
        return np.bitwise_count(x).sum(axis=-1, dtype=np.int64)
    return _byte_bits(x)


def types_of(exons):
    """Sequences -> {sequence: type number}, each the first type whose first sequence it is SAME_TYPE identical to,
    the commonest first. A pair the q-gram lemma rules out is not aligned (since 2026-11-12: every pair was, in pure
    Python, and a species of thousands of distinct reads held the package stage for hours): the shorter of a pair (m
    bases), within the e edits SAME_TYPE allows of a stretch of the longer, keeps at least m - q + 1 - q*e of its
    q-grams whole, each one of the longer's. identity decides the others, the types the same.

    The lemma is tested in two filters, each against many types at once (numpy), each q-gram counted as the smaller
    of its two counts: on PRE_Q-grams against every type (since 2026-11-12, later that day), a q-gram holding another
    base than ACGT (either's, the more) counted shared; then on TYPE_Q-grams against the types the first leaves,
    TYPE_CHUNK at a time in their order (since 2026-12-09: the q-grams both hold as sets of bits, then the further
    copies of those either holds more than once), the fewer q-grams holding another base counted shared. Until
    2026-12-09 the second filter took each pair in turn on Python's Counters of 8-grams (~0.2 ms a pair; each type's
    Counter ~190 KB): an assembly's error-rich rDNA array (24,611 distinct copies, 16,148 types) took 16-26 minutes on
    one core, typed at once for its species, its genome's own-species search and its screen, the checks waiting for
    it. Until 2026-11-12 (later) each sequence was tested against each type in turn: an assembly's 10,000 rDNA copies
    with 1-2% errors (each its own type) took ~3.5 hours."""
    counts = exons if isinstance(exons, dict) else collections.Counter(exons)  # a Counter: a pool's task (species_types)
    order = sorted(counts.items(), key=lambda kv: (-kv[1], -len(kv[0]), kv[0]))
    reps, out = [], {}
    if not order:
        return out
    most = max(len(s) for s, _n in order)
    edits = np.array([0] + [max_edits(m, SAME_TYPE) for m in range(1, most + 1)], dtype=np.int64)
    room = min(len(order), 64)  # the types' rows, doubled as they fill
    shorts = np.zeros((room, 4 ** PRE_Q), dtype=np.int16 if most < 2 ** 15 else np.int32)
    mins = np.zeros_like(shorts)  # the first filter's smaller counts, written in place
    sets = np.zeros((room, 4 ** TYPE_Q // 64), dtype=np.uint64)
    # each type's length and q-grams holding another base (PRE_Q's, TYPE_Q's); its TYPE_Q-grams held more than once
    # and their further copies, from more_at[i] to more_at[i + 1] in more and copies
    lengths, others, long_others = (np.zeros(len(order), dtype=np.int64) for _ in range(3))
    more_at, more, copies = np.zeros(len(order) + 1, dtype=np.int64), np.zeros(64, np.int64), np.zeros(64, np.int64)
    extra = np.zeros(4 ** TYPE_Q, dtype=np.int64)  # a sequence's further copies of each TYPE_Q-gram, while tested
    for seq, _n in order:
        a = _encoded(seq)
        v, w = short_grams(seq, a=a)
        v = v.astype(shorts.dtype)
        bits, seq_more, seq_copies, long_w = gram_set(seq, a)
        t = len(reps)
        if t:
            m = np.minimum(len(seq), lengths[:t])
            e = edits[m]
            need = m - PRE_Q + 1 - PRE_Q * e
            shared = np.minimum(shorts[:t], v, out=mins[:t]).sum(axis=1, dtype=np.int32) + np.maximum(others[:t], w)
            # an empty sequence is no type's (identity 0)
            maybe = np.flatnonzero((m > 0) & (e >= 0) & ((need <= 0) | (shared >= need)))
            extra[seq_more] = seq_copies
            for at in range(0, len(maybe), TYPE_CHUNK):
                some = maybe[at:at + TYPE_CHUNK]
                need = m[some] - TYPE_Q + 1 - TYPE_Q * e[some]
                # the q-grams both hold, once each, then their further copies both hold
                shared = _popcount(sets[some] & bits) + np.minimum(long_others[some], long_w)
                lo, n = more_at[some], more_at[some + 1] - more_at[some]
                if len(seq_more) and n.any():
                    ends = np.cumsum(n)
                    at_more = np.arange(ends[-1]) + np.repeat(lo - ends + n, n)
                    both = np.concatenate(([0], np.cumsum(np.minimum(extra[more[at_more]], copies[at_more]))))
                    shared += both[ends] - both[ends - n]
                i = next((i for i in some[(need <= 0) | (shared >= need)].tolist()
                          if identity(seq, reps[i]) >= SAME_TYPE), None)
                if i is not None:
                    out[seq] = i + 1
                    break
            extra[seq_more] = 0
            if seq in out:
                continue
        if t == len(shorts):
            shorts, mins, sets = (np.concatenate([x, np.zeros_like(x)]) for x in (shorts, mins, sets))
        lo, hi = more_at[t], more_at[t] + len(seq_more)
        while hi > len(more):
            more, copies = (np.concatenate([x, np.zeros_like(x)]) for x in (more, copies))
        more[lo:hi], copies[lo:hi], more_at[t + 1] = seq_more, seq_copies, hi
        shorts[t], sets[t] = v, bits
        lengths[t], others[t], long_others[t] = len(seq), w, long_w
        reps.append(seq)
        out[seq] = t + 1
    return out


SLOW_TYPES = 60  # seconds a species' typing takes for species_types to name it


def timed_types(counts):
    """types_of's numbers in the order of counts' sequences, and the seconds it took (a pool's task; since 2026-12-09
    the sequences are not sent back)."""
    began = time.time()
    types = types_of(counts)
    return array.array("i", (types[s] for s in counts)), time.time() - began


class Typings:
    """The 99% typings of rRNA checks run at once (finish's: by species, by the own-species check's genomes and
    sources, by the screen's genomes; since 2026-12-09): a group of 18S that another check has typed, or is typing,
    with the same 18S each as often is not typed again (its types depend on that alone), the second check waiting for
    the first's. A group is known by a digest of its 18S and their counts."""

    def __init__(self):
        self.lock = threading.Lock()
        self.known = {}  # a group's digest -> its types in its 18S' sorted order, or a Future of them while typed

    @staticmethod
    def key(counts):
        """A group's digest (counts: {18S: copies} in the 18S' sorted order)."""
        h = hashlib.blake2b("\n".join(counts).encode(), digest_size=20)
        h.update(array.array("q", counts.values()).tobytes())
        return h.digest()


def species_types(parts, threads=1, log=None, what="species", typings=None):
    """{species: [its records' 18S]} -> {species: types_of's}, the species with more than one distinct 18S typed by a
    pool of `threads` processes, the largest first (since 2026-11-12: one after another, on one core). log: the
    species whose typing took SLOW_TYPES seconds or more (since 2026-11-13: one took hours, unnamed), and how many
    another check typed; what: what the keys are, in its words (screen.representatives': a genome's); typings: a
    Typings of checks run beside this one (since 2026-12-09), a group they type alike typed once."""
    out, many, counts = {}, [], {}
    for sp, seqs in parts.items():
        c = collections.Counter(seqs)
        if len(c) > 1:
            many.append(sp)
            # each distinct 18S once with its count (since 2026-11-13: every copy) to the workers, sorted (since
            # 2026-12-09: the order its types come back in, its group's digest)
            counts[sp] = collections.Counter(dict(sorted(c.items())))
        else:
            out[sp] = {seqs[0]: 1} if seqs else {}
    many.sort(key=lambda sp: -len(parts[sp]))
    mine, theirs, keys = many, [], {}
    if typings is not None:
        keys = {sp: Typings.key(counts[sp]) for sp in many}
        mine = []
        with typings.lock:
            for sp in many:
                got = typings.known.get(keys[sp])
                if got is None:
                    typings.known[keys[sp]] = concurrent.futures.Future()
                    mine.append(sp)
                else:
                    theirs.append((sp, got))

    def typed(sp, types, took):
        out[sp] = dict(zip(counts[sp], types))
        if keys:
            waited, typings.known[keys[sp]] = typings.known[keys[sp]], types
            waited.set_result(types)
        if log and took >= SLOW_TYPES:
            log(f"  rRNA 99% types of {what} {sp}: {len(parts[sp]):,} 18S, {len(types):,} distinct, "
                f"{len(set(types)):,} types: took {util.duration(took)}")
    try:
        if threads > 1 and len(mine) > 1:
            with util.process_pool(min(threads, len(mine))) as pool:
                jobs = {pool.submit(timed_types, counts[sp]): sp for sp in mine}  # the largest first
                for job in concurrent.futures.as_completed(jobs):
                    typed(jobs[job], *job.result())
        else:
            for sp in mine:
                typed(sp, *timed_types(counts[sp]))
    except BaseException as e:
        for sp in mine:  # the checks waiting for these told
            waited = typings.known[keys[sp]] if keys else None
            if isinstance(waited, concurrent.futures.Future) and not waited.done():
                waited.set_exception(e)
        raise
    for sp, got in theirs:  # each typed by another check, or by this one before (a group of the same 18S)
        out[sp] = dict(zip(counts[sp], got.result() if isinstance(got, concurrent.futures.Future) else got))
    if log and theirs:
        log(f"  rRNA 99% types of {len(theirs):,} of {len(many):,} {what} groups ("
            f"{sum(len(parts[sp]) for sp, _g in theirs):,} 18S): as another check typed them")
    return out


def ssu_part(seq, row):
    """A record's 18S: an 18S record whole, an operon's 18S region, else (a read without one found) its first PREFIX."""
    if row["kind"] == "18S":
        return seq
    return next((seq[a:b] for n, a, b in row.get("regions_list") or () if n == "18S"), seq[:PREFIX])


def ssu_exons(seq, row):
    """A record's 18S without its introns (ssu_part less the row's introns_list of the 18S, on the record as its
    regions: a genome's records'; a published read's are not kept): what the own-species check compares beside the
    span (since 2026-11-10; until then the span with its introns alone: vsearch counts an intron's bases as a gap's,
    a 400-base group I intron taking a fifth off the identity to every relative without it)."""
    if row["kind"] == "18S":
        a, b = 0, len(seq)
    else:
        a, b = next(((x, y) for n, x, y in row.get("regions_list") or () if n == "18S"), (None, None))
        if a is None:
            return seq[:PREFIX]
    parts, at = [], a
    for x, y in sorted((x, y) for n, x, y in row.get("introns_list") or () if n == "18S" and a <= x < y <= b):
        parts.append(seq[at:x])
        at = max(at, y)
    return "".join(parts) + seq[at:b]


def clades_of(ncbi, species, cache):
    """{(rank, taxid): {species}} of the species at OWN_RANKS (those NCBI names a taxon of there): the clades an 18S'
    owner is weighed by (verdict)."""
    from . import qc  # noqa: PLC0415
    out = collections.defaultdict(set)
    for sp in species:
        at = qc._ranks(ncbi, sp, cache)  # noqa: SLF001 (qc's cache of a species' ranks)
        for rank in OWN_RANKS:
            if at.get(rank) is not None:
                out[(rank, at[rank])].add(sp)
    return out


def clade_of(sp, clades, ncbi, cache, but=()):
    """A species' clade among the records: the deepest of OWN_RANKS at which a species other than `but` holds an 18S
    -> its species less `but`; empty where none does (a lone lineage)."""
    from . import qc  # noqa: PLC0415
    at = qc._ranks(ncbi, sp, cache)  # noqa: SLF001
    for rank in OWN_RANKS:
        others = clades.get((rank, at.get(rank)), set()) - set(but)
        if others:
            return others
    return set()


def _phyla_apart(ncbi, a, b, cache):
    """Two species of two phyla (both named), else of two groups (groups.group_of)."""
    from . import qc  # noqa: PLC0415
    x, y = (qc._ranks(ncbi, t, cache).get("phylum") for t in (a, b))  # noqa: SLF001
    if x is not None and y is not None:
        return x != y
    from .groups import group_of  # noqa: PLC0415
    groups = [cache[k] if k in cache else cache.setdefault(k, group_of(ncbi, k[1]))
              for k in (("group", a), ("group", b))]  # qc.apart's keys in the cache
    return groups[0] != groups[1]


def _suspect(sp, found, ncbi, cache):
    """Whether an 18S' nearest are all another clade's at FOREIGN_ID or more (found: {species: identity}) -> None
    where its nearest agree with it to the family (t) or nothing tells against it (-), else the species at the top
    identity."""
    from . import qc  # noqa: PLC0415
    if not found:
        return None
    top = max(found.values())
    near = [s for s, i in found.items() if i >= top - NEAR]
    if top < FOREIGN_ID or any(qc.depth(ncbi, sp, s, cache) >= 4 or not qc.apart(ncbi, sp, s, cache) for s in near):
        return None
    return sorted(s for s, i in found.items() if i == top)


def _partner(sp, found, tied, clades, ncbi, cache):
    """The nearest other clade's species of an 18S and the best identity of that species' clade's other species
    (theirs; RELATED at least, else 0) -> (partner, theirs). Of several species at the top identity the one whose
    clade's others hold the sequence nearest, then the lower taxid: no verdict by NCBI's numbering (L6; qc.verdict
    takes the higher taxid)."""
    def theirs(p):  # sp is none of p's clade: they part at the class or above
        clade = clade_of(p, clades, ncbi, cache, (p,))
        return max((i for s, i in found.items() if s in clade and i >= RELATED), default=0.0)
    partner = max(tied, key=lambda p: (theirs(p), -p))
    return partner, theirs(partner)


def searches(sp, found, own, clades, ncbi, cache):
    """The clades an 18S is to be searched among again, each alone (own_species): of a suspect (its nearest all
    another clade's at FOREIGN_ID or more) its own clade and its partners' clades' other species, where the first
    hits hold none of them -> (whether its own clade, [the partners' clades' species]). vsearch's first 32 hits
    need not hold the clades that tell the owner (the audit's L6): they are one species' reads where it has that
    many, and its order of the targets is not the identities' (the simulation of 2026-11-10: the partner's
    family's second species not among them for 76 of 2,810 contaminants)."""
    tied = _suspect(sp, found, ncbi, cache)
    if not tied:
        return False, []
    theirs = []
    for p in tied:
        clade = clade_of(p, clades, ncbi, cache, (p,))
        if clade and not any(s in clade for s in found):
            theirs.append(clade)
    return bool(own) and not any(s in own for s in found), theirs


def verdict(sp, found, own, clades, ncbi, cache):
    """An 18S' own-species verdict (since 2026-11-10; until then qc.verdict's, the coding sequences' rule, by which a
    lineage with no relative among the records was another clade's wherever its 18S was FOREIGN_ID like another
    class' whose family had a second species: 18S is that alike across classes of ctenophores, mosses, green algae,
    yeasts. The simulation of that day on EUKARYOME's species-labelled 18S: of 3,879 species with the others of
    their class taken out qc.verdict called 46 f, this 2, both another organism's 18S; of 18S renamed to another
    class or phylum, as a contaminant is, 55-58% and 58-59%, and their own species' (t) 11 and 3 of 2,747). sp: the
    record's species; found: {species: its best identity} (a hit a species; the record's own species' in another
    genome or source too); own: the species of its own clade (clade_of: the deepest of its family, order and class
    another holder of the 18S is of; empty: a lone lineage); clades: clades_of() the holders -> (own_species, cross).
    - t: its nearest (within NEAR of the top) agree with it to the family or deeper; or, another clade's species the
      nearest, its own clade holds the sequence within MARGIN of the top and its family nearer than the partner's
      clade (the owner of a sequence another clade's record holds too; without the margin a contaminant 91% like
      its label's family and 99% like a lone species was its label's own);
    - f: FOREIGN_ID or more to species all known to part from it at the class or above, its own clade's best MARGIN
      points or more under that (of the contaminants 99.8% are; of the 47 such 18S of species without their family
      or order 21 are not), and the partner's clade's other species nearer than its own clade's (the sequence is
      theirs), or the partner alone in its clade and its own clade's best under RELATED (it holds nothing like
      it). A lone lineage: only at SHARED_ID or more to another phylum's species whose clade's others hold it at
      FOREIGN_ID or more;
    - else undecided, with its partner (cross: shared, the package's cross_shared) where its own clade is MARGIN
      under the top or the top is SHARED_ID."""
    from . import qc  # noqa: PLC0415
    if not found:
        return "-", None
    tied = _suspect(sp, found, ncbi, cache)
    if not tied:
        top = max(found.values())
        agree = any(qc.depth(ncbi, sp, s, cache) >= 4 for s, i in found.items() if i >= top - NEAR)
        return ("t" if agree else "-"), None
    top = found[tied[0]]
    partner, theirs = _partner(sp, found, tied, clades, ncbi, cache)
    shared = partner if top >= SHARED_ID else None
    if not own:
        if shared and theirs >= FOREIGN_ID and _phyla_apart(ncbi, sp, partner, cache):
            return "f", partner
        return "-", shared
    mine = max((i for s, i in found.items() if s in own), default=0.0)
    if top - mine >= MARGIN:
        # the partner's clade's other species hold it nearer; or none is there to tell, and its own clade holds
        # nothing like it (under RELATED: as qc.verdict's own clade that holds the locus and not this sequence)
        lone = mine < RELATED and not clade_of(partner, clades, ncbi, cache, (partner,))
        return ("f" if theirs > mine or lone else "-"), partner
    kin = max((i for s, i in found.items() if qc.depth(ncbi, sp, s, cache) >= 4), default=0.0)
    if kin > theirs:
        return "t", None
    return "-", shared


def own_species(records, ncbi, vsearch, threads=1, searcher=None, log=None, typings=None):
    """The own-species check (module docstring) -> {record: (t, f or -, the other clade's species its 18S is shared
    with or None)}: each genome's 18S types against the 18S of every other genome and source (vsearch
    --usearch_global at 80%, the first 32 hits, of each species the best: until 2026-11-10 every hit, a species of
    many reads all of them), then, where its nearest are all another clade's, against its own clade's and its
    partners' clades' alone where the first hits held none of them (searches), and verdict() decides. records:
    [(name, sequence, row)] (row: accession, source, species_taxid, regions, introns). A published record
    (EUKARYOME's, ROD's; since 2026-11-10, until then not checked: its label its source's, a misnamed read
    high-quality where its part screen found no 99% copy) is checked alike against the genomes' 18S alone: its
    source's other records, labelled by the same hand, vouch for nothing. A genome's (or a source's) 18S are searched
    as one per 99% type (screen.representatives), so that its own copies do not fill the first hits. An 18S with
    introns is searched, and searched against, as its exons and as its span, the better of the two a species
    (since 2026-11-10; until then the span alone: of EUKARYOME's 445 species-labelled 18S with introns 72% were
    their family's by the span, 87% by the exons, 88% by the two; the span too, as the bases between barrnap's
    pieces are 18S where an assembly gap parted them). searcher: a screen.Searcher (finish's: the searches kept and
    shared with other nodes; since 2026-11-13), else one of this function's own; log: each step's time; typings: a
    Typings shared with the checks run beside this one (finish's; since 2026-12-09).

    The genomes' check and the published reads' need none of each other's verdicts (the published reads' search the
    genomes' 18S, not their verdicts) and run at once (since 2026-12-09): until then one after another, the
    published reads' search (45 minutes in the 2026-11-17 build) and suspects waiting for the genomes' (40 and 2.5)."""
    from . import groups, screen  # noqa: PLC0415
    if not vsearch or not records:
        return {}
    began = time.time()

    def said(what):
        if log:
            log(f"  rRNA own-species check: {what}; {util.duration(time.time() - began)} so far")
    ssu = {name: ssu_exons(seq, row)[:2500] or ssu_part(seq, row)[:2500] for name, seq, row in records}
    spans = {name: ssu_part(seq, row)[:2500] for name, seq, row in records}
    spans = {WITH_INTRONS % name: s for name, s in spans.items() if s != ssu[name]}  # of the 18S with introns
    record_of = {WITH_INTRONS % name: name for name in ssu if WITH_INTRONS % name in spans}
    # a record's genome, its RefSeq copy's and every version's one (screen.genome_of; since 2026-11-09: ROD's copy of
    # it was another genome's, a contaminant's operon confirmed by its own copy)
    owner = {name: screen.genome_of(name, row) for name, _s, row in records}
    group = {name: (row["source"], screen.genome_of(name, row)) for name, _s, row in records}
    said(f"{len(ssu):,} 18S prepared")
    reps = screen.representatives({n: s for n, s in ssu.items() if s}, group, threads, log, typings)
    genome_reps = {k for k in reps if group[k][0] == "genome"}
    published_reps = {k for k in reps if group[k][0] != "genome"}
    said(f"{len(ssu):,} 18S, {len(genome_reps):,} genomes' and {len(published_reps):,} published 99% types")
    if not genome_reps:
        return {}
    taxid_of = {name: int(row["species_taxid"]) for name, _s, row in records}
    # the taxa above a group (Eukaryota, Opisthokonta: reads EUKARYOME labels no deeper): a hit of one tells nothing of
    # whose the 18S of a species below it is, neither against its own clade nor for it (since 2026-12-23)
    above = {a for t in groups.rows() for a in ncbi.ancestors(t) if a != t}
    cache, out = {}, {}

    def forms(names):  # the records' 18S, and with its introns where it has some
        return {key: s for k in names for key, s in ((k, ssu[k]), (WITH_INTRONS % k, spans.get(WITH_INTRONS % k)))
                if s}

    def check(phase, names, among, searcher):
        """The verdicts of the records `names` against the records `among` -> {name: (own_species, cross)}."""
        def add(best, hits):  # a hit a species: its best, the record's own genome's and the taxa above it left out
            for query, got in hits.items():
                rep = record_of.get(query, query)
                for i, target in got:
                    t = record_of.get(target, target)
                    if owner[t] != owner[rep] and i > best[rep].get(taxid_of[t], 0.0) and not (
                            taxid_of[t] in above and taxid_of[t] in ncbi.ancestors(taxid_of[rep])):
                        best[rep][taxid_of[t]] = i
        holders = collections.defaultdict(set)  # species -> the genomes and sources holding its 18S
        records_of = collections.defaultdict(list)
        for k in sorted(among):
            holders[taxid_of[k]].add(owner[k])
            records_of[taxid_of[k]].append(k)
        clades = clades_of(ncbi, holders, cache)
        best = {rep: {} for rep in names}
        add(best, searcher.one(f"own_{phase}", forms(sorted(names)), forms(sorted(among)), *OWN_SEARCH))
        said(f"{phase}' 18S searched")
        own, again = {}, collections.defaultdict(set)
        for rep in sorted(names):
            sp = taxid_of[rep]
            # its own species is of its clade where another genome or source holds it
            own[rep] = clade_of(sp, clades, ncbi, cache, () if holders.get(sp, set()) - {owner[rep]} else (sp,))
            mine, theirs = searches(sp, best[rep], own[rep], clades, ncbi, cache)
            # its own clade whole (its own genome's records are no hits): one search for all the clade's suspects
            for species in ([own[rep] | ({sp} & holders.keys())] if mine else []) + theirs:
                again[frozenset(species)].add(rep)
        said(f"{phase}' suspects: {len(again):,} clades to search again")
        asked = sorted(again.items(), key=lambda kv: sorted(kv[0]))
        for got in searcher.many(f"own-species check: {phase}' suspects among their clades", [
                (forms(sorted(queries)), forms([k for s in sorted(species) for k in records_of[s]]))
                for species, queries in asked], *OWN_SEARCH):
            add(best, got)
        verdicts = {rep: verdict(taxid_of[rep], best[rep], own[rep], clades, ncbi, cache) for rep in names}
        said(f"{phase}' verdicts")
        return verdicts

    with tempfile.TemporaryDirectory() as tmp, concurrent.futures.ThreadPoolExecutor(2, "own") as phases:
        searcher = searcher or screen.Searcher(vsearch, threads, tmp, log=log)
        # a published read's against the genomes' alone: a clade only other reads hold does not tell that the
        # read's own clade holds the 18S far from it. The two at once, each its own searches (own_genomes,
        # own_published), the clades' cache shared (each entry one taxon's ranks or group, set once)
        both = [phases.submit(check, "genomes", genome_reps, reps, searcher),
                phases.submit(check, "published", published_reps, genome_reps, searcher)]
        concurrent.futures.wait(both)  # both ended: one's failure raised below
        got = {**both[0].result(), **both[1].result()}
    for rep, result in got.items():
        for member in reps[rep]:
            out[member] = result
    return out


PROKARYOTE_MODELS = ("bacteria", "archaea")  # ssu_model's prokaryote SSU models (a bacterium's or an organelle's)
APART = "prokaryote_ssu"  # rrna/<APART>.tsv and .fna.gz: the records set apart (split_prokaryote)


def split_prokaryote(records):
    """finish's records -> (the package's records, those set apart): since 2026-11-19 a record whose 18S a prokaryote
    SSU model scores best (ssu_model bacteria or archaea: `ssu_prokaryote`) is no eukaryote's rRNA record. It is a
    contaminant's 16S on another contig of the assembly, a symbiont's in a transcriptome, an organelle's on a contig
    not titled so. Until then they stayed among the records, low: the benchmark of 2026-11-18 found that they took
    every bacterial read the 2026-11-17 build's rRNA records placed (73 records, 72 of them from 61 eukaryote
    assemblies and transcriptomes). Set apart, they stay in the package's rrna/prokaryote_ssu.* (write_records)."""
    kept, apart = [], []
    for record in records:
        (apart if record[2].get("ssu_model") in PROKARYOTE_MODELS else kept).append(record)
    return kept, apart


def write_records(folder, records, stem="records"):
    """records [(name, sequence, row)] -> folder/<stem>.fna.gz and <stem>.tsv (RECORD_COLUMNS): records, or since
    2026-11-19 APART (split_prokaryote's)."""
    os.makedirs(folder, exist_ok=True)
    fasta, table = os.path.join(folder, f"{stem}.fna.gz"), os.path.join(folder, f"{stem}.tsv")
    with util.bgzf_open(util.part_of(fasta)) as fa, open(util.part_of(table), "w", newline="\n") as tb:
        tb.write("\t".join(RECORD_COLUMNS) + "\n")
        for name, seq, row in records:
            fa.write(f">{name}\n{seq}\n")
            tb.write("\t".join(str(row.get(c, "-")) if row.get(c) not in (None, "") else "-" for c in RECORD_COLUMNS)
                     + "\n")
    os.replace(util.part_of(fasta), fasta)
    os.replace(util.part_of(table), table)


def finish(records, ncbi, vsearch=None, threads=1, log=None, ssu_models=None, searches=None, progress=None, tmp=None):
    """The checks over all records [(name, sequence, row)] (row: kind, accession, source, species_taxid, taxid,
    regions_list, lsu_complete, label_from) -> the same with their RECORD_COLUMNS filled, sorted by species and name.
    The 99% types are within a species: records labelled by a genus alone (EUKARYOME's) get none (until 2026-11-06 a
    genus of thousands of environmental reads was typed in pure Python for an hour). log: the screen's counts, and
    (since 2026-11-13) each step's time (until then the step said nothing for hours). searches: dict(folder,
    helpers) (eukore_build.qc_searches): the own-species check's and the screen's large vsearch searches kept in
    WORK/qc/rrna_<phase>/ and shared with the helper nodes (screen.Searcher); progress: their progress' maker; tmp:
    the searches' files (the node's disk; default TMPDIR).
    ssu_models: a function of {record: its 18S} -> {record: the SSU model it scores best by} (regions.ssu_models;
    since 2026-11-09: a bacterium's or an organelle's SSU, barrnap's 18S by its eukaryote models alone, is told)."""
    def timed_part(what, make):
        began = time.time()
        got = make()
        if log:
            log(f"  rRNA {what}: took {util.duration(time.time() - began)}")
        return got
    # an 18S over MAX_SSU_LEN: none of the checks (since 2026-11-13), the record kept, low (too_long)
    too_long = {name for name, seq, row in records if len(ssu_part(seq, row)) > MAX_SSU_LEN}
    if too_long and log:
        log(f"  rRNA: {len(too_long):,} records' 18S over {MAX_SSU_LEN:,} bases (e.g. "
            f"{sorted(too_long)[0]}): not typed, searched or screened, low (too_long)")
    every, records = records, [r for r in records if r[0] not in too_long]
    by_species = collections.defaultdict(list)
    for name, seq, row in records:
        if ncbi is None or ncbi.rank.get(int(row["species_taxid"])) == "species":
            by_species[row["species_taxid"]].append((name, ssu_part(seq, row)))
    # a group of 18S two checks type alike (a species of one genome, its genome's own-species and screen groups:
    # often, the 18S the same) typed once (since 2026-12-09)
    typings = Typings()

    def types():
        typed = species_types({sp: [p for _n, p in items] for sp, items in by_species.items()}, threads, log,
                              typings=typings)
        return {name: typed[sp][part] for sp, items in by_species.items() for name, part in items}
    from . import screen as screen_mod  # noqa: PLC0415
    # the four checks need none of each other's results, and read the records alone: at once (since 2026-11-15;
    # until then one after another, each one's typing on this node while the helpers waited for its search), their
    # large searches each in its own folder (screen.Searcher: <folder>_<phase>; regions.ssu_models': its own)
    with tempfile.TemporaryDirectory(dir=tmp) as tmp, concurrent.futures.ThreadPoolExecutor(4) as checks:
        searcher = screen_mod.Searcher(vsearch, threads, tmp, folder=(searches or {}).get("folder"),
                                       helpers=(searches or {}).get("helpers"), progress=progress, log=log,
                                       nodes=(searches or {}).get("nodes", 1))
        parts = {"types": checks.submit(timed_part, f"99% types of {len(by_species):,} species' {len(records):,} "
                                        "records", types),
                 "own": checks.submit(timed_part, "own-species check",
                                      lambda: own_species(records, ncbi, vsearch, threads, searcher, log, typings)),
                 "screen": checks.submit(timed_part, "part screen", lambda: screen_mod.screen(
                     records, ncbi, vsearch, threads, searcher, log, typings))}
        if ssu_models:
            parts["models"] = checks.submit(timed_part, "SSU models (cmsearch)", lambda: ssu_models(
                {name: ssu_part(seq, row) for name, seq, row in records}))
        concurrent.futures.wait(parts.values())  # every check ended: one's failure raised below
        got = {k: f.result() for k, f in parts.items()}
    type_of, own, (screened, counts_), models = got["types"], got["own"], got["screen"], got.get("models", {})
    if log and counts_:
        log("rRNA part screen: " + ", ".join(f"{k} {v}" for k, v in sorted(counts_.items())))
    if log and ssu_models:
        log("rRNA SSU models: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(
            models.values()).items())))
    out = []
    for name, seq, row in every:
        verdict, cross = own.get(name, ("-", None))
        row = dict(row, record=name, length=len(seq), regions=regions_text(row.get("regions_list")),
                   lsu_complete="t" if row.get("lsu_complete") else "f", ambiguous=f"{ambiguous(seq):.4f}",
                   homopolymer=homopolymer(seq), type=type_of.get(name, "-"), own_species=verdict,
                   cross=cross or "-", ssu_model=models.get(name, "-"), telomere=telomere(seq),
                   screen=screened.get(name, "-"), introns=regions_text(row.get("introns_list")), gaps=gaps(seq))
        edge = contig_edge(row)
        row["contig_edge"] = "-" if edge is None else edge
        row["confidence"], row["flags"] = confidence(dict(row, too_long=name in too_long))
        out.append((name, seq, row))
    return sorted(out, key=lambda r: (int(r[2]["species_taxid"]), r[0]))


def without_5s(regions):
    """A unit's regions without its 5S (since 2026-11-20 a record's rRNA is its 18S to its 28S: the 5S a unit takes
    from its spacer, units_of's, is a gene of its own, Pol III's, in the intergenic spacer; it left 1-2 kb of the
    spacer uncovered by any region in a third of the genomes' units)."""
    return [r for r in regions if r[0] != "5S"] or None if regions else regions


ITS2_IN_28S = "its2_in_28s"  # a record's flag that lowers no tier (confidence)


def its2_in_28s(regions):
    """Whether an operon's 28S region begins with its ITS2 (regions [(name, start, end)] or None): no ITS2 among them,
    the 28S starting at the 5.8S's end. So where barrnap's 28S hit reaches back over the 5.8S and ITSx did not find
    both spacers (units_of, refine; 42,223 of the 2,645,832 operons of the 2026-11-17 build have no ITS2), and in a
    lineage without an ITS2 (Microsporidia), whose 28S does start there."""
    at = {n: (a, b) for n, a, b in regions or ()}
    return "28S" in at and "5.8S" in at and "ITS2" not in at and at["28S"][0] == at["5.8S"][1]


def unit_core(row):
    """A genome's extraction row of an rDNA unit cut to its 18S to its 28S (without_5s): its sequence, regions,
    introns and place on the contig (1-based, inclusive; the record on its strand). The extraction keeps its 5S
    (element_counts: copy_numbers.tsv's 5S)."""
    regions = row.get("regions") or ()
    keep = without_5s(regions)
    if row["kind"] != "rDNA" or not keep or len(keep) == len(regions):
        return row
    lo, hi = min(a for _n, a, _b in keep), max(b for _n, _a, b in keep)

    def shift(xs):
        return [(n, a - lo, b - lo) for n, a, b in xs] if xs else xs
    start, end = int(row["start"]), int(row["end"])
    start, end = (start + lo, start + hi - 1) if row["strand"] == "+" else (end - hi + 1, end - lo)
    return dict(row, sequence=row["sequence"][lo:hi], regions=shift(keep), introns=shift(row.get("introns")),
                start=start, end=end)


def genome_records(accession, rows, taxid, species_taxid, source="genome"):
    """A genome's extraction (extract_genome's rows) -> records [(name, sequence, row)], a unit cut to its 18S to its
    28S (unit_core; since 2026-11-20)."""
    out, n = [], collections.Counter()
    for r in map(unit_core, rows):
        n[r["kind"]] += 1
        name = f"{accession}_{r['kind']}_{n[r['kind']]}"
        out.append((name, r["sequence"], dict(kind=r["kind"], accession=accession, source=source, taxid=taxid,
                                              species_taxid=species_taxid, regions_list=r["regions"],
                                              lsu_complete=r["lsu_complete"], label_from="assembly",
                                              contig=r["contig"], start=r["start"], end=r["end"], strand=r["strand"],
                                              contig_length=r.get("contig_length"),
                                              introns_list=r.get("introns"))))
    return out


SAVED = ("kind", "contig", "start", "end", "strand", "regions", "lsu_complete", "contig_length", "introns", "sequence")


def parse_regions(text):
    """regions_text's "name:start-end,..." -> [(name, start, end)], None for "-"."""
    if text in ("-", "", None):
        return None
    return [(p.rpartition(":")[0], int(p.rpartition(":")[2].split("-")[0]), int(p.rpartition(":")[2].split("-")[1]))
            for p in text.split(",")]


def save(folder, rows):
    """A genome's extraction into its done folder (rrna.tsv: SAVED's columns; contig_length and introns since format
    4) -> its counts."""
    with open(os.path.join(folder, "rrna.tsv"), "w", newline="\n") as fh:
        fh.write("\t".join(SAVED) + "\n")
        for r in rows:
            fh.write(f"{r['kind']}\t{r['contig']}\t{r['start']}\t{r['end']}\t{r['strand']}\t{regions_text(r['regions'])}"
                     f"\t{'t' if r['lsu_complete'] else 'f'}\t{r.get('contig_length') or '-'}"
                     f"\t{regions_text(r.get('introns'))}\t{r['sequence']}\n")
    return counts(rows)


def counts(rows):
    """A genome's rRNA as genomes.tsv counts it: 18S spans, rDNA units (those with a whole 28S), the contigs holding
    units."""
    units = [r for r in rows if r["kind"] == "rDNA"]
    return {"18S": sum(r["kind"] == "18S" for r in rows), "rDNA": len(units),
            "rDNA_complete": sum(1 for r in units if r["lsu_complete"]),
            "rDNA_contigs": len({r["contig"] for r in units})}


def element_counts(rows):
    """A genome's rRNA as copy_numbers.tsv counts it (since 2026-11-08) -> {element: (copies, partial)}: rDNA units
    (partial: without a whole 28S), 18S (its spans of MIN_LEN or more, in units or alone, and partial: a unit's 18S
    shorter, at a contig's end: 22 of 1,851 units on the trial of 2026-11-07), the units' 5.8S, 28S (partial: not
    whole) and 5S (an inline 5S alone: 5S arrays elsewhere are not extracted). Copies in the assembly, a lower bound
    (arrays collapse)."""
    units = [r for r in rows if r["kind"] == "rDNA"]
    names = [collections.Counter(n for n, _a, _b in (r.get("regions") or ())) for r in units]
    spans = collections.defaultdict(list)
    for r in rows:
        if r["kind"] == "18S":
            spans[(r.get("contig"), r.get("strand"))].append((r.get("start", 0), r.get("end", 0)))
    short = sum(1 for u, n in zip(units, names) if n["18S"] and not any(
        a <= u.get("end", 0) and u.get("start", 0) <= b for a, b in spans[(u.get("contig"), u.get("strand"))]))
    return {"rDNA_unit": (len(units), sum(1 for r in units if not r["lsu_complete"])),
            "18S": (sum(r["kind"] == "18S" for r in rows) + short, short),
            "5.8S": (sum(n["5.8S"] for n in names), 0),
            "28S": (sum(n["28S"] for n in names),
                    sum(n["28S"] for r, n in zip(units, names) if not r["lsu_complete"])),
            "5S": (sum(n["5S"] for n in names), 0)}


def load(folder):
    """A genome's saved extraction (folder: its done folder, or the packed genome's, store.py) -> extract_genome's
    rows ([] where there is none; contig_length and introns None in one saved before format 4)."""
    from . import store  # noqa: PLC0415
    return loaded(store.table(folder, "rrna.tsv"))


def loaded(table):
    """A genome's saved rrna.tsv's rows (store.table's) -> load's rows."""
    rows = []
    for f in table:
        length = f.get("contig_length", "-")
        rows.append(dict(kind=f["kind"], contig=f["contig"], start=int(f["start"]), end=int(f["end"]),
                         strand=f["strand"], regions=parse_regions(f["regions"]),
                         lsu_complete=f["lsu_complete"] == "t", sequence=f["sequence"],
                         contig_length=int(length) if length.isdigit() else None,
                         introns=parse_regions(f.get("introns", "-")) if "introns" in f else None))
    return rows


def gaps(seq, min_run=GAP_MIN):
    """The runs of min_run Ns or more in a sequence (assembly gaps)."""
    return len(re.findall(f"N{{{min_run},}}", seq.upper()))


def contig_edge(row):
    """A genome's record's bases to its contig's nearer end (None where not known)."""
    length = row.get("contig_length")
    if not length or row.get("start") in (None, "-"):
        return None
    return min(int(row["start"]) - 1, int(length) - int(row["end"]))


def confidence(row):
    """A record's tier and why (rrna/records.tsv's confidence and flags; package.tier's four since 2026-11-09): low
    where a check calls it another organism's or of bad sequence (own_species f, the part screen, ambiguous bases over
    MAX_AMBIGUOUS, a homopolymer of HOMOPOLYMER; since 2026-11-09 an 18S a bacterial or archaeal SSU model scores best:
    `ssu_prokaryote`, a bacterium's or an organelle's; since 2026-11-14 a telomere repeat in it, and the audit's
    flags of a published read (audit.py, chimeras.py): a chimera, a mislabel, a vector inside its rRNA, no rRNA, a cut
    that would leave too little); medium where something may be wrong (an assembly gap in it, at a contig's end, an
    operon without a whole 28S, labelled by its genus alone or since 2026-11-14 by a clade above it, an 18S shared
    with another clade's genome, its owner undecided; since 2026-11-14 the audit's audit.MEDIUM: a chimera cut to its
    own part, an uncertain or recurrent chimera call, DNA beside its rRNA kept); unverified where nothing is wrong but
    its own-species check could not decide (until 2026-11-09 medium; until 2026-11-10 every published read's, not
    checked); else high. Since 2026-12-23 `its2_in_28s` last among the flags, whatever the tier: where its 28S region
    starts (its2_in_28s), nothing against the record."""
    from .package import tier  # noqa: PLC0415
    low, medium, unverified = [], [], []
    if row.get("too_long"):  # its 18S over MAX_SSU_LEN: none of the checks run (since 2026-11-13)
        low.append("too_long")
    if row.get("own_species") == "f":
        low.append("own_species")
    if row.get("screen", "-") not in ("-", ""):
        low.append("screen")
    if row.get("ssu_model") in ("bacteria", "archaea"):
        low.append("ssu_prokaryote")
    if float(row.get("ambiguous") or 0) > MAX_AMBIGUOUS:
        low.append("ambiguous")
    if int(row.get("homopolymer") or 0) >= HOMOPOLYMER:
        low.append("homopolymer")
    if int(row.get("telomere") or 0):  # since 2026-11-14
        low.append("telomere")
    # the audit's flags of a published read (since 2026-11-14: audit.py, chimeras.py), low but audit.MEDIUM's
    from .audit import MEDIUM  # noqa: PLC0415
    extra = list(row.get("flags_extra") or ())
    low += [f for f in extra if f not in MEDIUM]
    if int(row.get("gaps") or 0):
        medium.append("gap")
    edge = row.get("contig_edge")
    if edge not in (None, "-") and int(edge) < EDGE:
        medium.append("contig_edge")
    if row.get("kind") == "rDNA" and row.get("lsu_complete") != "t":
        medium.append("lsu_partial")
    medium += [f for f in extra if f in MEDIUM]
    how = row.get("label_from") or ""
    if how.endswith("_genus"):  # its species not NCBI's (EUKARYOME's)
        medium.append("genus_label")
    elif how.endswith("_upward"):  # labelled by a clade above its genus (since 2026-11-14)
        medium.append("higher_label")
    if row.get("own_species") in ("-", None):
        if row.get("cross") not in (None, "-", ""):
            medium.append("cross_shared")
        else:
            unverified.append("own_species_undecided")
    name, flags = tier(low, medium, unverified)
    if its2_in_28s(row.get("regions_list")):
        flags = ITS2_IN_28S if flags == "-" else f"{flags},{ITS2_IN_28S}"
    return name, flags
