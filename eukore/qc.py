"""The BUSCO copies' checks across species (since 2026-11-05: EukDetect's per-gene QC, done on Eukore's own copies).
Each a column of busco/copies.tsv; a copy failing one is kept and flagged, so that a user chooses.

- own_species: a copy's coding sequence against the same locus' copies of every other species (vsearch, 70% at
  least, the first 32 hits): its nearest (within NEAR points of the best) agreeing with its NCBI lineage to the
  family or deeper: t; at FOREIGN_ID or more and known to part from its lineage at the class or above (apart: a phylum
  or class both name and differ in, else two groups; since 2026-11-09 two lineages NCBI names no rank of to compare,
  sister protists, are not): f (another clade's gene in the assembly: a contaminant, a misidentified genome;
  EukDetect's alien index did this against nr); else -.
  Cross-contamination (since 2026-11-09; until then both genomes holding one sequence were called f, its true owner
  too). A copy near another clade's (its `cross` partner) is told by the two clades' other members (verdict): the
  sequence is the clade's whose other species hold it nearer; where neither holds it near, the clade that holds the
  locus elsewhere and not this sequence is not its owner; where neither tells, the copy is undecided and keeps its
  partner (`cross`: the package's cross_shared flag). A genome with CROSS_MIN copies or more found another clade's of
  one partner phylum (a contaminated genome) has its undecided copies shared with that phylum called f too.
- same_as: the copy is SAME_ID identical to copies of other species: the lowest common ancestor of those among its
  first 32 hits (SEARCH_LIMITS), else - (EukDetect's collapse of copies 99% identical across species: a reader may
  give their reads to that taxon).
- length: a copy's protein against its relatives' (its vsearch hits of other species, LENGTH_RELATIVES or more: their
  median, RELATIVE_RANGE), else its locus' (the median of LOCUS_MIN copies or more, LOCUS_RANGE): short or long, else
  ok. Until 2026-11-09 the bottom and top 5% of its locus (EukDetect dropped them), a tenth of every locus flagged
  whatever its lengths, a clade of longer proteins (a non-animal mitochondrion's rRNA among animals') all of them.
- nearest_id, nearest_depth: the identity of the nearest copy of another species and how deep the nearest species'
  lineages agree with the copy's (depth: 0 none .. 5 genus), None where none is 70% identical: not a column, the
  benchmarks' (benchmarks.py's resolution.tsv).
"""

import argparse
import collections
import concurrent.futures
import contextlib
import functools
import glob
import gzip
import hashlib
import importlib
import itertools
import os
import pickle
import re
import shutil
import sys
import tempfile
import time

from . import util, versions

NEAR = 1.0
FOREIGN_ID = 90.0
SAME_ID = 99.0
MIN_ID = 0.7
RANKS = ("phylum", "class", "order", "family", "genus")
LENGTH_RELATIVES = 3
RELATIVE_RANGE = (0.75, 1.33)
LOCUS_MIN = 5
LOCUS_RANGE = (0.5, 2.0)
CROSS_MIN = 3
SEARCHED = "loci searched (vsearch)"
SEARCH_LIMITS = (32, 256)       # vsearch's --maxaccepts and --maxrejects of a locus' search
SEARCH_OPTIONS = ("--self",)
SEARCH_RECORD = versions.major("qc_search")  # what makes a kept search (searched_loci): versions.STEPS
SEARCH_POLL = 30                # seconds between looks at the loci other nodes search
# The bases of a copy compared across species (check; since 2026-11-17): its first CHECK_BASES. vsearch aligns two
# sequences whole, and past some 5 kb each it leaves its fast aligner. The 2026-11-17 build's organelle step took
# 6 h 01 m, its 149 searches the final node and its helpers till the stage's end: an rRNA gene with its introns (a
# fungus' mitochondrial LSU: of RefSeq's 695, 4.4 kb at the median, 247 over 5 kb, the longest 43 kb) or a gene's
# span where no coding sequence is known cost 39 core-seconds a query against RefSeq's 17,805 mitochondrial LSU, an
# animal's 1.2, and each long record among a query's candidates its share of that. Cut to 5,000 bases: 2.4 and 0.3
# core-seconds, the own-species verdict the same for 359 of 360 queries drawn (30 a kingdom of SSU, LSU and COX1; one
# fungal LSU undecided where it agreed); --maxrejects 32 in place of 256 saved less and changed 8 of the 360. RPB1's
# coding sequences (5.3 kb; 31% of the BUSCO check's node time in the 2026-11-16 build) the same: 11 core-seconds a
# query whole, 0.8 cut, the nearest other copy the same for 27 of 28 (34 copies; not measured on a whole build).
# Every other locus' coding sequences are shorter and compared whole, their kept searches as they were; the length
# check reads the whole sequences' lengths.
CHECK_BASES = 5000


def spliced(copy, features):
    """A copy's coding sequence: its exons joined (features [(kind, start, end)] on the copy), the bases of its
    frameshifts (loci.frameshift_features, since 2026-11-06) left out."""
    shifted = {i for k, s, e in features if k == "frameshift" for i in range(int(s), int(e))}
    exons = sorted((int(s), int(e)) for k, s, e in features if k == "exon")
    if not shifted:
        return "".join(copy[s:e] for s, e in exons)
    return "".join(copy[i] for s, e in exons for i in range(s, e) if i not in shifted)


def lca(ncbi, taxids):
    """The lowest common ancestor of taxids, those not in the taxonomy left out (a reference's taxid NCBI deleted since:
    until 2026-11-06 it made every LCA it was in None)."""
    paths = [p for p in (list(ncbi.ancestors(ncbi.merged.get(t, t))) for t in taxids) if p]
    if not paths:
        return None
    common = set(paths[0]).intersection(*map(set, paths[1:]))
    return next((t for t in paths[0] if t in common), None)


def _ranks(ncbi, t, cache):
    return cache[t] if t in cache else cache.setdefault(t, ncbi.rank_ids(t))


def depth(ncbi, a, b, cache=None):
    """How deep two species' NCBI lineages agree: 0 none .. 5 genus; by taxid, to the first rank both name and differ
    at (until 2026-11-06 by name and the deepest match: two homonym genera of two kingdoms agreed to the genus). 0 says
    no more than that no named rank is shared (apart() whether they are known to part). cache: a dict for
    ncbi.rank_ids of many pairs."""
    cache = {} if cache is None else cache
    ra, rb = _ranks(ncbi, a, cache), _ranks(ncbi, b, cache)
    out = 0
    for i, r in enumerate(RANKS):
        x, y = ra.get(r), rb.get(r)
        if x is None or y is None:
            continue
        if x != y:
            break
        out = i + 1
    return out


def apart(ncbi, a, b, cache=None):
    """Whether two species' lineages are known to part at the class or above (since 2026-11-09): a phylum or class
    both name and differ in; naming none of them to compare, two groups (groups.group_of: Fungi and Metazoa,
    Stramenopiles and Alveolata), unless they share a named order, family or genus. Two sister protists whose genera
    alone NCBI ranks are not (depth gives them 0: until 2026-11-09 another clade's)."""
    cache = {} if cache is None else cache
    ra, rb = _ranks(ncbi, a, cache), _ranks(ncbi, b, cache)
    compared = False
    for r in ("phylum", "class"):
        x, y = ra.get(r), rb.get(r)
        if x is not None and y is not None:
            if x != y:
                return True
            compared = True
    if compared or any(ra.get(r) is not None and ra.get(r) == rb.get(r) for r in ("order", "family", "genus")):
        return False
    from .groups import group_of  # noqa: PLC0415
    key = ("group", a), ("group", b)
    ga = cache[key[0]] if key[0] in cache else cache.setdefault(key[0], group_of(ncbi, a))
    gb = cache[key[1]] if key[1] in cache else cache.setdefault(key[1], group_of(ncbi, b))
    # a taxon above the other's (since 2026-12-23: a read EUKARYOME labels Eukaryota alone) parts from it nowhere
    return ga != gb and a not in ncbi.ancestors(b) and b not in ncbi.ancestors(a)


def clade_key(ncbi, taxid, cache=None):
    """A species' phylum taxid, else its group (cross-contamination's partners counted by it)."""
    cache = {} if cache is None else cache
    ph = _ranks(ncbi, taxid, cache).get("phylum")
    if ph is not None:
        return ph
    from .groups import group_of  # noqa: PLC0415
    return group_of(ncbi, taxid)


def families(ncbi, species, cache=None):
    """{family taxid: {species}} of species (those NCBI names a family of): who else of a species' family holds a
    locus (verdict's own and partner clades)."""
    cache = {} if cache is None else cache
    out = collections.defaultdict(set)
    for sp in species:
        fam = _ranks(ncbi, sp, cache).get("family")
        if fam is not None:
            out[fam].add(sp)
    return out


def verdict(sp, found, ncbi, cache, members, near=NEAR, foreign_id=FOREIGN_ID, related=0.0):
    """A copy's own-species verdict (module docstring), sp: its species; found: its hits of other species [(identity
    %, species)]; members: families() of the species holding the locus -> (own_species t, f or -, cross: the partner
    species where the copy is undecided between its clade and another's, or another's, else None, the top identity
    or None, the agreement depth of the nearest or None). related: the identity under which a clade's other member
    does not hold the sequence when the two clades are weighed (since 2026-11-10, the 18S' rrna.RELATED: at 80% an
    18S is any eukaryote's, and a copy 99% another family's was its own clade's where that family had no other genome
    and its own clade's 18S was 80% like it). The 18S' check has a rule of its own since that day (rrna.verdict: a
    lone lineage's 18S is not another clade's, of two species at the top identity the partner is not the higher
    taxid): this one is the coding sequences', as it was."""
    if not found:
        return "-", None, None, None
    top = max(i for i, _s in found)
    near_ = {s for i, s in found if i >= top - near}
    agree = max(depth(ncbi, sp, s, cache) for s in near_)
    if agree >= 4:
        return "t", None, top, agree
    # a species alone in its family among those holding the locus (since 2026-11-14: half of the 2026-11 build's
    # 247,525 undecided BUSCO copies were such, no relative near enough to agree at the family): its nearest all of its
    # own order is its own clade's sequence
    fam = _ranks(ncbi, sp, cache).get("family")
    alone = fam is None or not (members.get(fam, set()) - {sp})
    if alone and agree >= 3 and all(depth(ncbi, sp, s, cache) >= 3 for s in near_):
        return "t", None, top, agree
    if top < foreign_id or not all(apart(ncbi, sp, s, cache) for s in near_):
        return "-", None, top, agree
    partner = max(found)[1]  # the nearest other clade's species

    def held(x, ranks):
        fam = ranks.get("family")
        return fam is not None and bool(members.get(fam, set()) - {x, sp, partner})
    own = max((i for i, s in found if i >= related and depth(ncbi, sp, s, cache) >= 4), default=0.0)
    theirs = max((i for i, s in found if i >= related and s not in (sp, partner)
                  and depth(ncbi, partner, s, cache) >= 4), default=0.0)
    if theirs > own:  # the partner's clade holds the sequence nearer than the copy's own: another organism's
        return "f", partner, top, agree
    if own > theirs:  # its own clade holds it nearer: the copy is the sequence's owner, the partner's a contaminant
        return "t", None, top, agree
    mine, its = held(sp, _ranks(ncbi, sp, cache)), held(partner, _ranks(ncbi, partner, cache))
    if mine and not its:  # its own clade holds the locus, not near this sequence; the partner's cannot tell
        return "f", partner, top, agree
    if its and not mine:  # the partner's clade holds the locus, not near this sequence: not theirs, the copy's
        return "-", None, top, agree
    return "-", partner, top, agree  # neither tells: undecided, shared with another clade


def check(copies, species_of, ncbi, vsearch=None, threads=1, protein_length=None, extra=None, progress=None,
          searches=None, pairs=None, drop=None):
    """copies: {(accession, locus): coding sequence}; species_of: {accession: species taxid}; protein_length:
    {(accession, locus) or extra's key: length}; extra: {(accession, locus, k): coding sequence} checked against the
    copies but not among them (since 2026-11-09: a Duplicated locus' other copies, package.collect's choice by
    lineage) -> {key: dict(own_species, cross, same_as, length, nearest_id, nearest_depth)} of the copies and extra.
    progress: a function (what, weights) -> util.Progress, the loci's vsearch searches reported by it (since
    2026-11-11: hours of them said nothing), each locus by its weight() (until 2026-12-09 its copies squared).
    searches: dict(folder, helpers) (searched_loci; since 2026-11-11): each locus' search kept in the folder, shared
    with other nodes. pairs (since
    2026-11-28): a dict, given, filled with the species pairs' identities (`identities`: species_pairs.Identities of
    the copies' hits) and each species' loci (`loci`: {species: set of loci}; species_pairs.py's table). drop (since
    2026-12-09; with pairs): a function of the filled pairs -> species taxids left out (dropped.twins): their copies are
    then left out of everything after the searches, `out` holding none of their keys, the pairs measured without them
    (pairs' `dropped`: those taxids)."""
    extra = extra or {}
    keys = list(copies) + list(extra)
    out = {k: dict(own_species="-", cross=None, same_as="-", length="ok", nearest_id=None, nearest_depth=None)
           for k in keys}
    by_locus, extra_of = collections.defaultdict(dict), collections.defaultdict(dict)
    for (acc, locus), cds in copies.items():
        if cds:
            by_locus[locus][acc] = cds[:CHECK_BASES]
    for (acc, locus, k), cds in extra.items():
        if cds:
            extra_of[locus][f"{acc}#{k}"] = cds[:CHECK_BASES]
    lengths = dict(protein_length or {})
    for k in keys:
        lengths.setdefault(k, len(copies.get(k) or extra.get(k) or "") // 3)

    def key_of(name, locus):
        acc, _hash, k = name.partition("#")
        return (acc, locus, int(k)) if k else (acc, locus)
    # each locus' hits: its searches' [(query, target, identity %)], or its kept parts' files [(folder, base)], read
    # by the locus' own task (check_locus)
    sources = {}
    if vsearch:
        todo = [(locus, {**seqs, **extra_of.get(locus, {})}, seqs if extra_of.get(locus) else None)
                for locus, seqs in by_locus.items() if len({species_of[a] for a in seqs}) >= 2]
        if searches:  # each locus' search kept, and shared with other nodes (since 2026-11-11)
            # a large locus in parts against its copies (since 2026-11-15: split_todo), so that no node holds one alone
            parts, locus_of = split_todo(todo, searches.get("nodes", 1))
            got = searched_loci(parts, vsearch, threads, searches["folder"], searches.get("helpers"), progress,
                                scratch=searches.get("scratch"), log=searches.get("log"),
                                prune=searches.get("prune", True), read=False)
            for part, base in got.items():
                sources.setdefault(locus_of[part], []).append((searches["folder"], base))
        else:
            shown = progress(SEARCHED, [weight(q, d) for _l, q, d in todo]) if progress and todo else None
            for locus, queries, db in todo:
                sources[locus] = util.vsearch_global(vsearch, queries, queries if db is None else db, MIN_ID,
                                                     threads, *SEARCH_LIMITS, list(SEARCH_OPTIONS))
                if shown:
                    shown.step(weight(queries, db))
    # the pass after the searches a locus at a time (since 2026-12-09: check_locus), by a pool of `threads` processes
    # where the hits are kept files, each task reading its locus' own: until then this process read every part's hits
    # (the 2026-11-16 build's 899 parts, one after another from the WORK's file system), held them all (38 GB more)
    # and went through them on one core, the final job at 0.3-0.4 cores for some 20 minutes
    names_of = {locus: list(itertools.chain(seqs, extra_of.get(locus, ()))) for locus, seqs in by_locus.items()}
    species = {locus: {n.partition("#")[0]: species_of[n.partition("#")[0]] for n in names}
               for locus, names in names_of.items()}
    largest = sorted(by_locus, key=lambda locus: -len(names_of[locus]))  # first: the pool's last tasks short ones
    with util.forked_pool(min(threads, len(sources)) if searches else 1) as pool:
        # the taxonomy a pool's task is sent: the species' lineages alone, pickled once (not the whole taxonomy's
        # millions of taxa: Python 3.14's workers start from a server process, not as forks of this one)
        taxonomy = ncbi if pool is None else pickle.dumps(
            lineages(ncbi, {sp for of in species.values() for sp in of.values()}), protocol=pickle.HIGHEST_PROTOCOL)

        def passed(gone, rows=True, held=False):
            """check_locus of every locus, gone's species left out -> ({locus: its copies' results}, {locus: the
            hits the species pairs keep} where held)."""
            def task(locus):
                def kept(names):
                    return [n for n in names if not gone or int(species[locus][n.partition("#")[0]]) not in gone]
                return dict(locus=locus, source=sources.get(locus, ()), files=bool(searches),
                            names=kept(by_locus[locus]), extra=kept(extra_of.get(locus, ())), species=species[locus],
                            lengths={n: lengths[key_of(n, locus)] for n in names_of[locus]}, taxonomy=taxonomy,
                            gone=gone, rows=rows, verdicts=bool(vsearch), pairs=held)
            rows_of, pairs_of = {}, {}
            for locus, its_rows, its_pairs in util.ordered(check_locus, map(task, largest), pool=pool):
                rows_of[locus] = its_rows
                if its_pairs:
                    pairs_of[locus] = its_pairs
            return rows_of, pairs_of
        if pairs is None:
            rows_of = passed(set())[0]
        else:  # the species pairs' identities and loci (since 2026-11-28: species_pairs.py)
            from . import species_pairs  # noqa: PLC0415
            loci = collections.defaultdict(set)
            for locus, seqs in by_locus.items():
                for acc in seqs:
                    loci[int(species_of[acc])].add(locus)
            pairs["loci"] = dict(loci)
            rows_of, held = passed(set(), rows=not drop, held=True)
            pairs["identities"] = species_pairs.from_check(held, species_of)
            # species dropped on their pairs (since 2026-12-09: dropped.twins, the isolate twins), after the
            # searches: their copies left out of the lengths, the verdicts and the pairs, as if never searched, but
            # for a copy whose first 32 hits (SEARCH_LIMITS) held so many of them that its others are too few or none
            gone = {int(s) for s in drop(pairs)} if drop else set()
            pairs["dropped"] = gone
            if drop:  # the copies' results without them (a second pass, its tasks reading their hits again)
                rows_of, held = passed(gone, held=bool(gone))
            if gone:
                for k in [k for k in out if int(species_of[k[0]]) in gone]:
                    del out[k]
                pairs["identities"] = species_pairs.from_check(held, species_of)
                pairs["loci"] = {sp: lo for sp, lo in pairs["loci"].items() if sp not in gone}
    for locus, its_rows in rows_of.items():
        for name, changed in its_rows.items():
            out[key_of(name, locus)].update(changed)
    if not vsearch:
        return out
    cache = {}
    # a contaminated genome (CROSS_MIN copies or more another clade's, of one partner phylum): its undecided copies
    # shared with that phylum are its contaminant's too
    foreign = collections.Counter((k[0], clade_key(ncbi, r["cross"], cache)) for k, r in out.items()
                                  if len(k) == 2 and r["own_species"] == "f" and r["cross"])
    for k, r in out.items():
        if r["own_species"] == "-" and r["cross"] and foreign[(k[0], clade_key(ncbi, r["cross"], cache))] >= CROSS_MIN:
            r["own_species"] = "f"
    return out


def check_locus(task):
    """One locus' share of check after its searches (since 2026-12-09 a task of its own, a pool's where the hits are
    kept files): task dict(locus, source (its hits [(query, target, identity %)], or with files its kept parts
    [(folder, base)], read here), names (its copies' accessions), extra (its other copies' `accession#k`), species ({accession:
    species taxid}, the left out's too), lengths ({name: protein length}), taxonomy (ncbi.Ncbi, or lineages()' pickled),
    gone (species taxids left out: their copies neither queries nor targets), rows (the copies' results wanted),
    verdicts (own_species and same_as too: vsearch searched), pairs (the hits species_pairs keeps wanted)) -> (locus,
    {name: the results check changes}, {query: [(identity, target)]} of species_pairs.RECORD_MIN or more, where
    pairs)."""
    locus, species_of, gone = task["locus"], task["species"], task["gone"]

    def species(name):
        return species_of[name.partition("#")[0]]
    found = {}  # {query: [(identity, target)]}, other species, those left out of neither
    for hits in (read_hits(*f) for f in task["source"]) if task["files"] else (task["source"],):
        for q, t, ident in hits:
            if species(q) != species(t) and (not gone or (int(species(q)) not in gone and int(species(t)) not in gone)):
                found.setdefault(q, []).append((ident, t))
    held = None
    if task["pairs"]:
        from .species_pairs import RECORD_MIN  # noqa: PLC0415  (its from_check keeps no hit under it)
        held = {q: kept for q, hits in found.items() if (kept := [(i, t) for i, t in hits if i >= RECORD_MIN])}
    rows = collections.defaultdict(dict)
    if not task["rows"]:
        return locus, {}, held
    lengths, names = task["lengths"], task["names"]
    values = sorted(lengths[a] for a in names)  # lengths: against the copy's relatives', else the locus'
    middle = values[len(values) // 2] if len(values) >= LOCUS_MIN else None
    for name in itertools.chain(names, task["extra"]):
        n = lengths[name]
        relatives = sorted(lengths[t] for _i, t in found.get(name, ()))
        if len(relatives) >= LENGTH_RELATIVES:
            ref, (lo, hi) = relatives[len(relatives) // 2], RELATIVE_RANGE
        elif middle:
            ref, (lo, hi) = middle, LOCUS_RANGE
        else:
            continue
        rows[name]["length"] = "short" if n < lo * ref else "long" if n > hi * ref else "ok"
    if task["verdicts"]:
        ncbi = task["taxonomy"]
        ncbi = pickle.loads(ncbi) if isinstance(ncbi, bytes) else ncbi
        cache = {}
        members = families(ncbi, {species_of[a] for a in names}, cache)
        for name, hits in found.items():
            sp = species(name)
            row = rows[name]
            row["own_species"], row["cross"], row["nearest_id"], row["nearest_depth"] = verdict(
                sp, [(i, species_of[t]) for i, t in hits], ncbi, cache, members)
            same = {species_of[t] for i, t in hits if i >= SAME_ID}
            if same:
                row["same_as"] = str(lca(ncbi, same | {sp}))
    return locus, dict(rows), held


def lineages(ncbi, taxids):
    """The taxonomy of taxids' lineages alone (since 2026-12-09): an ncbi.Ncbi of their taxa's parents and ranks and of
    the merged taxids among them, all that check_locus asks of one (ancestors, rank_ids, lca, groups.group_of), sent to
    a pool's tasks in place of the whole taxonomy."""
    from .ncbi import Ncbi  # noqa: PLC0415
    sub = Ncbi.__new__(Ncbi)
    sub.parent, sub.rank, sub.name, sub.merged, sub.gencode, sub.mgcode, sub.pgcode = {}, {}, {}, {}, {}, {}, {}
    sub.synonyms = collections.defaultdict(list)
    for taxid in {x for t in taxids for x in (t, int(t))}:  # as given, and as groups.classify reads it
        if taxid in ncbi.merged:
            sub.merged[taxid] = ncbi.merged[taxid]
        for t in ncbi.ancestors(ncbi.merged.get(taxid, taxid)):
            if t in sub.parent:  # its lineage above is in already
                break
            sub.parent[t] = ncbi.parent[t]
            if t in ncbi.rank:
                sub.rank[t] = ncbi.rank[t]
    return sub


def cross_summary(rows, ncbi):
    """A genome's copies' rows (own_species, cross) -> (copies called another clade's, the LCA of their partners or
    -): genomes.tsv's foreign_copies and foreign_source (since 2026-11-09)."""
    partners = [int(r["cross"]) for r in rows if r.get("own_species") == "f" and r.get("cross") not in (None, "-", "")]
    n = sum(1 for r in rows if r.get("own_species") == "f")
    return n, (lca(ncbi, set(partners)) or "-") if partners else "-"


# --- the loci's searches, kept and shared by several nodes (since 2026-11-11) --------------------------------------
# A locus' search of all its copies (some 30,000) took the package stage's node for hours, one locus after another.
# With searches (check's), each search is kept in a folder of the WORK (WORK/qc/<kind>/), named by the locus and a
# digest of its sequences and the search's options: a rerun with the same copies reads it (the package stage again,
# after a failure later on), a locus whose copies changed is searched again. helpers, given, are other nodes (a SLURM
# array, tools/eukore.sh's qc): the loci's input files are written into the folder first, the helpers started, and
# every node then claims a locus at a time (genomes.claimed_file: a killed node's locus taken over), the largest first.
# The node that wrote them waits for the others' last loci, then reads them all. Files of a folder:
#   <locus>.<digest>.q.fna, .db.fna   a locus' queries and (where not the queries) its database, gone once searched
#   <locus>.<digest>.hits.gz          its hits: query, target, identity %
#   .<locus>.<digest>.claim           the node searching it
#   db.<digest>.fna                   a database several searches share (Shared; since 2026-11-13), gone at the end
#   todo.tsv                          the loci to search, the largest first (what the helpers read): a line a search,
#                                     its name and weight, and (since 2026-11-13) its identity, --maxaccepts,
#                                     --maxrejects, further options (- for none) and shared database file (- for none)
# Since 2026-11-13 the rRNA checks' searches go the same way (screen.Searcher): each its own settings (Params), a large
# one split by its queries into searches against one shared database (a query's hits are the same whoever else is
# searched with it).


class Params(tuple):
    """A search's settings: (identity, --maxaccepts, --maxrejects, further options); DEFAULT the loci's."""
    __slots__ = ()

    def __new__(cls, ident=MIN_ID, accepts=SEARCH_LIMITS[0], rejects=SEARCH_LIMITS[1], options=SEARCH_OPTIONS):
        return super().__new__(cls, (ident, accepts, rejects, tuple(options)))

    def text(self):
        """What search_key hashes: for DEFAULT the text of before 2026-11-13 (the loci's kept searches stay)."""
        ident, accepts, rejects, options = self
        return f"{SEARCH_RECORD}\t{ident}\t{(accepts, rejects)}\t{options}\n"

    def columns(self):
        ident, accepts, rejects, options = self
        return [str(ident), str(accepts), str(rejects), " ".join(options) or "-"]

    @classmethod
    def of_columns(cls, fields):
        """todo.tsv's columns after a search's weight (none: DEFAULT)."""
        if len(fields) < 4:
            return DEFAULT
        return cls(float(fields[0]), int(fields[1]), int(fields[2]), () if fields[3] == "-" else fields[3].split())


DEFAULT = Params()
CM_RECORD = versions.major("qc_cmsearch")  # what makes a kept cmsearch part (CmParams): versions.STEPS


CMALIGN_RECORD = versions.major("qc_cmalign")  # what makes a kept cmalign part (CmalignParams): versions.STEPS


class CmalignParams(tuple):
    """A cmalign part's settings (since 2026-11-13: the 18S variable regions, regions.run): the model's file (on the
    file system the helpers share), its digest, and the regions' model columns (regions.cols_text). Its hits: (key,
    ok/own/left, regions or cmalign's words) (regions.align_file)."""
    __slots__ = ()

    def __new__(cls, cm, digest, cols):
        return super().__new__(cls, (cm, digest, cols))

    def text(self):
        from . import regions  # noqa: PLC0415
        return (f"cmalign\t{CMALIGN_RECORD}\t{self[1]}\t{self[2]}\t{regions.MXSIZE}\t{regions.SLACK}\t"
                f"{regions.MAX_SSU}\t{regions.BATCH}\n")

    def columns(self):
        return ["cmalign", self[0], self[1], self[2]]


class CmParams(tuple):
    """A cmsearch part's settings (since 2026-11-13: the SSU models' search, regions.ssu_models): the models' file (on
    the file system the helpers share) and its digest, the options util.CMSEARCH_OPTIONS'. Its hits: (sequence, model
    accession, bits) (util.cmsearch_hits)."""
    __slots__ = ()

    def __new__(cls, cm, digest):
        return super().__new__(cls, (cm, digest))

    def text(self):
        return f"cmsearch\t{CM_RECORD}\t{self[1]}\t{util.CMSEARCH_OPTIONS}\n"

    def columns(self):
        return ["cmsearch", self[0], self[1], "-"]


MAP_RECORD = versions.major("qc_window_screen")  # what makes a kept window-screen part (MapParams): versions.STEPS
UCHIME_RECORD = versions.major("qc_uchime")  # what makes a kept UCHIME part (UchimeParams): versions.STEPS


class MapParams(tuple):
    """A window-screen part's settings (since 2026-11-14: chimeras.window_screen's first pass): the windows' step and
    minimap2's preset; the queries are 18S cut into windows by the part (chimeras.map_file), the database the
    genomes' 18S (Shared). Its hits: (window, target, matches, block, covered)."""
    __slots__ = ()

    def __new__(cls, step, preset="asm20"):
        return super().__new__(cls, (int(step), preset))

    def text(self):
        from . import chimeras  # noqa: PLC0415
        return (f"minimap2\t{MAP_RECORD}\t{chimeras.WINDOW}\t{self[0]}\t{self[1]}\t"
                f"{chimeras.PRESETS[self[1]]}\n")

    def columns(self):
        return ["minimap2", str(self[0]), self[1], "-"]


class UchimeParams(tuple):
    """A UCHIME part's settings (since 2026-11-14: chimeras.uchime_screen): none; its queries the part's distinct 18S,
    the database (Shared) every distinct 18S, the part's own left out of it by the part (chimeras.uchime_file). Its
    hits: (query, parent A, parent B, score, crossover, the start's parent)."""
    __slots__ = ()

    def __new__(cls):
        return super().__new__(cls, ())

    def text(self):
        return f"uchime\t{UCHIME_RECORD}\n"

    def columns(self):
        return ["uchime", "-", "-", "-"]


class Shared:
    """A database several searches of a folder share ({name: sequence}), written once as db.<digest>.fna."""
    def __init__(self, seqs):
        self.seqs = seqs
        h = hashlib.sha1()
        for name in sorted(seqs):
            h.update(f"{name}\t{seqs[name]}\n".encode())
        self.digest = h.hexdigest()[:20]
        self.file = f"db.{self.digest}.fna"


def bases(seqs):
    """The bases of sequences {name: sequence} a search compares: each up to CHECK_BASES."""
    return sum(min(len(s), CHECK_BASES) for s in seqs.values() if s)


def weight(queries, db=None):
    """A search's share of the work: its queries' bases times its database's (db: the queries where None, a Shared
    one's sequences), each sequence's up to CHECK_BASES: the heaviest searched first (searched_loci, the helpers'
    todo.tsv), the time left said by it. Since 2026-12-09; until then a search's sequences squared, blind to their
    lengths and to the database a part shares: a part of RPB1 (5 kb coding sequences, some 5,000 against the locus'
    whole set) weighed less than a whole locus of 7,000 short ones. The 2026-11-16 build's RPB1_1 began 29 minutes into
    the BUSCO searches and took 14; in the 2026-11-17 build's, RPB1_2 took 14 minutes and the final node sat at 0
    cores for 20 minutes while the helpers held their last parts."""
    db = db.seqs if isinstance(db, Shared) else db
    own = bases(queries)
    return own * (own if db is None or db is queries else bases(db))


# A locus' search in parts (since 2026-11-15): one task a locus left a node, a helper of few threads among them, with a
# large locus for hours while the others waited (the 2026-11 build's final job: 1 h 27 m at 0 cores for one BUSCO
# locus; its benchmarks: 3 h 36 m for the 18S resolution's one search). A locus of PART_MIN queries or more is split
# by its queries into PER_NODE parts for each node searching (the final job and its helpers), each of PART_MIN at
# least, against the locus' copies as one Shared database: a query's hits depend on the database alone, so that the
# parts' hits are the locus' (as the rRNA checks' searches, screen.search_parts).
PER_NODE = 3
PART_MIN = 5000


def query_parts(names, nodes=1):
    """names (sorted) -> [[name]]: PER_NODE parts for each node, fewer where a part would hold under PART_MIN,
    interleaved (part i every n-th name from the i-th) so that each holds some of every clade."""
    n = min(max(1, PER_NODE * max(1, nodes)), max(1, len(names) // PART_MIN))
    return [names[i::n] for i in range(n)] if names else []


def split_todo(todo, nodes=1):
    """check's searches [(locus, queries, db or None: the queries)] -> (searches, {search name: its locus}): a locus
    of query_parts' several parts as `<locus>~<i>` searches of a part's queries against the locus' copies (Shared),
    a smaller one as it was (its kept search the same)."""
    out, locus_of = [], {}
    for locus, queries, db in todo:
        parts = query_parts(sorted(queries), nodes)
        if len(parts) <= 1:
            out.append((locus, queries, db))
            locus_of[locus] = locus
            continue
        shared = Shared(queries if db is None else db)
        for i, part in enumerate(parts, 1):
            name = f"{locus}~{i}"
            out.append((name, {n: queries[n] for n in part}, shared))
            locus_of[name] = locus
    return out, locus_of


def search_key(queries, db=None, params=DEFAULT):
    """The digest of a locus' search: SEARCH_RECORD, the options, its queries and database (None: the queries; a
    Shared one by its digest)."""
    h = hashlib.sha1(params.text().encode())
    for part in (queries,) + (() if db is None else (db,)):
        h.update(b">\n")
        if isinstance(part, Shared):
            h.update(f"shared {part.digest}\n".encode())
            continue
        for name in sorted(part):
            h.update(f"{name}\t{part[name]}\n".encode())
    return h.hexdigest()[:20]


def search_base(locus, queries, db=None, params=DEFAULT):
    """A locus' search's name in its folder: the locus (its characters a file name takes) and search_key."""
    return re.sub(r"[^A-Za-z0-9_-]", "_", str(locus)) + "." + search_key(queries, db, params)


def search_files(folder, base):
    """(queries, database, hits, claim) of a locus' search named base."""
    p = os.path.join(folder, base)
    return p + ".q.fna", p + ".db.fna", p + ".hits.gz", os.path.join(folder, f".{base}.claim")


def _write_fasta(path, seqs):
    if os.path.isfile(path):
        return
    with open(util.part_of(path), "w", newline="\n") as fh:
        fh.writelines(f">{n}\n{s}\n" for n, s in seqs.items() if s)
    os.replace(util.part_of(path), path)


def write_inputs(folder, base, queries, db=None):
    """A locus' input files, each written whole then renamed (a helper reads none half written), the database
    first (a Shared one once for all its searches): a helper takes a locus by its queries' file."""
    q, d, _hits, _claim = search_files(folder, base)
    if isinstance(db, Shared):
        _write_fasta(os.path.join(folder, db.file), db.seqs)
    elif db is not None:
        _write_fasta(d, db)
    _write_fasta(q, queries)


def search_one(folder, base, vsearch, threads, inputs=None, params=DEFAULT, shared=None, inputs_dir=None,
               timing=None):
    """A locus' search, where no other node holds it (its claim; a dead node's taken over): its input files (written
    from inputs (queries, db) where not there; a helper, given none, leaves a locus without them), vsearch with
    params (Params), the hits written whole and the inputs removed (a shared database, its file name `shared`, kept
    for the folder's other searches) -> whether its hits are there now (False: another node searches it, or no
    inputs). inputs_dir: a folder for the inputs and vsearch's output other than the kept folder (a node-local one,
    where no helper reads them). timing: a dict given vsearch's times, "setup" (the database read and indexed, on
    one thread; None where vsearch did not say) and "all" (util.vsearch_files' timed; since 2026-11-13). With
    CmParams, vsearch is cmsearch, the queries the sequences searched with its models (no database)."""
    from . import genomes  # noqa: PLC0415
    q, d, hits, claim = search_files(folder, base)
    if os.path.isfile(hits):
        return True
    with genomes.claimed_file(claim) as held:
        if held is None or os.path.isfile(hits):  # another node's, or searched by one before this claim
            return os.path.isfile(hits)
        where = inputs_dir or folder
        if inputs_dir:  # the inputs and vsearch's own output on the node's disk (since 2026-11-13), the hits kept
            q, d = search_files(inputs_dir, base)[:2]
        if inputs is not None:
            write_inputs(where, base, *inputs)
        db = os.path.join(where, shared) if shared else d if os.path.isfile(d) else q
        if not os.path.isfile(q) or not os.path.isfile(db):
            return False
        out = util.part_of(os.path.join(where, os.path.basename(hits)[:-len(".gz")]))
        try:
            if isinstance(params, CmParams):
                began = time.time()
                util.cmsearch_files(vsearch, q, params[0], out, threads)
                took = (None, time.time() - began)
            elif isinstance(params, CmalignParams):  # cmalign's files on the node's disk (inputs_dir, else TMPDIR)
                from . import regions  # noqa: PLC0415
                began = time.time()
                regions.align_file(vsearch, q, params[0], regions.cols_of(params[2]), out, threads, inputs_dir)
                took = (None, time.time() - began)
            elif isinstance(params, (MapParams, UchimeParams)):  # the chimera screens' (since 2026-11-14)
                from . import chimeras  # noqa: PLC0415
                began = time.time()
                if isinstance(params, MapParams):  # `vsearch` is minimap2 here
                    chimeras.map_file(vsearch, q, db, out, threads, params[1], params[0])
                else:
                    chimeras.uchime_file(vsearch, q, db, out, threads, inputs_dir)
                took = (None, time.time() - began)
            else:
                ident, accepts, rejects, options = params
                took = util.vsearch_files(vsearch, q, db, out, ident, threads, accepts, rejects, options,
                                          timed=timing is not None)
            if timing is not None:
                timing["setup"], timing["all"] = took
            with open(out, "rb") as src, gzip.open(util.part_of(hits), "wb", compresslevel=3) as dst:
                shutil.copyfileobj(src, dst)
            os.replace(util.part_of(hits), hits)
        finally:
            for left in (out, util.part_of(hits)):
                if os.path.exists(left):
                    os.remove(left)
        for path in (q, d):
            if os.path.exists(path):
                os.remove(path)
    return True


# A locus another node holds while this node has nothing left (since 2026-11-14): the 2026-11 build's final job sat at 0
# cores for 1 h 27 m waiting for one BUSCO locus a helper held. Once such a locus has been held longer than
# STRAGGLER_TIMES the time this node would take for it (at least STRAGGLER_MIN seconds), this node searches it too, from
# its own copy of the inputs: whichever finishes first writes the hits (both write the same, each whole then renamed),
# and the search here ends as soon as the holder's hits are there (STOP_POLL). The time here is the locus' weight at the
# pace of this node's own searches (since 2026-12-09; until then twice this node's longest search whatever the held
# one's size: the 2026-11-17 build's longest, a 14-minute RPB1 part, set 28 minutes for every part, and a search here
# too, once begun, ran to its end however soon the holder's hits came).
STRAGGLER_TIMES = 2.0
STRAGGLER_MIN = 900
STOP_POLL = 10  # seconds between a search's looks at whether the holder's hits are there (search_too)


def straggler_after(w, pace):
    """Seconds a locus of weight w may be held by another node before this node searches it too: STRAGGLER_TIMES its
    time here at pace (this node's own searches: [seconds, weight]; none yet: STRAGGLER_MIN alone)."""
    return max(STRAGGLER_MIN, STRAGGLER_TIMES * w * pace[0] / pace[1] if pace[1] else 0.0)


def claim_holder(folder, base):
    """(host, its process) of the node searching a locus, or None. Since 2026-11-15 not how long it has held it: the
    claim's file times are its heartbeat's (genomes._held), so searched_loci counts from when it first saw the claim."""
    claim = search_files(folder, base)[3]
    try:
        with open(claim) as fh:
            words = fh.read().split()
        return words[0], " ".join(words[1:])
    except (OSError, IndexError):
        return None


def can_search_too(params):
    """Whether search_too can make a search of these settings: vsearch's alone (since 2026-11-15: a window-screen or
    UCHIME part, whose settings unpack otherwise, raised a ValueError that ended the final job)."""
    return not isinstance(params, (CmParams, CmalignParams, MapParams, UchimeParams))


def search_too(folder, base, vsearch, threads, inputs, params=DEFAULT, scratch=None):
    """A locus another node holds searched here as well (STRAGGLER_TIMES), its inputs written into a folder of this
    node's (scratch, else TMPDIR), its claim left alone, vsearch ended once the holder's hits are there (since
    2026-12-09) -> whether its hits are there now."""
    hits = search_files(folder, base)[2]
    if os.path.isfile(hits) or not can_search_too(params):
        return os.path.isfile(hits)
    local = tempfile.mkdtemp(dir=scratch, prefix="search_too.")
    try:
        q, d = search_files(local, base)[:2]
        queries, db = inputs
        _write_fasta(q, queries)
        if isinstance(db, Shared):
            _write_fasta(d, db.seqs)
        elif db is not None:
            _write_fasta(d, db)
        out = os.path.join(local, "hits.tsv")
        ident, accepts, rejects, options = params
        util.vsearch_files(vsearch, q, d if os.path.isfile(d) else q, out, ident, threads, accepts, rejects, options,
                           stop=lambda: os.path.isfile(hits), poll=STOP_POLL)
        if not os.path.isfile(hits):  # stopped where the holder's are there
            with open(out, "rb") as src, gzip.open(util.part_of(hits), "wb", compresslevel=3) as dst:
                shutil.copyfileobj(src, dst)
            os.replace(util.part_of(hits), hits)
    finally:
        shutil.rmtree(local, ignore_errors=True)
    return os.path.isfile(hits)


def read_hits(folder, base, params=DEFAULT):
    with gzip.open(search_files(folder, base)[2], "rt") as fh:
        if isinstance(params, CmalignParams):
            from . import regions  # noqa: PLC0415
            return regions.aligned_lines(fh)
        if isinstance(params, (MapParams, UchimeParams)):
            from . import chimeras  # noqa: PLC0415
            return chimeras.map_hits(fh) if isinstance(params, MapParams) else chimeras.uchime_hits(fh)
        return util.cmsearch_hits(fh) if isinstance(params, CmParams) else util.vsearch_hits(fh)


def todo_line(base, size, params=DEFAULT, shared=None):
    """A search's line of todo.tsv: its name and weight, and where not the loci's DEFAULT without a shared database
    (since 2026-11-13) its settings and shared database file (-: none)."""
    fields = [base, str(size)]
    if params != DEFAULT or shared:
        fields += params.columns() + [shared or "-"]
    return "\t".join(fields) + "\n"


def todo_entry(line):
    """A line of todo.tsv -> (name, params, shared database file or None); a line of before 2026-11-13: DEFAULT."""
    f = line.rstrip("\n").split("\t")
    if len(f) >= 7 and f[2] == "cmsearch":  # a cmsearch part (since 2026-11-13): the models' file and digest
        return f[0], CmParams(f[3], f[4]), None
    if len(f) >= 7 and f[2] == "cmalign":  # a cmalign part (since 2026-11-13): the model's file, digest, columns
        return f[0], CmalignParams(f[3], f[4], f[5]), None
    if len(f) >= 7 and f[2] == "minimap2":  # a window-screen part (since 2026-11-14): step, preset, shared database
        return f[0], MapParams(f[3], f[4]), None if f[6] == "-" else f[6]
    if len(f) >= 7 and f[2] == "uchime":  # a UCHIME part (since 2026-11-14): its shared database
        return f[0], UchimeParams(), None if f[6] == "-" else f[6]
    if len(f) >= 7:
        return f[0], Params.of_columns(f[2:6]), None if f[6] == "-" else f[6]
    return f[0], DEFAULT, None


def searched_loci(todo, vsearch, threads, folder, helpers=None, progress=None, poll=SEARCH_POLL, params=DEFAULT,
                  what=None, scratch=None, log=None, prune=True, read=True):
    """The loci's searches todo [(locus, queries, db or None or a Shared one)], kept in folder: those kept read, the
    others searched here and, with helpers (a function of the number of loci to search -> a function that stops the
    helpers, or None), by other nodes too -> {locus: [(query, target, identity %)]}. params: the searches' settings
    (Params; since 2026-11-13, the loci's DEFAULT), written into todo.tsv for the helpers; what: the progress' name
    (default SEARCHED); scratch: a node-local folder for the inputs where no helper searches with this node (since
    2026-11-13); log: each locus searched here said with its times (searched_line; since 2026-11-13); read False
    (since 2026-12-09; check's, whose tasks read a locus' hits each): -> {locus: its search's name in folder (read_hits'
    base)}. The folder's files of other searches (an older set of copies) are removed at the end."""
    os.makedirs(folder, exist_ok=True)
    base = {locus: search_base(locus, q, d, params) for locus, q, d in todo}
    inputs = {locus: (q, d) for locus, q, d in todo}
    shared = {locus: d.file if isinstance(d, Shared) else None for locus, _q, d in todo}
    weights = {locus: weight(q, d) for locus, q, d in todo}
    order = sorted(todo, key=lambda t: -weights[t[0]])  # the heaviest first, here and in the helpers' todo.tsv
    shown = progress(what or SEARCHED, [weights[locus] for locus, _q, _d in order]) if progress and order else None
    left = []
    for locus, _q, _d in order:
        if os.path.isfile(search_files(folder, base[locus])[2]):
            if shown:
                shown.step(weights[locus], skipped=True)  # kept from an earlier run: out of the time left
        else:
            left.append(locus)
    stop = None
    if left and helpers:
        for locus in left:
            write_inputs(folder, base[locus], *inputs[locus])
        listing = os.path.join(folder, "todo.tsv")
        with open(util.part_of(listing), "w", newline="\n") as fh:
            fh.writelines(todo_line(base[locus], weights[locus], params, shared[locus]) for locus in left)
        os.replace(util.part_of(listing), listing)
        stop = helpers(len(left))
    # searched here alone: the inputs on the node's disk (scratch: --local_tmp; since 2026-11-13), the WORK's file
    # system given the hits alone
    local = tempfile.mkdtemp(dir=scratch, prefix="search.") if left and not stop and scratch else None
    pace, again = [0.0, 0], set()  # this node's own searches' seconds and weight; the loci it searched too
    # when this node first saw each locus held by its node (since 2026-11-15: the claim file's own times are its
    # heartbeat's, touched every minute, so that no claim was ever held 15 minutes and none searched too)
    first_seen = {}
    try:
        while left:
            for locus in list(left):
                timing = {} if log else None
                began = time.time()
                if search_one(folder, base[locus], vsearch, threads, inputs[locus], params, shared[locus], local,
                              timing):
                    left.remove(locus)
                    if time.time() - began > 1:  # searched here (not one another node had finished)
                        pace[0], pace[1] = pace[0] + time.time() - began, pace[1] + weights[locus]
                    if timing:
                        log(f"  {searched_line(base[locus], timing)}")
                    if shown:
                        shown.step(weights[locus])
            if left:  # the others' loci: their hits awaited (a dead node's claim taken over by search_one)
                now = time.time()
                holders = {}
                for locus in left:
                    h = claim_holder(folder, base[locus])
                    if h:
                        seen = first_seen.get(locus)
                        if seen is None or seen[0] != h[0]:  # held anew (another node took it over)
                            seen = first_seen[locus] = (h[0], now)
                        h = (h[0], now - seen[1])
                    holders[locus] = h
                slow = [locus for locus, h in holders.items() if h and locus not in again and can_search_too(params)
                        and h[1] > straggler_after(weights[locus], pace)]
                for locus in slow[:1]:  # one at a time, on all this node's threads
                    host, held_for = holders[locus]
                    if log:
                        here = f"~{util.duration(weights[locus] * pace[0] / pace[1])} here" if pace[1] else \
                            "no search here yet"
                        log(f"  {base[locus]}: held by {host} for {util.duration(held_for)} ({here}): searched here "
                            "too")
                    again.add(locus)
                    try:
                        done = search_too(folder, base[locus], vsearch, threads, inputs[locus], params, scratch)
                    except OSError as e:  # the other node's search still counts
                        done = False
                        if log:
                            log(f"  {base[locus]}: the search here too failed ({e}); waiting for {host}")
                    if done:
                        left.remove(locus)
                        if shown:
                            shown.step(weights[locus])
                if shown and left:
                    named = sorted({h[0] for h in holders.values() if h})
                    shown.tick(f"; {len(left):,} searched by other nodes"
                               + (f" ({', '.join(named[:3])})" if named else ""))
                if left:
                    time.sleep(poll)
    finally:
        if stop:
            stop()
        if local:
            shutil.rmtree(local, ignore_errors=True)
    # the hits read util.READ_THREADS files at once (since 2026-12-09; until then one after another from the WORK's
    # file system)
    loci = [locus for locus, _q, _d in todo]
    found = dict(zip(loci, util.threaded(lambda locus: read_hits(folder, base[locus], params), loci))) if read \
        else {locus: base[locus] for locus in loci}
    keep = set(base.values())
    for path in [p for end in ("*", ".*.claim", ".*.partial") for p in glob.glob(os.path.join(folder, end))]:
        name = os.path.basename(path).lstrip(".")
        if name.endswith(".partial"):  # a helper's file being written: its own, but a killed one's (since 2026-12-23)
            with contextlib.suppress(OSError):  # renamed or removed meanwhile
                if time.time() - os.path.getmtime(path) >= util.PARTIAL_STALE:
                    os.remove(path)
            continue
        if os.path.isdir(path):
            continue
        # without prune (since 2026-11-15: the benchmarks' several searches, one after another in one folder, each
        # removed the one before, every one searched again by a rerun) another search's hits stay
        if name == "todo.tsv" or (prune and not any(name.startswith(b + ".") for b in keep)):
            os.remove(path)
    return found


def searched_line(base, timing):
    """'screen_18S-3.<key>: searched in 2m 10s (database read and indexed in 25s)': a part's times (search_one's
    timing)."""
    setup = timing.get("setup")
    return (f"{base}: searched in {util.duration(timing['all'])}"
            + ("" if setup is None else f" (database read and indexed in {util.duration(setup)})"))


STOP = "helpers.stop"  # in WORK/qc: the final job's end (since 2026-11-15): its helpers waiting for work stop
REFRESH = 15  # seconds a helper's look at the folders (waiting) serves it, before it looks at them again

# --- passes shared with the helpers (since 2026-11-19) -----------------------------------------------------------------
# The final job's passes over the genomes whose tasks each run under their genome's claim (organelle.run_claimed: the
# organelle genes of the assemblies; eukore_build.annotate_one: the gene models' comparison): their tasks listed in
# WORK/qc/<pass>/pass.pkl, run by the helpers too. A task is run(*args, item) -> (key, result, why), result ELSEWHERE
# where another node holds the item or made it. Until then the final job ran them alone: the 2026-11-19 build's
# organelle genes of 3,901 assemblies, ~1 a minute on 60 cores, a day of the final job's 47 hours, its 20 helpers not
# yet submitted (the package stage's searches submitted them).
PASS = "pass.pkl"
PASS_POLL = SEARCH_POLL  # seconds between the final job's looks at the items other nodes hold (shared_results)
ELSEWHERE = "elsewhere"  # organelle.ELSEWHERE's: a task's result where another node holds its item or made it


def write_pass(folder, run, args, items, at_once=None):
    """A pass' tasks shared with the helpers: run, 'module:function' (importable by a helper: eukore's modules, or
    eukore_build's from the checkout the helper runs in), called as run(*args, item) -> its file. at_once (since
    2026-12-20): the tasks a helper runs at a time, each then on its share of the node's cores (a task of many threads:
    the marker screen's DIAMOND runs); None: one a thread."""
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, PASS)
    with open(util.part_of(path), "wb") as fh:
        pickle.dump({"run": run, "args": tuple(args), "items": list(items), "at_once": at_once}, fh,
                    protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(util.part_of(path), path)
    return path


def end_pass(folder):
    """The pass' tasks taken back from the helpers (its file removed): those a helper runs now end as they will."""
    with contextlib.suppress(FileNotFoundError):
        os.remove(os.path.join(folder, PASS))


def run_task(run, args, item):
    """A pass' task in a helper's worker, its function imported by name (pickle's by-name lookup of a function the
    final job ran as __main__ fails)."""
    module, name = run.split(":")
    return getattr(importlib.import_module(module), name)(*args, item)


def shared_results(pool, task, items, key_of, finished, wait=True, progress=None, note=lambda: "", poll=None):
    """util.unordered's results of task over items in pool, the items other nodes hold (a result ELSEWHERE, and not
    finished(item)) awaited where wait: looked at every `poll` seconds (default PASS_POLL), each said as it is
    finished, and once every item has gone to the pool tried again on the workers free (a dead node's claim taken over
    by the task, claim_file; an item a node failed made here) -> the results, ELSEWHERE for an item another node made.
    With wait, a tick's note says the tasks running here and the items other nodes hold (not note()'s). Without wait,
    as util.unordered (a SLURM array's tasks: another task's genome is left to it).

    Since 2026-11-28 the items other nodes hold are looked at while this node's own tasks run. Until then they were
    looked at once every task of this node had ended: the 2026-11-28 build's final job said 915 of 2,944 assemblies'
    organelle genes searched, 2,029 left, its time left growing, for two hours while its 20 helpers made them; 41 of its
    60 cores had no task left beside its last long ones, though its tick said `60 running`."""
    poll = PASS_POLL if poll is None else poll
    if not wait:
        yield from util.unordered(pool, task, items, progress, note)
        return
    by_key = {key_of(i): i for i in items}
    fresh, held, running = collections.deque(items), {}, {}  # held: key -> item; running: future -> key
    looked = time.time()
    while fresh or held or running:
        room = 2 * pool.size - len(running)  # util.unordered's: twice the workers submitted at a time
        while fresh and room > 0:
            item = fresh.popleft()
            running[pool.submit(task, item)] = key_of(item)
            room -= 1
        if held and time.time() - looked >= poll:
            looked = time.time()
            for key in [k for k, item in held.items() if finished(item)]:
                del held[key]
                yield key, ELSEWHERE, None
            for key in [] if fresh else list(held)[:max(0, room)]:
                running[pool.submit(task, held.pop(key))] = key
        due = max(0.0, looked + poll - time.time()) if held else poll
        if running:
            done, _rest = concurrent.futures.wait(running, timeout=due, return_when=concurrent.futures.FIRST_COMPLETED)
        else:  # nothing of this node's left: the items other nodes hold looked at again when due
            done = ()
            time.sleep(due)
        if not done and progress is not None:
            progress.tick(f", {min(len(running), pool.size):,} running here"
                          + (f"; {len(held):,} held by other nodes" if held else ""))
        for future in done:
            running.pop(future)
            result = future.result()
            if result[1] == ELSEWHERE and not finished(by_key[result[0]]):
                held[result[0]] = by_key[result[0]]
            else:
                yield result


def help_pass(path, threads, log=print, busy=lambda: False, poll=SEARCH_POLL):
    """A helper's share of a pass (its file at path): its tasks run `threads` at a time (fewer where the pass says
    at_once: write_pass'), in the pass' order (the largest first), each under its item's claim (the task's own), till
    none is left or busy() (searches of loci waiting: the final job's next step waits on those) or the pass is taken
    back -> (tasks made here, whether every task was tried)."""
    try:
        with open(path, "rb") as fh:
            got = pickle.load(fh)
    except FileNotFoundError:  # taken back meanwhile
        return 0, False
    except Exception as e:  # noqa: BLE001  a pass this helper cannot read (another checkout's?): left to the others
        log(f"{path}: not read ({type(e).__name__}: {e}): its tasks left to the other nodes")
        return 0, True
    name = os.path.basename(os.path.dirname(path))
    task = functools.partial(run_task, got["run"], got["args"])
    items, made, failed, stopped = iter(got["items"]), 0, 0, False
    width = max(1, min(threads, got.get("at_once") or threads))  # tasks at a time (write_pass' at_once)
    began = time.time()
    with util.process_pool(width) as pool:
        running = set()
        while True:
            if not stopped and (busy() or not os.path.exists(path)):
                stopped = True
            if not stopped:
                running |= {pool.submit(task, item) for item in itertools.islice(items, max(0, width - len(running)))}
            if not running:
                break
            done, running = concurrent.futures.wait(running, timeout=poll,
                                                    return_when=concurrent.futures.FIRST_COMPLETED)
            for future in done:
                try:
                    key, result, why = future.result()
                except Exception as e:  # noqa: BLE001  a task's error, never the helper's end
                    failed += 1
                    log(f"{name}: a task failed: {type(e).__name__}: {e}")
                    continue
                if why:
                    failed += 1
                    log(f"{name}: {key} failed: {why}")
                elif result != ELSEWHERE:
                    made += 1
    tried = next(items, None) is None
    if made or failed:
        log(f"{name}: {made:,} tasks made here, {failed:,} failed, in {util.duration(time.time() - began)}"
            + ("" if tried else " (stopped: searches waiting, or the pass taken back)"))
    return made, tried


def shared_passes(root):
    """The passes under root shared with the helpers -> [(path, its version: mtime and size)]."""
    out = []
    for path in sorted(glob.glob(os.path.join(root, "*", PASS))):
        with contextlib.suppress(OSError):
            st = os.stat(path)
            out.append((path, (st.st_mtime_ns, st.st_size)))
    return out


def waiting(root, tool_of):
    """The searches under root not searched yet, by folder (its todo.tsv) -> [(folder, free, held)] in the folders'
    names' order: free, those no node holds, in the listing's order (the largest first); held, those a node has
    claimed (a dead node's is taken over by search_one). A search whose inputs are not there, or whose program this
    node lacks (tool_of(its settings) is None), is left out. Each folder is listed once, not each search's files
    looked for: a helper asks every REFRESH seconds."""
    out = []
    for listing in sorted(glob.glob(os.path.join(root, "*", "todo.tsv"))):
        folder = os.path.dirname(listing)
        try:
            with open(listing) as fh:
                entries = [todo_entry(line) for line in fh if line.strip()]
            names = set(os.listdir(folder))
        except OSError:
            continue
        free, held = [], []
        for entry in entries:
            q, _d, hits, claim = (os.path.basename(p) for p in search_files(folder, entry[0]))
            if hits in names or q not in names or not tool_of(entry[1]):
                continue
            (held if claim in names else free).append(entry)
        out.append((folder, free, held))
    return out


def help_search(root, vsearch, threads, log=print, cmsearch=None, cmalign=None, minimap2=None, idle_for=0,
                poll=SEARCH_POLL, refresh=REFRESH):
    """A helper node's part (tools/eukore.sh qc): the loci of every folder under root (its todo.tsv) whose inputs are
    there and hits not yet, each claimed and searched, until none is left that no other node holds -> loci searched.
    A cmsearch part (CmParams; since 2026-11-13) by cmsearch, a cmalign part (CmalignParams) by cmalign, a window
    screen's (MapParams; since 2026-11-14) by minimap2, a UCHIME part (UchimeParams) by vsearch, each left to the
    other nodes where its tool is None. idle_for (since 2026-11-15): with nothing left, the folders looked at again
    every `poll` seconds for the final job's next searches, up to idle_for seconds after the last one searched here
    or till root/STOP is there (the final job's end): one helper array serves the job's every search, not a new
    array (and its wait in the queue) for each.

    Since 2026-11-17 the folder with the fewest searches left that no node holds is searched first (of several the
    first by name), the folders looked at again every `refresh` seconds (waiting). Until then a helper went through a
    folder's whole listing before it looked at the next, the folders in their names' order: the 2026-11-16 build's
    eight helpers were at the SSU models' and then the 18S alignments' 97 parts each (22:24 to 00:56) while the
    final job searched the rRNA checks' three large searches alone (41 m, 45 m and 1 h 38 m; the same checks' later
    searches, with the helpers, 5 minutes each). The final job's next step waits for a short search's end; a long
    one's is needed at the stage's end alone.

    Since 2026-11-19, with no search left that no node holds, the tasks of the final job's passes over the genomes
    (shared_passes: the organelle genes of the assemblies, the gene models' comparison) are run here too (help_pass),
    each under its genome's claim, giving way to a search that comes meanwhile."""
    def tool_of(params):
        return (cmsearch if isinstance(params, CmParams) else cmalign if isinstance(params, CmalignParams)
                else minimap2 if isinstance(params, MapParams) else vsearch)

    def searched(folder, entry):
        """Whether the search was made here (False: another node holds it, or has made it meanwhile)."""
        base, params, shared = entry
        timing = {}
        if not search_one(folder, base, tool_of(params), threads, params=params, shared=shared, timing=timing) \
                or "all" not in timing:
            return False
        log(searched_line(base, timing))
        return True
    looked = [0.0, False]  # when the folders were last looked at for busy(), and whether a search waited then

    def busy():
        """Whether a search no node holds waits (a pass' tasks give way to it), looked at every `refresh` seconds."""
        if time.time() - looked[0] >= refresh:
            looked[:] = [time.time(), any(entries for _f, entries, _h in waiting(root, tool_of))]
        return looked[1]
    done, tasks, idle, last = 0, 0, False, time.time()
    through = {}  # each pass' version (shared_passes) whose every task this helper tried
    stop = os.path.join(root, STOP)
    while True:
        if idle:
            if not idle_for or os.path.exists(stop) or time.time() - last > idle_for:
                break
            time.sleep(poll)
        idle = True
        folders, seen = waiting(root, tool_of), time.time()
        free = [(folder, entries) for folder, entries, _held in folders if entries]
        left = bool(free)
        while free:
            folder, entries = min(free, key=lambda f: len(f[1]))  # the fewest left: of several the first by name
            if searched(folder, entries.pop(0)):
                done, idle, last = done + 1, False, time.time()
                if last - seen >= refresh:  # another search's parts may wait since: the folders looked at again
                    break
            free = [f for f in free if f[1]]
        else:
            left = False
        # no search left that no node holds: the passes' tasks (since 2026-11-19), each pass gone through once a
        # version (the final job retries those other nodes held), given up for a search that comes meanwhile
        for path, version in ([] if left else shared_passes(root)):
            if through.get(path) == version:
                continue
            made, tried = help_pass(path, threads, log, busy)
            if made:
                tasks, idle, last = tasks + made, False, time.time()
            if tried:
                through[path] = version
            else:
                idle = False  # a search waits, or the pass was taken back: looked at again at once
                break
        if idle:  # none made here: those other nodes hold tried, a dead node's taken over (search_one)
            for folder, _free, held in folders:
                for entry in held:
                    if searched(folder, entry):
                        done, idle, last = done + 1, False, time.time()
    log(f"{done:,} loci searched here" + (f", {tasks:,} tasks of the passes made" if tasks else "") + "; none left"
        + (" (the final job ended)" if os.path.exists(stop) else ""))
    return done


def main(argv=None):
    p = argparse.ArgumentParser(description="A helper node's searches of the package stage's loci (help_search).")
    p.add_argument("command", choices=["helper"])
    p.add_argument("root", help="WORK/qc: the folders of the loci's searches")
    p.add_argument("--vsearch", default="vsearch")
    p.add_argument("--cmsearch", default="cmsearch", help="the SSU models' parts' (none found: left to other nodes)")
    p.add_argument("--cmalign", default="cmalign", help="the 18S alignments' parts' (none found: left to other nodes)")
    p.add_argument("--minimap2", default="minimap2",
                   help="the chimera window screen's parts' (since 2026-11-14; none found: left to other nodes)")
    p.add_argument("-t", "--threads", type=int, default=1)
    p.add_argument("--idle", type=float, default=0, metavar="SECONDS",
                   help="with nothing left, wait this long for the final job's next searches (since 2026-11-15; "
                        "default 0: stop), or till WORK/qc/" + STOP + " is there")
    a = p.parse_args(argv)
    vsearch = shutil.which(a.vsearch)
    if not vsearch:
        sys.exit(f"no {a.vsearch}")
    help_search(a.root, vsearch, a.threads,
                log=lambda text: print(f"[{time.strftime('%H:%M:%S')}] {text}", flush=True),
                cmsearch=shutil.which(a.cmsearch), cmalign=shutil.which(a.cmalign),
                minimap2=shutil.which(a.minimap2), idle_for=a.idle)
    return 0


if __name__ == "__main__":
    sys.exit(main())
