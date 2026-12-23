"""Eukore's benchmarks (since 2026-11-06): how complete, how right and how discriminating a package is. The package
stage measures them as it builds (into the package's benchmarks/, before its manifest, which keeps summary.json's
figures as `benchmarks`); any package can be measured again afterwards:

    python3 -m eukore.benchmarks OUT/Eukore_2026.11 --build_dir WORK -t 8    # into OUT/Eukore_2026.11/benchmarks/

docs/benchmarks.md describes them. Each is a table of benchmarks/:
- completeness.tsv: per species' genome its BUSCOs Single, Duplicated, Fragmented and Missing, its copies'
  confidence, its assembly's level and contigs, its rRNA in the assembly: BUSCO's completeness, on Eukore's calls;
- orthodb.tsv: per BUSCO of each package species that BUSCO's dataset holds a protein of (OrthoDB's gene model in
  that species), Eukore's call against it: missed, or the share of OrthoDB's protein's 5-mers in the call's
  translation (recall) and of the translation's in OrthoDB's (precision). The right gene model of the right paralog
  gives both near 1. The build's calls are queried with the nearest dataset species' proteins, for these species
  their own (`guided`), so that they find OrthoDB's own protein again; the `held_out_` columns compare the same
  species' calls made without its own proteins (genomes.HELD_OUT, made by the process stage since 2026-11-06, read
  from the work folder): the measure that is not circular, of a species whose nearest dataset relative is another;
- resolution.tsv: per marker (each BUSCO's coding sequence; the 18S of each species' best rRNA record) and the rank a
  copy shares with its nearest copy of another species (qc.py's vsearch search), their identity's quantiles and the
  copies under 97% and 99%: how well a marker tells species apart, and the identity a read can expect per rank;
- rrna.tsv: per rRNA source and kind its records holding each region, a whole 28S, an 18S intron, each confidence;
- labels.tsv: per supergroup and reference (PR2, EUKARYOME, KSGP) its species by how they were named;
- runtime.tsv: per genome its size, threads and seconds (WORK/done/<accession>/done.json, genomes run since
  2026-11-06), given the work folder;
- stages.tsv: the package stage's steps and their seconds (the build's own run);
- composition.tsv (since 2026-11-10): per supergroup what the package holds of its species (a genome, rRNA alone,
  complete BUSCOs, an operon, an organelle gene);
- summary.json: the headline figures; summary.md (since 2026-11-10) the same as Markdown tables.
The paper's tables of the package alone (paper(): selection, breadth, overlap, annotation, genes, holdout, ..) are
described in docs/benchmarks.md. Since 2026-11-12 the comparisons with other references (EukDetect2, MetaPhlAn 4,
PR2), the read benchmark and every figure are benchmarks/'s, run on a finished package (benchmarks/README.md): the
build makes the database and its own checks alone.
A benchmark whose inputs are missing (BUSCO's dataset, vsearch, the work folder) is left out, and summary.json says so.
"""

import argparse
import collections
import concurrent.futures
import functools
import json
import os
import re
import shutil
import statistics
import sys
import time

from . import odb as odb_mod
from . import genomes as genomes_mod
from . import gencode, package, primers, qc, rrna, store, util

FOLDER = "benchmarks"
KMER = 5
CONCORDANT = 0.9    # recall and precision both this high: the call is OrthoDB's gene model
SIMILAR = 0.5       # both this high: the same gene, another model (exon ends, an isoform, another assembly)
DEPTHS = ("none", "phylum", "class", "order", "family", "genus")  # qc.depth's 0 .. 5: the rank shared
QUANTILES = (("q05", 0.05), ("q25", 0.25), ("median", 0.5), ("q75", 0.75), ("q95", 0.95))
SSU_MIN = 1000      # an 18S this long at least, for resolution.tsv (a read's fragment would understate identity)
REGIONS = ("18S", "ITS1", "5.8S", "ITS2", "28S", "5S")
TIERS = package.TIERS  # high, unverified, medium, low (format 6; a format-5 package has no unverified: 0)
# taxid: MIDORI2's own (since format 5); upward: EUKARYOME's lineage of a clade above the genus (format 7)
MATCHES = ("taxid", "species", "synonym", "genus", "upward", "-")
REFERENCES = package.REFERENCES
ALL_BUSCOS = "BUSCO (all)"

COMPLETENESS_COLUMNS = ("accession", "species_taxid", "name", "supergroup", "source", "level", "genome_size",
                        "contigs", "loci", "single", "duplicated", "fragmented", "missing", "complete", "high",
                        "unverified",
                        "medium", "low", "rrna_18s", "rdna_units", "rdna_complete",
                        "expected_loci", "complete_expected", "tier")  # the last three since 2026-11-14 (tiers.py)
KEPT_TIERS = ("genome", "draft", "transcriptome", "-")  # the tiers whose copies the package holds (tiers.DROPPED not)


def copies_kept(row):
    """Whether a genome's row (genomes.tsv's, completeness.tsv's) is of a tier whose copies the package holds: a dropped
    genome's calls are none, not missed (since 2026-12-23 in orthodb.tsv, markers.tsv and annotation.tsv too: of the
    2026-11-17 build's 1,079 BUSCOs missed against OrthoDB, 401 were six dropped genomes')."""
    return row.get("tier", "-") in KEPT_TIERS


ORTHODB_COLUMNS = ("accession", "species_taxid", "name", "supergroup", "locus", "status", "odb_proteins",
                   "odb_length", "protein_length", "recall", "precision", "guided", "verdict")
HELD_COLUMNS = ("held_out_status", "held_out_query", "held_out_recall", "held_out_precision", "held_out_verdict",
                "held_out_place", "held_out_span", "held_out_rescued")
ORTHODB_COLUMNS += HELD_COLUMNS
RESOLUTION_COLUMNS = ("marker", "shared_rank", "copies", "under_97", "under_99") + tuple(q for q, _f in QUANTILES)
RRNA_COLUMNS = ("source", "kind", "records", "median_length") + REGIONS + ("lsu_complete", "introns") + TIERS
LABEL_COLUMNS = ("supergroup", "reference") + tuple("none" if m == "-" else m for m in MATCHES)
RUNTIME_COLUMNS = ("accession", "species_taxid", "supergroup", "genome_size", "genome_bytes", "searched", "threads",
                   "seconds")

# NCBI's genetic codes: every table since 2026-11-07 (eukore/gencode.py; the nuclear ones alone until then)
translate = gencode.translate


def kmers(protein, k=KMER):
    """A protein's k-mers, but those across a stop or an unknown residue."""
    protein = protein.rstrip("*")
    return {w for w in (protein[i:i + k] for i in range(len(protein) - k + 1)) if "*" not in w and "X" not in w}


def shared(a, b):
    """The share of a's k-mers found in b."""
    return len(a & b) / len(a) if a else 0.0


def quantile(values, q):
    """values (sorted) at q, nearest rank."""
    return values[min(len(values) - 1, int(q * len(values)))]


def rows_of(path):
    """A package table's rows (dicts), streamed: copies.tsv and features.tsv of all eukaryotes are millions of rows."""
    if not os.path.isfile(path):
        return
    with util.open_text(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                yield dict(zip(head, line.rstrip("\n").split("\t")))


def write(folder, name, columns, rows):
    package._tsv(os.path.join(folder, name), columns, rows)  # noqa: SLF001 (the package's own TSV writer)


# --- the benchmarks ----------------------------------------------------------------------------------------------

def completeness(genomes, species, statuses, tiers, n_loci):
    """completeness.tsv's rows: each species' genome (genomes: genomes.tsv's representatives) with its BUSCOs' calls
    (statuses, tiers: {accession: Counter})."""
    out = []
    for acc, g in sorted(genomes.items(), key=lambda kv: int(kv[1]["species_taxid"])):
        s, sp = statuses.get(acc, collections.Counter()), species.get(g["species_taxid"], {})
        called = s["Single"] + s["Duplicated"]
        out.append(dict(accession=acc, species_taxid=g["species_taxid"], name=sp.get("name", g.get("organism")),
                        supergroup=sp.get("supergroup", "-"), source=g.get("source"), level=g.get("level"),
                        genome_size=g.get("genome_size"), contigs=g.get("contigs"), loci=n_loci,
                        single=s["Single"], duplicated=s["Duplicated"], fragmented=s["Fragmented"],
                        missing=n_loci - called - s["Fragmented"], complete=f"{called / max(n_loci, 1):.3f}",
                        **{t: tiers.get(acc, collections.Counter())[t] for t in TIERS},
                        rrna_18s=g.get("rrna_18s"), rdna_units=g.get("rdna_units"),
                        rdna_complete=g.get("rdna_complete"), expected_loci=g.get("expected_loci", "-"),
                        complete_expected=g.get("complete_expected", "-"), tier=g.get("tier", "-")))
    return out


def odb_species(odb, ncbi, held):
    """{package species: {locus: [(dataset taxid, protein)]}} of the dataset's proteins of the package's species
    (a dataset taxid of a strain is its species')."""
    out = collections.defaultdict(lambda: collections.defaultdict(list))
    for locus, proteins in odb.proteins.items():
        for taxid, _name, seq in proteins:
            sp = ncbi.species_of(taxid)
            if sp in held:
                out[sp][locus].append((taxid, seq))
    return out


def compare(cds, table, references):
    """A call's coding sequence against the dataset's proteins of its species [(taxid, protein)] -> (recall,
    precision, OrthoDB protein's length, call's protein length, verdict), against the protein that matches best."""
    protein = translate(cds, table)
    mine = kmers(protein)
    recall, precision, length = max((shared(kmers(p), mine), shared(mine, kmers(p)), len(p)) for _t, p in references)
    return recall, precision, length, len(protein.rstrip("*")), verdict(recall, precision)


compare_cds = compare  # run()'s parameter `compare` (another reference) hides the name there


def verdict(recall, precision):
    """A call's verdict from its k-mer recall and precision against its reference protein (the one rule of compare,
    marker_rows and tools/validate_markers.py)."""
    low = min(recall, precision)
    return "concordant" if low >= CONCORDANT else "similar" if low >= SIMILAR else "discordant"


def best_match(protein, refs):
    """A protein against reference proteins {name: protein} -> (the name of the one sharing the most k-mers both ways,
    recall, precision against it)."""
    got = kmers(protein)
    best = max(refs, key=lambda a: shared(kmers(refs[a]), got) + shared(got, kmers(refs[a])))
    ref = kmers(refs[best])
    return best, shared(ref, got), shared(got, ref)


def place_of(call, held):
    """Where a held-out call lies against the package's call of the locus (both dicts with contig, start, end) ->
    (held_out_place, held_out_span): `same` (on the package call's contig, overlapping it) and the two spans'
    intersection over union, `elsewhere` (another contig, or no overlap) and 0, or `-` where either has no place."""
    try:
        a, b = int(held["start"]), int(held["end"])
        c, d = int(call["start"]), int(call["end"])
    except (KeyError, TypeError, ValueError):
        return "-", "-"
    inter = min(b, d) - max(a, c) + 1
    if held.get("contig") != call.get("contig") or inter <= 0:
        return "elsewhere", "0.000"
    return "same", f"{inter / (max(b, d) - min(a, c) + 1):.3f}"


def orthodb_row(acc, species_taxid, locus, call, cds, references, ncbi, held=None):
    """orthodb.tsv's row of one BUSCO of a genome whose species the dataset holds: call (dict: status, query,
    contig, start, end) or None (Missing); cds: the call's coding sequence; references: the dataset's proteins of the
    species [(taxid, protein)]; held: the held-out call (genomes.HELD_OUT's row: status, query, contig, start, end,
    rescued, cds) or None where the genome has none."""
    row = dict(accession=acc, species_taxid=species_taxid, locus=locus, odb_proteins=len(references),
               odb_length=max(len(p) for _t, p in references))
    table = ncbi.code_of(species_taxid)
    if call is None:
        row.update(status="Missing", protein_length="-", recall="-", precision="-", guided="-", verdict="missed")
    else:
        status, query = call["status"], call["query"]
        recall, precision, length, plen, verdict = compare(cds, table, references)
        q_taxid = query.split("_")[1] if query.count("_") >= 2 else ""  # <busco>_<taxid>_<id>; not an ancestral's
        guided = "t" if q_taxid.isdigit() and ncbi.species_of(int(q_taxid)) == species_taxid else "f"
        row.update(status=status, odb_length=length, protein_length=plen, recall=f"{recall:.3f}",
                   precision=f"{precision:.3f}", guided=guided, verdict=verdict)
    if held is None:
        row.update({c: "-" for c in HELD_COLUMNS})
    elif held["status"] == "Missing":
        row.update({c: "-" for c in HELD_COLUMNS}, held_out_status="Missing", held_out_verdict="missed")
    else:
        recall, precision, _length, _plen, verdict = compare(held["cds"], table, references)
        place, span = place_of(call, held) if call else ("-", "-")
        row.update(held_out_status=held["status"], held_out_query=held["query"], held_out_recall=f"{recall:.3f}",
                   held_out_precision=f"{precision:.3f}", held_out_verdict=verdict, held_out_place=place,
                   held_out_span=span, held_out_rescued=held.get("rescued", "-"))
    return row


HELD_OUT_FILES = ("done.json", genomes_mod.held_out_file()) + tuple(genomes_mod.held_out_file(r)
                                                                    for r in genomes_mod.HELD_OUT_RANKS)


def done_files(work, acc, names=HELD_OUT_FILES):
    """A done genome's files of these names read in one look -> {name: its bytes, or None}, None where it has no
    results (store.members: since 2026-12-09 the benchmarks' reads of the done genomes, many at once, and none through
    genomes' cache of a pass, cached_summaries, which is the whole process' and the package's metadata, written beside
    the benchmarks, has its own)."""
    return store.members(genomes_mod.done_dir(work, acc), names) if work else None


def done_summary(files):
    """done.json of a genome's files (done_files') as a dict, None without."""
    try:
        return json.loads(store.decoded("done.json", (files or {}).get("done.json")) or "")
    except ValueError:
        return None


def held_out_calls(work, acc, rank=None, files=None):
    """A genome's held-out calls (WORK/done/<accession>/held_out.tsv; or, rank given, its clade hold-out's at that rank,
    held_out_<rank>.tsv; files: its done_files', read here where not given) -> {locus: its row (status, query, cds;
    contig, start, end and rescued since a later run)}, None without."""
    name = genomes_mod.held_out_file(rank)
    files = done_files(work, acc, (name,)) if files is None else files
    data = (files or {}).get(name)
    return None if data is None else {r["locus"]: r for r in store.table_of(store.decoded(name, data))}


HOLDOUT_LEVELS = ("species",) + genomes_mod.HELD_OUT_RANKS
DEPTH_NAMES = ("none", "phylum", "class", "order", "family", "genus")  # qc.depth's 0 .. 5
HOLDOUT_COLUMNS = ("accession", "species_taxid", "name", "supergroup", "level", "left_out", "nearest", "loci", "called",
                   "concordant", "similar", "discordant", "missed", "same_gene", "span_90")


def clade_levels(work, acc, files=None):
    """A dataset species' genome's held-out calls at each level (since 2026-11-09: its species', then its genus',
    family's, order's left out; genomes.clade_held_out) -> {level: (calls (held_out_calls'), record (left_out, nearest:
    the depth its lineage shares with the nearest dataset species kept))}, {} without. files: its done_files', read
    here where not given."""
    files = done_files(work, acc) if files is None else files
    held = (done_summary(files) or {}).get("held_out")
    out = {}
    if not held:
        return out
    calls = held_out_calls(work, acc, files=files)
    if calls:
        out["species"] = (calls, dict(left_out=len(held.get("left_out") or ()), nearest=held.get("nearest")))
    for rank in genomes_mod.HELD_OUT_RANKS:
        rec = (held.get("ranks") or {}).get(rank)
        if not rec or rec.get("no_taxon"):
            continue
        source = rec.get("same_as") or rank
        calls = held_out_calls(work, acc, None if source == "species" else source, files)
        if calls:
            out[rank] = (calls, rec)
    return out


def holdout_rows(tallies, records, species):
    """holdout.tsv's rows: per genome and level, its held-out calls against OrthoDB's gene models (tallies:
    {(accession, species taxid, level): Counter of verdicts, same_gene, span_90, loci}; records: {(accession,
    level): clade_levels' record})."""
    out = []
    for (acc, sp, level), t in sorted(tallies.items(), key=lambda kv: (kv[0][0], HOLDOUT_LEVELS.index(kv[0][2]))):
        rec = records[(acc, level)]
        info = species.get(str(sp), {})
        nearest = rec.get("nearest")
        out.append(dict(accession=acc, species_taxid=sp, name=info.get("name", "-"),
                        supergroup=info.get("supergroup", "-"), level=level, left_out=rec.get("left_out", "-"),
                        nearest="-" if nearest is None else DEPTH_NAMES[int(nearest)], loci=t["loci"],
                        called=t["loci"] - t["missed"], concordant=t["concordant"], similar=t["similar"],
                        discordant=t["discordant"], missed=t["missed"], same_gene=t["same_gene"],
                        span_90=t["span_90"]))
    return out


def reach_summary(rows):
    """summary.json's orthodb.reach (since 2026-11-10; Figure 1b): holdout.tsv's rows pooled by the rank the genome
    shares with the nearest dataset species kept (a genome's levels of one rank once: the first, the fewest left out)
    -> {rank: genomes, loci, and the shares of the loci called, on the gene of the own-protein call, and OrthoDB's
    gene model}, nearest rank first."""
    pooled, seen = collections.defaultdict(collections.Counter), set()
    for r in rows:
        if r["nearest"] in ("-", None) or (r["accession"], r["nearest"]) in seen:
            continue
        seen.add((r["accession"], r["nearest"]))
        c = pooled[r["nearest"]]
        c["genomes"] += 1
        for k in ("loci", "called", "same_gene", "concordant"):
            c[k] += int(r[k])
    return {rank: dict(genomes=c["genomes"], loci=c["loci"], called=round(c["called"] / c["loci"], 4),
                       same_gene=round(c["same_gene"] / c["loci"], 4), concordant=round(c["concordant"] / c["loci"], 4))
            for rank, c in ((rank, pooled.get(rank)) for rank in reversed(DEPTH_NAMES)) if c and c["loci"]}


def holdout_summary(rows):
    """summary.json's orthodb.clade_hold_out: per level, its genomes and loci, the share called, the share of those
    OrthoDB's gene model (concordant), the share on the package's call's gene, and the nearest dataset species kept
    (the genomes per shared rank)."""
    out = {}
    for level in HOLDOUT_LEVELS:
        rs = [r for r in rows if r["level"] == level]
        if not rs:
            continue
        loci, called = sum(r["loci"] for r in rs), sum(r["called"] for r in rs)
        out[level] = dict(genomes=len(rs), loci=loci, called=round(called / loci, 4) if loci else None,
                          concordant_of_called=round(sum(r["concordant"] for r in rs) / called, 4) if called else None,
                          same_gene_of_called=round(sum(r["same_gene"] for r in rs) / called, 4) if called else None,
                          nearest=dict(collections.Counter(r["nearest"] for r in rs)))
    return out


def verdict_summary(rows, prefix=""):
    """summary.json's figures of orthodb.tsv's rows, of the build's calls or (prefix "held_out_") the held-out ones."""
    verdicts = collections.Counter(r[prefix + "verdict"] for r in rows)
    called = len(rows) - verdicts["missed"]
    return {"species": len({r["accession"] for r in rows}), "pairs": len(rows),
            "called": round(called / len(rows), 4) if rows else None,
            "concordant_of_called": round(verdicts["concordant"] / called, 4) if called else None,
            "verdicts": dict(verdicts),
            "median_recall": median_of([float(r[prefix + "recall"]) for r in rows if r[prefix + "recall"] != "-"])}


def place_summary(rows):
    """summary.json's figures of the held-out calls' places against the package's calls (orthodb.tsv's rows): of the
    loci both called, the share on the same gene, and those spans' median overlap and share overlapping 90% or more;
    the held-out calls the rescue pass made."""
    placed = [r for r in rows if r.get("held_out_place", "-") != "-"]
    spans = [float(r["held_out_span"]) for r in placed if r["held_out_place"] == "same"]
    return {"both_called": len(placed),
            "same_gene": round(len(spans) / len(placed), 4) if placed else None,
            "median_span": median_of(spans),
            "span_at_least_90": round(sum(s >= 0.9 for s in spans) / len(spans), 4) if spans else None,
            "rescued": sum(r.get("held_out_rescued") == "t" for r in rows)}


def resolution_rows(by_marker):
    """resolution.tsv's rows: by_marker {marker: [(identity or None, depth or None[, group])]} (None: no copy of
    another species 70% identical) -> per marker and shared rank (and `all`, and `unmatched`)."""
    out = []
    for marker, found in by_marker.items():
        groups = collections.defaultdict(list)
        unmatched = 0
        for ident, depth, *_group in found:
            if ident is None:
                unmatched += 1
            else:
                groups[DEPTHS[depth]].append(ident)
        every = [i for vs in groups.values() for i in vs]
        for rank, values in [(r, groups.get(r, [])) for r in DEPTHS] + [("all", every)]:
            n_extra = unmatched if rank == "all" else 0
            if not values and not n_extra:
                continue
            values = sorted(values)
            row = dict(marker=marker, shared_rank=rank, copies=len(values) + n_extra,
                       under_97=sum(v < 97.0 for v in values) + n_extra,
                       under_99=sum(v < 99.0 for v in values) + n_extra)
            row.update({q: f"{quantile(values, f):.2f}" if values else "-" for q, f in QUANTILES})
            out.append(row)
        if unmatched:
            out.append(dict(marker=marker, shared_rank="unmatched", copies=unmatched, under_97=unmatched,
                            under_99=unmatched, **{q: "-" for q, _f in QUANTILES}))
    return out


HIST_COLUMNS = ("marker", "supergroup", "shared_rank", "identity", "copies")
HIST_STEP = 0.5


def resolution_hist(by_marker):
    """resolution_hist.tsv's rows (since 2026-11-12): resolution.tsv's identities themselves, counted per marker,
    the copy's species' group (`supergroup`, since 2026-11-15; `-` where not told: until then the table had no such
    column, and the 18S of mammals, 99% alike or more, could not be told from the ciliates'), shared rank and step of
    HIST_STEP points (`identity`: the step's lower bound; `unmatched`: `-`), so that the identity that parts two ranks'
    copies can be worked out, of all species and of each group's (benchmarks/eukore_bench/guidance.py's
    thresholds.tsv). A copy is counted once, in its group's rows: the groups' rows add up to the package's."""
    counts = collections.Counter()
    for marker, found in by_marker.items():
        for ident, depth, *group in found:
            group = group[0] if group and group[0] else "-"
            if ident is None:
                counts[(marker, group, "unmatched", "-")] += 1
            else:
                step = min(100.0, int(float(ident) / HIST_STEP) * HIST_STEP)
                counts[(marker, group, DEPTHS[depth], f"{step:.1f}")] += 1
    return [dict(marker=m, supergroup=g, shared_rank=r, identity=i, copies=n)
            for (m, g, r, i), n in sorted(counts.items())]


# An 18S longer than SSU_TYPICAL bases holds introns or insertions (most eukaryotes' are 1,750-2,100): a species' such
# copy is taken only where it has no other (since 2026-11-14: the longest was taken first, and the 2026-11 build's
# all-against-all search of 32,163 species' 18S, many of them intron-holding copies of up to 10,000 bases, ran 3.6 hours
# on the final job's node, unreported)
SSU_TYPICAL = 2600


def confidence_rank(r):
    return TIERS.index(r["confidence"]) if r.get("confidence") in TIERS else len(TIERS)


def above_species(r):
    """Whether a records.tsv row is labelled by its genus or above (EUKARYOME's; since format 7 up to Eukaryota): no
    species' record (taken for one, it is the nearest "other species" of the species inside it)."""
    return r.get("label_from", "").endswith(("_genus", "_upward"))


def ssu_choice(r):
    """best_ssu's look at a records.tsv row -> (its key, its 18S span), or None: the most confident, then a genome's,
    then one of SSU_TYPICAL bases or fewer, then the longest 18S of SSU_MIN bases or more; none of a record labelled
    above species."""
    if above_species(r):
        return None
    if r["kind"] == "18S":
        span = (0, int(r["length"]))
    else:
        span = next(((a, b) for n, a, b in rrna.parse_regions(r["regions"]) or () if n == "18S"), None)
    if not span or span[1] - span[0] < SSU_MIN:
        return None
    return (confidence_rank(r), r["source"] not in ("genome", "curated_unit"), span[1] - span[0] > SSU_TYPICAL,
            -(span[1] - span[0]), r["record"]), span


def best_records(records, markers):
    """Each species' best rRNA record of each marker (the 18S: ssu_choice; a region of REGION_MIN: region_choice) in
    one pass over records (records.tsv's rows) -> {marker: {record: (species, start, end)}}."""
    best = {m: {} for m in markers}
    for r in records:
        for m in markers:
            got = ssu_choice(r) if m == "18S" else region_choice(r, m)
            if got:
                sp = r["species_taxid"]
                if sp not in best[m] or got[0] < best[m][sp][0]:
                    best[m][sp] = (got[0], r["record"], got[1])
    return {m: {rec: (int(sp), a, b) for sp, (_k, rec, (a, b)) in b.items()} for m, b in best.items()}


def best_ssu(records):
    """Each species' best rRNA record for its 18S (records: records.tsv's rows; ssu_choice) -> {record: (species, 18S
    start, end)}."""
    return best_records(records, ("18S",))["18S"]


# Further markers' resolution (since 2026-11-14: the 2026-11 build's resolution.tsv held the BUSCOs, Eukore's nine loci
# and the 18S alone): the ITS (ITS1, 5.8S and ITS2 of a record, the fungal barcode), the 28S' 5' end (D1-D2: its first
# D1D2_BASES, the yeasts' barcode) and the organelle genes' coding sequences (COX1, rbcL, matK). Each species' best
# record (best_ssu's order), its nearest other species by the same search as the 18S'.
D1D2_BASES = 900
REGION_MIN = {"ITS": 300, "28S D1-D2": D1D2_BASES}
ORGANELLE_MARKERS = ("COX1", "rbcL", "matK")
ORGANELLE_MIN = 400
OTHER_MARKERS = ("18S",) + tuple(REGION_MIN) + ORGANELLE_MARKERS  # resolution.tsv's beyond the BUSCOs, in its order


def region_span(r, region):
    """A records.tsv row's span of a resolution region (REGION_MIN's), or None."""
    regions = rrna.parse_regions(r.get("regions", "-")) or ()
    parts = {n: (a, b) for n, a, b in regions}
    if region == "ITS" and "ITS1" in parts and "ITS2" in parts:
        return parts["ITS1"][0], parts["ITS2"][1]
    if region == "28S D1-D2" and "28S" in parts and parts["28S"][1] - parts["28S"][0] >= D1D2_BASES \
            and not rrna.its2_in_28s(regions):  # its first bases an ITS2's (since 2026-12-23)
        return parts["28S"][0], parts["28S"][0] + D1D2_BASES
    return None


def region_choice(r, region):
    """A records.tsv row's look as a species' record of a region (region_span) -> (its key, its span), or None: a
    whole operon's (rDNA), the most confident, then a genome's, then the longest span; none of a record labelled above
    species (until 2026-12-23 those above a genus were taken: a read labelled Fungi was a yeast's nearest species)."""
    if above_species(r) or r["kind"] != "rDNA":
        return None
    span = region_span(r, region)
    if not span or span[1] - span[0] < REGION_MIN[region]:
        return None
    return (confidence_rank(r), r["source"] not in ("genome", "curated_unit"), -(span[1] - span[0]), r["record"]), span


def marker_sequences(folder, log=None):
    """Each species' best sequence of the markers of OTHER_MARKERS: its best rRNA record's 18S, ITS and 28S D1-D2
    (best_records), its longest whole organelle gene's coding sequence (organelle/genes.tsv, cds.fna.gz) -> {marker:
    ({record: species}, {(record, marker): sequence})} of those measured (two species' records at least; an 18S's
    records chosen of two species), in OTHER_MARKERS' order. records.tsv, records.fna.gz, genes.tsv and cds.fna.gz read
    once for all (since 2026-12-09: once a marker; the 2026-11-17 build's records.tsv of 5.1 million rows took a
    minute a read). log: the 18S' line."""
    began = time.time()
    regions = ("18S",) + tuple(REGION_MIN)
    chosen = {m: c for m, c in best_records(rows_of(os.path.join(folder, "rrna", "records.tsv")), regions).items()
              if len(c) >= 2}
    best = {g: {} for g in ORGANELLE_MARKERS}
    for r in rows_of(os.path.join(folder, "organelle", "genes.tsv")):
        if r["gene"] not in best or r.get("partial") == "t":
            continue
        length, b = int(r["length"]) if r.get("length", "").isdigit() else 0, best[r["gene"]]
        if r["species_taxid"] not in b or length > b[r["species_taxid"]][0]:
            b[r["species_taxid"]] = (length, r["record"])
    chosen.update({g: {rec: (int(sp), 0, None) for sp, (_n, rec) in b.items()} for g, b in best.items() if b})
    seqs = {m: {} for m in chosen}
    for path, markers, least in ((os.path.join(folder, "rrna", "records.fna.gz"), regions, 0),
                                 (os.path.join(folder, "organelle", "cds.fna.gz"), ORGANELLE_MARKERS, ORGANELLE_MIN)):
        wanted = collections.defaultdict(list)  # record -> [(marker, start, end)]
        for m in markers:
            for rec, (_sp, a, b) in chosen.get(m, {}).items():
                wanted[rec].append((m, a, b))
        for name, seq in odb_mod.read_fasta(path) if wanted and os.path.isfile(path) else ():
            for m, a, b in wanted.get(name, ()):
                if len(seq) >= least:
                    seqs[m][(name, m)] = seq[a:b]
    if log and "18S" in seqs:
        lengths = sorted(len(s) for s in seqs["18S"].values())
        log(f"benchmarks: 18S resolution: {len(lengths):,} species' 18S read (median "
            f"{lengths[len(lengths) // 2] if lengths else 0:,} bases, {sum(n > SSU_TYPICAL for n in lengths):,} over "
            f"{SSU_TYPICAL:,}); {util.duration(time.time() - began)}")
    return {m: ({name: chosen[m][name][0] for name, _m in seqs[m]}, seqs[m]) for m in OTHER_MARKERS
            if m in seqs and (m == "18S" or len(seqs[m]) >= 2)}


def other_markers(folder, ncbi, vsearch, threads, progress=None, searches=None, log=None, groups=None):
    """resolution.tsv's markers beyond the BUSCOs (marker_sequences'): each species' sequence against the other
    species' (qc.check's search) -> {marker: [(identity, depth, group)]} of those measured, in OTHER_MARKERS' order.
    progress, searches: qc.check's (since 2026-11-14: the searches reported, kept in the WORK and shared with the
    helpers); log: each step's time; groups: {species taxid: its group} (since 2026-11-15, resolution_hist's; `-`
    without).

    Since 2026-12-09 the markers' searches are one check's, all submitted at once (to the helpers too): until then one
    marker's after another's, the 2026-11-17 build's final job waiting 3 minutes for the ITS' parts the helpers held,
    then searching the next marker's. Each marker is a locus of the check, its search named and kept as before. Markers
    whose records share a name of two species (none in a package so far) are checked apart."""
    measured = marker_sequences(folder, log)
    batches = []  # [(markers, {record: species}, sequences)], the records of each naming one species
    for m, (species_of, seqs) in measured.items():
        batch = next((b for b in batches if all(b[1].get(n, sp) == sp for n, sp in species_of.items())), None)
        if batch is None:
            batches.append(batch := ([], {}, {}))
        batch[0].append(m)
        batch[1].update(species_of)
        batch[2].update(seqs)
    got = {}
    for markers, species_of, seqs in batches:
        began = time.time()
        checks = qc.check(seqs, species_of, ncbi, vsearch, threads, progress=progress, searches=searches)
        for m in markers:
            got[m] = [(c["nearest_id"], c["nearest_depth"], (groups or {}).get(int(species_of[name]), "-"))
                      for (name, what), c in checks.items() if what == m]
            if log:
                log(f"benchmarks: 18S resolution: searched and judged in {util.duration(time.time() - began)}"
                    if m == "18S" else f"benchmarks: {m} resolution: {len(measured[m][1]):,} species' sequences "
                                       f"searched and judged in {util.duration(time.time() - began)}")
    return {m: got[m] for m in OTHER_MARKERS if got.get(m)}


def rrna_rows(folder):
    """rrna.tsv's rows: per source and kind of rRNA record its regions, whole 28S, introns, confidence."""
    groups = collections.defaultdict(list)
    for r in rows_of(os.path.join(folder, "rrna", "records.tsv")):
        groups[(r["source"], r["kind"])].append(r)
    out = []
    for (source, kind), rs in sorted(groups.items()):
        names = [{n for n, _a, _b in rrna.parse_regions(r["regions"]) or ()} for r in rs]
        if kind == "18S":
            names = [n | {"18S"} for n in names]
        lengths = sorted(int(r["length"]) for r in rs if r["length"].isdigit())
        tiers = collections.Counter(r.get("confidence", "-") for r in rs)
        out.append(dict(source=source, kind=kind, records=len(rs),
                        median_length=lengths[len(lengths) // 2] if lengths else 0,
                        **{reg: sum(reg in n for n in names) for reg in REGIONS},
                        lsu_complete=sum(r["lsu_complete"] == "t" for r in rs),
                        introns=sum(r.get("introns", "-") not in ("-", "") for r in rs),
                        **{t: tiers[t] for t in TIERS}))
    return out


MARKER_COLUMNS = ("marker", "accession", "species_taxid", "status", "reference", "recall", "precision", "verdict")


def marker_rows(folder, ncbi, marker_folder):
    """markers.tsv's rows (since 2026-11-07): each marker call (markers/copies.tsv, its protein) against UniProt's
    protein of its species in the marker set (its query set: a species' reference proteome's member, markers.py) by
    shared 5-mers both ways, as orthodb.tsv against OrthoDB's: `concordant` (0.9 both ways: that gene, its model),
    `similar` (0.5: that gene, another model or allele), `discordant` (another gene: a paralog the decoys did not
    tell), `missed` (no call where UniProt has one). Circular in part: the species' own protein was a query."""
    path = os.path.join(folder, "markers", "copies.tsv")
    if not os.path.isfile(path) or not marker_folder:
        return []
    from .odb import read_fasta  # noqa: PLC0415
    refs = collections.defaultdict(dict)  # (marker, species) -> {UniProt accession: protein}
    for name, seq in read_fasta(os.path.join(marker_folder, "refseq_db.faa.gz")):
        marker, taxid, acc = name.split("_", 2)
        refs[(marker, ncbi.species_of(int(taxid)))][acc] = seq
    genomes = {r["accession"]: r for r in rows_of(os.path.join(folder, "genomes.tsv"))
               if r["representative"] == "t" and copies_kept(r)}
    calls = {(r["locus"], r["accession"]): r for r in rows_of(path)}
    loci_ = [r["locus"] for r in rows_of(os.path.join(folder, "markers", "loci.tsv"))]
    out = []
    for marker in loci_:
        from .package import read_copies  # noqa: PLC0415
        proteins = read_copies(folder, marker, "proteins", "markers")
        for acc, g in sorted(genomes.items()):
            sp = int(g["species_taxid"])
            mine = refs.get((marker, sp))
            if not mine:
                continue
            call = calls.get((marker, acc))
            if call is None or acc not in proteins:
                out.append(dict(marker=marker, accession=acc, species_taxid=sp, status="Missing", reference="-",
                                recall="-", precision="-", verdict="missed"))
                continue
            best, recall, precision = best_match(proteins[acc], mine)
            out.append(dict(marker=marker, accession=acc, species_taxid=sp, status=call["status"], reference=best,
                            recall=f"{recall:.3f}", precision=f"{precision:.3f}", verdict=verdict(recall, precision)))
    return out


PRIMER_COLUMNS = ("pair", "supergroup", "species", "amplified", "share", "with_sites", "share_of_sites")


# The clades each primer pair is for (since 2026-11-14): a pair's share of all species with a record mixes those it was
# never meant for (the 2026-11 build: COI_Folmer 20% of all, 41% of animals; rbcLa 0% of red algae); a pair not named
# here is for every eukaryote
PRIMER_TARGETS = {
    "COI_Folmer": ("Metazoa", "Vertebrata"), "COI_Leray": ("Metazoa", "Vertebrata"),
    "16S_Palumbi": ("Metazoa", "Vertebrata"), "12S_V5": ("Vertebrata",), "MiFish-U": ("Vertebrata",),
    "ITS1F_ITS4": ("Fungi",), "ITS3_ITS4": ("Fungi",), "gITS7_ITS4": ("Fungi",), "ITS86F_ITS4": ("Fungi",),
    "LR0R_LR5": ("Fungi",), "NL1_NL4": ("Fungi",),
    "rbcLa": ("Viridiplantae",), "matK_KIM": ("Viridiplantae",), "psbA-trnH": ("Viridiplantae",),
}


def primers_on_target(rows):
    """{pair: {share, species, groups}} of primers.tsv's rows: each pair's species amplified of those with a record in
    its target clades (PRIMER_TARGETS; every group's where none is named)."""
    out = {}
    for pair in sorted({r["pair"] for r in rows}):
        groups = PRIMER_TARGETS.get(pair)
        mine = [r for r in rows if r["pair"] == pair and (r["supergroup"] in groups if groups
                                                          else r["supergroup"] == "all")]
        n, got = sum(int(r["species"]) for r in mine), sum(int(r["amplified"]) for r in mine)
        if n:
            out[pair] = dict(share=round(got / n, 4), species=n, groups=list(groups or ("all",)))
            # of the species whose record holds both primers' sites (since 2026-11-17; a table before has none)
            sites = sum(count_of(r.get("with_sites")) or 0 for r in mine)
            if any("with_sites" in r for r in mine):
                out[pair].update(with_sites=sites, share_of_sites=round(got / sites, 4) if sites else None)
    return out


def primer_rows(folder, species):
    """primers.tsv's rows (since 2026-11-07): per primer pair and supergroup (and `all`), the species with a record the
    pair runs on, those with one it amplifies (rrna/amplicons.tsv, organelle/amplicons.tsv)."""
    species_of = {}
    for sub, table in (("rrna", "records.tsv"), ("organelle", "genes.tsv")):
        path = os.path.join(folder, sub, table)
        species_of.update({r["record"]: r["species_taxid"] for r in rows_of(path)} if os.path.isfile(path) else {})
    limits = primers.site_limits()
    tried, amplified, sites = (collections.defaultdict(set) for _ in range(3))
    for sub in ("rrna", "organelle"):
        path = os.path.join(folder, sub, "amplicons.tsv")
        for r in rows_of(path) if os.path.isfile(path) else ():
            sp = species_of.get(r["record"])
            if sp is None:
                continue
            for group in (species.get(sp, {}).get("supergroup", "-"), "all"):
                tried[(r["pair"], group)].add(sp)
                if r["amplifies"] == "t":
                    amplified[(r["pair"], group)].add(sp)
                # a record that holds both primers' sites (since 2026-11-17: a published barcode is the amplicon
                # without them, primers.SITE_SHARE); one the pair amplifies holds them
                if r["amplifies"] == "t" or primers.holds_sites(r, limits):
                    sites[(r["pair"], group)].add(sp)
    return [dict(pair=p, supergroup=g, species=len(s), amplified=len(amplified[(p, g)]),
                 share=f"{len(amplified[(p, g)]) / len(s):.3f}", with_sites=len(sites[(p, g)]),
                 share_of_sites=f"{len(amplified[(p, g)]) / len(sites[(p, g)]):.3f}" if sites[(p, g)] else "-")
            for (p, g), s in sorted(tried.items(), key=lambda kv: (kv[0][0], kv[0][1] == "all", kv[0][1]))]


def label_rows(species):
    """labels.tsv's rows: per supergroup (and `all`) and reference its species by how they were named; a reference
    that named none (not in the package: an older format, MIDORI2 not given) left out."""
    counts = collections.defaultdict(collections.Counter)
    held = [ref for ref in REFERENCES if ref in REFERENCES[:3] or
            any(r.get(f"{ref.lower()}_match", "-") != "-" for r in species.values())]
    for r in species.values():
        for ref in held:
            how = r.get(f"{ref.lower()}_match", "-")
            for group in (r.get("supergroup", "-"), "all"):
                counts[(group, ref)][how if how in MATCHES else "-"] += 1
    return [dict(supergroup=g, reference=ref, **{"none" if m == "-" else m: c[m] for m in MATCHES})
            for (g, ref), c in sorted(counts.items(), key=lambda kv: (kv[0][0] == "all", kv[0]))]


# What a reference names (since 2026-11-17): an 18S or ITS reference the species with an rRNA record, MIDORI2 those with
# an organelle gene. The share of all species (summary.json's `labels`) fell with every species the package took for
# another marker: the 2026-11 build's 244,135 species of organelle genes alone made PR2 name 11.7% of the species and
# UNITE 6.6%, where they named 47.6% and 18.2% of the 79,581 with an rRNA record (UNITE 54.1% of the fungi among them).
LABEL_MARKER = {"MIDORI2": "organelle_genes"}
NAMED = ("taxid", "species", "synonym")


def label_shares(species):
    """{reference: {marker, species, named, share}}: of the species holding the reference's marker (LABEL_MARKER;
    species.tsv's rrna_records, organelle_genes), those it names by its taxid, their name or a synonym; a reference
    that named none (not read) left out."""
    out = {}
    for ref in REFERENCES:
        column = LABEL_MARKER.get(ref, "rrna_records")
        hows = [r.get(f"{ref.lower()}_match", "-") for r in species.values() if count_of(r.get(column)) > 0]
        named = sum(h in NAMED for h in hows)
        if hows and any(h not in ("-", "none") for h in hows):
            out[ref] = dict(marker=column, species=len(hows), named=named, share=round(named / len(hows), 4))
    return out


def runtime_rows(work, genomes, species):
    """runtime.tsv's rows: each species' genome's run (its done.json), those timed (run since 2026-11-06). The
    done.json files read READ_THREADS at once (since 2026-11-11: one after another; done_files since 2026-12-09)."""
    out = []
    accs = sorted(genomes)
    read = functools.partial(done_files, work, names=("done.json",))
    for acc, files in zip(accs, util.threaded(read, accs)):
        g, done = genomes[acc], done_summary(files)
        if done is None or done.get("seconds") is None:
            continue
        out.append(dict(accession=acc, species_taxid=g["species_taxid"],
                        supergroup=species.get(g["species_taxid"], {}).get("supergroup", "-"),
                        genome_size=g.get("genome_size"), genome_bytes=done.get("bytes"),
                        searched=len(done.get("searched") or ()) or done.get("loci"), threads=done.get("threads"),
                        seconds=done["seconds"]))
    return out


# --- all of them -------------------------------------------------------------------------------------------------

def median_of(values):
    return round(statistics.median(values), 4) if values else None


# --- the paper's tables (since 2026-11-06; docs/benchmarks.md, "The paper's figures") ------------------------------

SELECTION_COLUMNS = ("supergroup", "fate", "taxa")
BREADTH_COLUMNS = ("supergroup", "ncbi_species", "eukore", "eukore_rrna_only", "compared", "both", "eukore_only",
                   "compared_only")
GENE_COLUMNS = ("accession", "species_taxid", "supergroup", "odb_nearest", "odb_self", "exon_bases", "intron_bases")
ANNOTATION_COLUMNS = ("accession", "species_taxid", "supergroup", "odb_nearest", "odb_self", "locus", "status",
                      "transcript", "gene", "exons", "ann_exons", "exact_exons", "introns", "ann_introns",
                      "exact_introns", "bases", "ann_bases", "shared_bases",
                      "source")  # since 2026-11-10 (the last column): the annotation's (ncbi, ensembl, toga2, ..)
COMPOSITION_COLUMNS = ("supergroup", "species", "with_genome", "rrna_only", "complete_median", "complete_90",
                       "with_rrna", "with_operon", "with_organelle")
FLAG_COLUMNS = ("supergroup", "confidence", "flags", "copies")
REGION_COLUMNS = ("supergroup", "source", "region", "records") + tuple(q for q, _f in QUANTILES)
ORGANELLE_COLUMNS = ("supergroup", "species", "organelle", "gene", "with_gene")
OVERLAP_COLUMNS = ("supergroup", "database", "species", "both", "eukore_only", "database_only")
COPY_COLUMNS = ("accession", "species_taxid", "supergroup", "level", "contigs", "rrna_18s", "rdna_units",
                "rdna_complete")
ODB_NAME = "BUSCO (OrthoDB)"
NEAREST_RANKS = ("genus", "family", "order", "class", "phylum")


def supergroup_of(ncbi, taxid, cache):
    if taxid not in cache:
        from . import labels  # noqa: PLC0415
        cache[taxid] = labels.group(ncbi, taxid)
    return cache[taxid]


def selection_rows(fates, ncbi):
    """selection.tsv: per supergroup what became of NCBI's taxa with an assembly (genomes.fates)."""
    counts, cache = collections.Counter(), {}
    for taxid, fate in fates.items():
        counts[(supergroup_of(ncbi, taxid, cache), fate)] += 1
    return [dict(supergroup=g, fate=f, taxa=n) for (g, f), n in sorted(counts.items())]


TAXA_COLUMNS = ("taxid", "name", "rank", "supergroup", "fate", "assemblies", "reasons")


def taxa_rows(fates, ncbi):
    """selection_taxa.tsv (since 2026-11-12): selection.tsv's taxa one by one, each NCBI taxon with an assembly and
    what became of it (genomes.fates): the list a reader checks a species against, the published list of the genomes
    left out with why, and what the taxa NCBI holds a genome of are counted by at every rank
    (benchmarks/eukore_bench/resource.py). `assemblies`: NCBI's of the taxon; `reasons`: a chosen genome's flags, or
    the flags that excluded an excluded taxon's assemblies with the assemblies of each (`contaminated:2`), `;`
    between them (fates' `reasons`; `-` for none, or a fates dict without them)."""
    cache, reasons = {}, getattr(fates, "reasons", {})
    rows = []
    for t, fate in sorted(fates.items()):
        n, flags = reasons.get(t, ("-", {}))
        rows.append(dict(taxid=t, name=ncbi.name.get(t, "-"), rank=ncbi.rank.get(t, "-"),
                         supergroup=supergroup_of(ncbi, t, cache), fate=fate, assemblies=n or "-",
                         reasons="; ".join(f"{f}:{c}" if c > 1 else f for f, c in sorted(flags.items())) or "-"))
    return rows


def compared_species(table, ncbi, inside=None):
    """The species another reference holds (its record<TAB>taxid table), within inside's clades."""
    out = set()
    with util.open_text(table) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[1].isdigit():
                sp = ncbi.species_of(int(f[1]))
                if ncbi.rank.get(sp) == "species" and (inside is None or inside(sp)):
                    out.add(sp)
    return out


def breadth_rows(species, fates, other, ncbi):
    """breadth.tsv: per supergroup (and `all`) NCBI's species with an assembly, Eukore's species (with a genome; with
    rRNA alone), another reference's (other: its species, or None) and the two's overlap."""
    cache = {}
    ncbi_species = collections.Counter(supergroup_of(ncbi, t, cache) for t, f in (fates or {}).items()
                                       if f not in ("not a species", "placeholder", "hybrid"))
    with_genome = {int(t): r["supergroup"] for t, r in species.items() if r["representative"] != "-"}
    # a species of rRNA records alone (format 7's species of organelle genes alone are neither)
    rrna_only = collections.Counter(r["supergroup"] for r in species.values()
                                    if r["representative"] == "-" and r.get("source", "rrna") == "rrna")
    theirs = {sp: supergroup_of(ncbi, sp, cache) for sp in (other or ())}
    groups = sorted(set(ncbi_species) | set(with_genome.values()) | set(rrna_only) | set(theirs.values()))
    rows = []
    for g in groups + ["all"]:
        mine = {sp for sp, x in with_genome.items() if g in (x, "all")}
        their = {sp for sp, x in theirs.items() if g in (x, "all")}
        rows.append(dict(supergroup=g, ncbi_species=sum(ncbi_species.values()) if g == "all" else ncbi_species[g],
                         eukore=len(mine), eukore_rrna_only=sum(rrna_only.values()) if g == "all" else rrna_only[g],
                         compared=len(their) if other is not None else "-",
                         both=len(mine & their) if other is not None else "-",
                         eukore_only=len(mine - their) if other is not None else "-",
                         compared_only=len(their - mine) if other is not None else "-"))
    return rows


def reference_species(references, ncbi, inside=None, index=None):
    """{reference name: its NCBI species} of labels.Reference's (PR2, KSGP, EUKARYOME's long reads: paper() adds its
    SSU set's): each species name of the reference that is an NCBI species' name or synonym (rrna.name_index), within
    inside's clades."""
    index = index if index is not None else rrna.name_index(ncbi)
    out = {}
    for ref in references:
        found = set()
        for name in ref.species:
            t = index.get(name)
            sp = ncbi.species_of(t) if t else None
            if sp and ncbi.rank.get(sp) == "species" and (inside is None or inside(sp)):
                found.add(sp)
        out[ref.name] = found
    return out


def overlap_rows(species, databases, ncbi):
    """overlap.tsv: per supergroup (and `all`) and database ({name: its NCBI species}) the database's species, those
    in Eukore too, Eukore's alone and the database's alone. species: Eukore's, species.tsv's rows with a record."""
    cache = {}
    mine = {int(t): r.get("supergroup", "-") for t, r in species.items()}
    rows = []
    for name, theirs in databases.items():
        their = {sp: mine.get(sp) or supergroup_of(ncbi, sp, cache) for sp in theirs}
        for g in sorted(set(mine.values()) | set(their.values())) + ["all"]:
            a = {sp for sp, x in mine.items() if g in (x, "all")}
            b = {sp for sp, x in their.items() if g in (x, "all")}
            rows.append(dict(supergroup=g, database=name, species=len(b), both=len(a & b), eukore_only=len(a - b),
                             database_only=len(b - a)))
    return rows


MISSING_COLUMNS = ("database", "species_taxid", "species", "supergroup")


def missing_rows(sets, ncbi, own):
    """missing.tsv (since 2026-11-18): the species each database (sets: {name: its NCBI species}, own: Eukore's name
    in it) holds that Eukore holds no record of, named: overlap.tsv's `database_only`, which counts them (the
    2026-11-17 build lacked 36,415 of UNITE's 58,038 species, 14,590 of MIDORI2's 295,550 and 62 of EukDetect2's
    6,594) with nothing to look at them by."""
    cache = {}
    return [dict(database=name, species_taxid=sp, species=ncbi.name.get(sp, "-"),
                 supergroup=supergroup_of(ncbi, sp, cache))
            for name, theirs in sorted(sets.items()) if name != own for sp in sorted(theirs - sets[own])]


def copy_rows(genomes, species):
    """rrna_copies.tsv: each species' genome's rRNA as extracted (genomes.tsv: its 18S spans, rDNA units, whole
    units). An assembly collapses a tandem rDNA array: these are the copies assembled, not the genome's."""
    return [dict(accession=a, species_taxid=g["species_taxid"],
                 supergroup=species.get(g["species_taxid"], {}).get("supergroup", "-"), level=g.get("level", "-"),
                 contigs=g.get("contigs", "-"), rrna_18s=g.get("rrna_18s", "-"), rdna_units=g.get("rdna_units", "-"),
                 rdna_complete=g.get("rdna_complete", "-"))
            for a, g in sorted(genomes.items()) if g.get("source") != "no_assembly"]


def odb_distance(odb, ncbi, held):
    """{species: (rank shared with the nearest other species of BUSCO's dataset: genus .. phylum, or none; whether
    the species is itself in the dataset)} of the package's species (held)."""
    theirs = {ncbi.species_of(t) for t in odb.species()}
    names = {r: collections.Counter() for r in NEAREST_RANKS}
    for sp in theirs:
        for r, name in ncbi.ranks(sp).items():
            if r in names and name:
                names[r][name] += 1
    out = {}
    for sp in held:
        mine, own = ncbi.ranks(sp), sp in theirs
        out[sp] = (next((r for r in NEAREST_RANKS if mine.get(r) and names[r][mine[r]] - (1 if own else 0) > 0),
                        "none"), "t" if own else "f")
    return out


def annotation_rows(work, genomes, species, distance):
    """annotation.tsv: each compared copy (WORK/done/<accession>/annotation.tsv, annotation.py) with its genome's
    supergroup and distance to BUSCO's dataset. The genomes read READ_THREADS at once (util.threaded; since 2026-11-11:
    one after another)."""
    from . import annotation as ann  # noqa: PLC0415
    from .genomes import done_dir  # noqa: PLC0415
    out = []
    accs = sorted(a for a, g in genomes.items() if copies_kept(g))
    read = functools.partial(store.members, wanted=(ann.TABLE,))
    for acc, got in zip(accs, util.threaded(read, [done_dir(work, acc) for acc in accs])):
        g = genomes[acc]
        sp = int(g["species_taxid"])
        near, own = distance.get(sp, ("-", "-"))
        for r in store.table_of(store.decoded(ann.TABLE, (got or {}).get(ann.TABLE))):
            out.append(dict(r, accession=acc, species_taxid=sp, odb_nearest=near, odb_self=own,
                            supergroup=species.get(str(sp), {}).get("supergroup", "-")))
    return out


def region_rows(folder, species):
    """rrna_regions.tsv: per supergroup, source and region the region's length's quantiles; the organelle genes'
    (organelle/genes.tsv, those not partial) as source `mitochondrion` or `plastid`, region the gene (SSU: 12S in
    animals' mitochondria; COX1 from its first base to its last, introns and all)."""
    lengths = collections.defaultdict(list)
    for r in rows_of(os.path.join(folder, "rrna", "records.tsv")):
        g = species.get(r["species_taxid"], {}).get("supergroup", "-")
        for name, a, b in rrna.parse_regions(r["regions"]) or ():
            lengths[(g, r["source"], name)].append(b - a)
    for r in rows_of(os.path.join(folder, "organelle", "genes.tsv")):
        if r.get("partial") == "f" and str(r.get("length", "")).isdigit():
            g = species.get(r["species_taxid"], {}).get("supergroup", "-")
            lengths[(g, r["organelle"], r["gene"])].append(int(r["length"]))
    out = []
    for (g, source, name), values in sorted(lengths.items()):
        values.sort()
        out.append(dict(supergroup=g, source=source, region=name, records=len(values),
                        **{q: quantile(values, f) for q, f in QUANTILES}))
    return out


def organelle_rows(folder, species):
    """organelle.tsv: per supergroup its species and those with each organelle gene."""
    held = collections.defaultdict(set)
    for r in rows_of(os.path.join(folder, "organelle", "genes.tsv")):
        held[(r["organelle"], r["gene"])].add(r["species_taxid"])
    per_group = collections.Counter(r["supergroup"] for r in species.values())
    out = []
    for g, n in sorted(per_group.items()):
        for (organelle, gene), taxa in sorted(held.items()):
            out.append(dict(supergroup=g, species=n, organelle=organelle, gene=gene,
                            with_gene=sum(1 for t in taxa if species.get(t, {}).get("supergroup") == g)))
    return out


def annotation_figures(rows):
    """annotation.tsv's rows' headline: genomes, copies, the share on an annotated gene, of those copies' introns the
    share exact, their coding bases' recall and precision."""
    matched = [r for r in rows if r["transcript"] != "-"]
    introns = sum(int(r["introns"]) for r in matched)
    shared = sum(int(r["shared_bases"]) for r in matched)
    return {"genomes": len({r["accession"] for r in rows}), "copies": len(rows),
            "on_an_annotated_gene": round(len(matched) / len(rows), 4) if rows else None,
            "introns_exact": round(sum(int(r["exact_introns"]) for r in matched) / introns, 4) if introns else None,
            "bases_recall": round(shared / max(1, sum(int(r["ann_bases"]) for r in matched)), 4),
            "bases_precision": round(shared / max(1, sum(int(r["bases"]) for r in matched)), 4)}


def count_of(text):
    try:
        return int(text)
    except (TypeError, ValueError):
        return 0


def composition_rows(folder, species, complete):
    """composition.tsv (since 2026-11-10): per supergroup (and `all`) what the package holds of its species
    (species.tsv): with a genome (or a transcriptome, or records: a representative) and with rRNA records alone; their
    genomes' median share of complete BUSCOs and the share at 90% or more (complete: completeness.tsv's rows); the
    species with an rRNA record, with a whole operon (rrna/records.tsv's rDNA) and with an organelle gene."""
    operon = {r["species_taxid"] for r in rows_of(os.path.join(folder, "rrna", "records.tsv")) if r["kind"] == "rDNA"}
    shares = collections.defaultdict(list)
    for r in complete:
        for g in (r["supergroup"], "all"):
            shares[g].append(float(r["complete"]))
    counts = collections.defaultdict(collections.Counter)
    for taxid, r in species.items():
        for g in (r["supergroup"], "all"):
            c = counts[g]
            c["species"] += 1
            c["with_genome"] += r["representative"] != "-"
            c["rrna_only"] += r["representative"] == "-" and r.get("source", "rrna") == "rrna"
            c["with_rrna"] += count_of(r.get("rrna_records")) > 0
            c["with_operon"] += str(taxid) in operon
            c["with_organelle"] += count_of(r.get("organelle_genes")) > 0
    rows = []
    for g in sorted(g for g in counts if g != "all") + ["all"]:
        c, v = counts[g], shares.get(g, [])
        rows.append(dict(supergroup=g, **{k: c[k] for k in COMPOSITION_COLUMNS[1:4]},
                         complete_median=f"{statistics.median(v):.3f}" if v else "-",
                         complete_90=f"{sum(x >= 0.9 for x in v) / len(v):.3f}" if v else "-",
                         **{k: c[k] for k in COMPOSITION_COLUMNS[6:]}))
    return rows


def paper(folder, out, ncbi, genomes, species, odb, fates, inside, summary, databases=None):
    """The tables of the paper's figures beyond the benchmarks' own, of the package alone (each where its inputs are
    there; the other references' columns and rows and the read benchmark: benchmarks/eukore_bench/compare.py, since
    2026-11-12): selection, breadth, overlap, the rRNA copies; gene_tables and annotation_tables the others (since
    2026-12-09, run apart). databases: {name: its NCBI species} of the other references the build read (overlap.tsv,
    with BUSCO's dataset)."""
    if fates:
        write(out, "selection.tsv", SELECTION_COLUMNS, selection_rows(fates, ncbi))
        write(out, "selection_taxa.tsv", TAXA_COLUMNS, taxa_rows(fates, ncbi))
    rows = breadth_rows(species, fates, None, ncbi)
    write(out, "breadth.tsv", BREADTH_COLUMNS, rows)
    summary["breadth"] = next(({k: v for k, v in r.items() if k != "supergroup"} for r in rows
                               if r["supergroup"] == "all"), {})
    databases = dict(databases or {})
    if odb:
        databases[ODB_NAME] = {sp for sp in (ncbi.species_of(t) for t in odb.species())
                               if sp and ncbi.rank.get(sp) == "species" and (inside is None or inside(sp))}
    if "EUKARYOME" in databases:  # its SSU set's species too (since 2026-12-23; until then its long reads' alone)
        databases["EUKARYOME"] = databases["EUKARYOME"] | {
            ncbi.merged.get(int(t), int(t)) for t, r in species.items() if r.get("eukaryome_match") in NAMED}
    if databases:
        # Eukore's: those it holds a record of (since 2026-12-23: 235 of the 2026-11-17 build's species have none)
        rows = overlap_rows({t: r for t, r in species.items() if any(
            count_of(r.get(k)) > 0 for k in ("loci", "rrna_records", "organelle_genes"))}, databases, ncbi)
        write(out, "overlap.tsv", OVERLAP_COLUMNS, rows)
        summary["overlap"] = {r["database"]: {k: r[k] for k in ("species", "both", "eukore_only", "database_only")}
                              for r in rows if r["supergroup"] == "all"}
        # since 2026-11-12: the databases' species themselves, which overlap.tsv counts two by two: what the species
        # several databases share are counted from (benchmarks/eukore_bench/databases.py's upset.tsv)
        write(out, "database_species.tsv", ("database", "species_taxid"),
              [dict(database=name, species_taxid=sp) for name, held in databases.items() for sp in sorted(held)])
    write(out, "rrna_copies.tsv", COPY_COLUMNS, copy_rows(genomes, species))


def gene_tables(out, genomes, species, distance, flags, gene_bases, summary):
    """genes.tsv (each genome's copies' exon and intron bases: gene_bases {accession: (exon, intron)}, with its
    distance to BUSCO's dataset: odb_distance's) with summary.json's intron_share, and flags.tsv (flags: Counter of
    (supergroup, confidence, flags) of the copies)."""
    rows = []
    for acc, g in sorted(genomes.items()):
        sp = int(g["species_taxid"])
        near, own = distance.get(sp, ("-", "-"))
        exon, intron = gene_bases.get(acc, (0, 0))
        rows.append(dict(accession=acc, species_taxid=sp, supergroup=species.get(str(sp), {}).get("supergroup", "-"),
                         odb_nearest=near, odb_self=own, exon_bases=exon, intron_bases=intron))
    write(out, "genes.tsv", GENE_COLUMNS, rows)
    by_group = collections.defaultdict(lambda: [0, 0])
    for r in rows:
        by_group[r["supergroup"]][0] += r["exon_bases"]
        by_group[r["supergroup"]][1] += r["intron_bases"]
    summary["intron_share"] = {g: round(i / (e + i), 4) for g, (e, i) in sorted(by_group.items()) if e + i}
    write(out, "flags.tsv", FLAG_COLUMNS, [dict(supergroup=g, confidence=t, flags=f, copies=n)
                                           for (g, t, f), n in sorted(flags.items())])


def annotation_tables(folder, out, work, genomes, species, distance, summary, log):
    """annotation.tsv (the copies against their genome's annotation, given the work folder: annotation_rows) with
    summary.json's annotation, rrna_regions.tsv and organelle.tsv."""
    if work:
        rows = annotation_rows(work, genomes, species, distance)
        if rows:
            write(out, "annotation.tsv", ANNOTATION_COLUMNS, rows)
            summary["annotation"] = dict(annotation_figures(rows),
                                         sources=dict(collections.Counter(r.get("source", "ncbi") for r in rows)))
            # since 2026-11-10: per annotation source, and per rank shared with BUSCO's dataset (Figure 1b)
            for key, of in (("by_source", lambda r: r.get("source") or "ncbi"),
                            ("by_distance", lambda r: "own" if r["odb_self"] == "t" else r["odb_nearest"])):
                groups = collections.defaultdict(list)
                for r in rows:
                    groups[of(r)].append(r)
                summary["annotation"][key] = {g: annotation_figures(rs) for g, rs in sorted(groups.items())}
            log(f"benchmarks: {len(rows)} copies against their genome's annotation "
                f"({ {k: v for k, v in summary['annotation'].items() if not k.startswith('by_')} })")
        else:
            summary["left_out"]["annotation"] = "no genome compared with its annotation (annotation.py)"
    write(out, "rrna_regions.tsv", REGION_COLUMNS, region_rows(folder, species))
    write(out, "organelle.tsv", ORGANELLE_COLUMNS, organelle_rows(folder, species))


def alone(folder, out, ncbi, genomes, species, odb, work, fates, inside, databases, marker_folder, distance, log):
    """The benchmarks that need none of the BUSCOs' nor the resolution's results (run beside them since 2026-12-09):
    rrna.tsv, markers.tsv, primers.tsv, the barcode gap, labels.tsv, runtime.tsv and the paper's tables but genes.tsv
    and flags.tsv (gene_tables) -> summary.json's figures in its order: (those before intron_share, those after it),
    each with its own left_out."""
    summary, after = {"left_out": {}}, {"left_out": {}}
    rows = rrna_rows(folder)
    if rows:
        write(out, "rrna.tsv", RRNA_COLUMNS, rows)
        operons = [r for r in rows if r["kind"] == "rDNA"]
        n_operons = sum(r["records"] for r in operons)
        summary["rrna"] = {"records": sum(r["records"] for r in rows), "operons": n_operons,
                           "lsu_complete_of_operons": round(sum(r["lsu_complete"] for r in operons) / n_operons, 4)
                           if n_operons else None}
    rows = marker_rows(folder, ncbi, marker_folder)
    if rows:  # Eukore's own markers against UniProt's proteins of the same species (since 2026-11-07)
        write(out, "markers.tsv", MARKER_COLUMNS, rows)
        summary["markers"] = {}
        for m in sorted({r["marker"] for r in rows}):
            v = collections.Counter(r["verdict"] for r in rows if r["marker"] == m)
            summary["markers"][m] = dict(species=sum(v.values()), **{k: v[k] for k in ("concordant", "similar",
                                                                                      "discordant", "missed")})
        log(f"benchmarks: markers against UniProt's same species: {summary['markers']}")
    rows = primer_rows(folder, species)
    if rows:
        write(out, "primers.tsv", PRIMER_COLUMNS, rows)
        summary["primers"] = {r["pair"]: float(r["share"]) for r in rows if r["supergroup"] == "all"}
        summary["primers_target"] = primers_on_target(rows)
    else:
        summary["left_out"]["primers"] = "no amplicons (a package before format 5)"
    gap = list(rows_of(os.path.join(folder, "intraspecific", "barcode_gap.tsv")) or ())
    if gap:  # the panel's barcode gap (intraspecific.py): per marker, the species resolved of those measured
        by_marker = collections.defaultdict(list)
        for r in gap:
            if r["resolved"] in ("t", "f"):
                by_marker["BUSCO (all)" if r["marker"].endswith("at2759") else r["marker"]].append(r["resolved"] == "t")
        summary["barcode_gap"] = {m: {"species_markers": len(v), "resolved": round(sum(v) / len(v), 4)}
                                  for m, v in sorted(by_marker.items())}
    else:
        summary["left_out"]["barcode_gap"] = "no intraspecific panel (--intraspecific 0, or a package before format 5)"
    rows = label_rows(species)
    write(out, "labels.tsv", LABEL_COLUMNS, rows)
    # of all the reference's rows (until 2026-11-17 without `upward`: EUKARYOME's share a little high)
    summary["labels"] = {r["reference"]: round((r["taxid"] + r["species"] + r["synonym"]) / max(1, sum(r[m] for m in (
        "taxid", "species", "synonym", "genus", "upward", "none"))), 4) for r in rows if r["supergroup"] == "all"}
    summary["labels_of_marker"] = label_shares(species)
    if work:
        rows = runtime_rows(work, genomes, species)
        if rows:
            write(out, "runtime.tsv", RUNTIME_COLUMNS, rows)
            sized = [r for r in rows if str(r["genome_size"]).isdigit() and int(r["genome_size"]) > 0]
            gb = sum(int(r["genome_size"]) for r in sized) / 1e9
            summary["runtime"] = {"genomes": len(rows),
                                  "threads": "/".join(sorted({str(r["threads"]) for r in rows})),
                                  "median_seconds": median_of([float(r["seconds"]) for r in rows]),
                                  "seconds": round(sum(float(r["seconds"]) for r in rows), 1),
                                  "seconds_per_gb": round(sum(float(r["seconds"]) for r in sized) / gb, 1)
                                  if gb else None}  # all genomes' time over all their bases: small ones' overhead
        else:
            summary["left_out"]["runtime"] = "no genome timed (genomes run before 2026-11-06)"
    else:
        summary["left_out"]["runtime"] = "no build folder (--build_dir)"
    paper(folder, out, ncbi, genomes, species, odb, fates, inside, summary, databases)
    annotation_tables(folder, out, work, genomes, species, distance, after, log)
    return summary, after


def merge(summary, part):
    """A part's figures (alone's) into summary.json's, in their order, its left_out into summary's."""
    for k, v in part.items():
        if k == "left_out":
            summary["left_out"].update(v)
        else:
            summary[k] = v


def run(folder, ncbi, odb_folder=None, vsearch=None, threads=1, work=None, nearest=None, stages=None, out=None,
        log=print, fates=None, inside=None, databases=None, marker_folder=None, clades=None, progress=None,
        searches=None):
    """The benchmarks of the package in `folder` (finished, or the build's unfinished one once its tables are written)
    into out (default folder/benchmarks), with summary.json and (since 2026-11-10) summary.md -> summary.json's
    figures. clades: a trial's number of clades (summary.md says so). ncbi: the taxonomy (the build's, or the package's
    taxonomy/); odb_folder: BUSCO's dataset (orthodb.tsv); vsearch: resolution.tsv; nearest: the build's own
    {(accession, locus): (identity, depth)} of its checks (qc.check), so that the BUSCOs are not searched again;
    work: the build's work folder (runtime.tsv, annotation.tsv); stages: [(step, seconds)] of the package stage
    (stages.tsv). The paper's (paper()): fates, genomes.fates' {taxid: fate} (selection.tsv); inside: a trial's
    clades; databases: {name: NCBI species} of the other references read (overlap.tsv: reference_species, ROD's).
    The other references and the read benchmark: benchmarks/eukore_bench/compare.py (since 2026-11-12).

    Since 2026-12-09 the parts that need none of each other's results run at once, in threads: the BUSCOs'
    (completeness, composition, OrthoDB's gene models, the hold-outs; this thread), the other markers' resolution
    (other_markers: vsearch's searches, here and on the helpers) and the tables of the package alone (alone).
    summary.json and the tables are those of one part after another, the log lines in the order the parts say them.
    Until then the 2026-11-17 build's benchmarks took 25 minutes, 12 of them the other markers' resolution, one
    marker after another, mostly waiting for searches."""
    started = time.time()
    out = out or os.path.join(folder, FOLDER)
    os.makedirs(out, exist_ok=True)
    loci = [r["locus"] for r in rows_of(os.path.join(folder, "busco", "loci.tsv"))]
    # the benchmarks split species by their group (format 5's species.tsv `group`; a format-4 package's supergroup)
    species = {r["taxid"]: dict(r, supergroup=r.get("group") or r.get("supergroup", "-"))
               for r in rows_of(os.path.join(folder, "species.tsv"))}
    genomes = {r["accession"]: r for r in rows_of(os.path.join(folder, "genomes.tsv")) if r["representative"] == "t"}
    species_of = {a: int(g["species_taxid"]) for a, g in genomes.items()}
    summary = {"species": len(genomes), "busco_loci": len(loci), "left_out": {}}

    # the dataset's own gene models of the package's species: which genomes' calls orthodb.tsv compares
    odb, models = None, {}
    if odb_folder and os.path.isfile(os.path.join(odb_folder, "scores_cutoff")):
        held = set(loci)
        odb = odb_mod.Odb(odb_folder, [l for l in odb_mod.all_loci(odb_folder) if l in held])
        models = odb_species(odb, ncbi, set(species_of.values()))
    else:
        summary["left_out"]["orthodb"] = "no BUSCO dataset (--odb)"
    compared = {a for a, sp in species_of.items() if sp in models and copies_kept(genomes[a])}
    search = vsearch and nearest is None  # the BUSCOs searched here: a package measured after its build
    if not vsearch:
        summary["left_out"]["resolution"] = "no vsearch"
    # each species' group, by which resolution_hist.tsv splits the nearest identities (since 2026-11-15)
    groups = {int(t): r["supergroup"] for t, r in species.items() if str(t).isdigit()}
    distance = odb_distance(odb, ncbi, {int(g["species_taxid"]) for g in genomes.values()}) if odb else {}
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        resolve = functools.partial(other_markers, folder, ncbi, vsearch, threads, progress, searches, log, groups)
        # a package measured after its build searches its BUSCOs below: the other markers' searches after them
        resolved = pool.submit(resolve) if vsearch and not search else None
        apart = pool.submit(alone, folder, out, ncbi, genomes, species, odb, work, fates, inside, databases,
                            marker_folder, distance, log)
        # the BUSCOs' part, in this thread
        statuses, tiers, calls = collections.defaultdict(collections.Counter), collections.defaultdict(
            collections.Counter), {}
        flags = collections.Counter()  # (supergroup, confidence, flags) -> copies: which checks fire, together
        for r in rows_of(os.path.join(folder, "busco", "copies.tsv")):
            acc = r["accession"]
            if acc not in genomes:
                continue
            statuses[acc][r["status"]] += 1
            tiers[acc][r.get("confidence", "-")] += 1
            flags[(species.get(str(species_of[acc]), {}).get("supergroup", "-"), r.get("confidence", "-"),
                   r.get("flags", "-"))] += 1
            if acc in compared or search:
                calls[(acc, r["locus"])] = {k: r.get(k, "-") for k in ("status", "query", "contig", "start", "end")}
        # of genomes: a species without an assembly holds EukDetect2's records alone (until 2026-11-06 counted, its
        # "missing" BUSCOs lowering small supergroups' medians)
        rows = completeness({a: g for a, g in genomes.items() if g.get("source") != "no_assembly"}, species, statuses,
                            tiers, len(loci))
        write(out, "completeness.tsv", COMPLETENESS_COLUMNS, rows)
        # the figures of the genomes whose copies the package holds (since 2026-11-14: a poor or partial genome's are
        # left out, tiers.py), and against each group's expected BUSCOs too
        kept = [r for r in rows if copies_kept(r)]
        by_group, by_group_expected = collections.defaultdict(list), collections.defaultdict(list)
        for r in kept:
            by_group[r["supergroup"]].append(float(r["complete"]))
            if r.get("complete_expected", "-") != "-":
                by_group_expected[r["supergroup"]].append(float(r["complete_expected"]))
        every = [float(r["complete"]) for r in kept]
        expected = [v for vs in by_group_expected.values() for v in vs]
        summary["completeness"] = {"median": median_of(every),
                                   "at_least_90": round(sum(v >= 0.9 for v in every) / len(every), 4) if every
                                   else None,
                                   "by_supergroup": {g: median_of(v) for g, v in sorted(by_group.items())}}
        if expected:
            summary["completeness"].update(
                median_expected=median_of(expected),
                expected_by_supergroup={g: median_of(v) for g, v in sorted(by_group_expected.items())},
                tiers=dict(collections.Counter(r.get("tier", "-") for r in rows)))
        log(f"benchmarks: completeness of {len(rows)} genomes, median {summary['completeness']['median']}")
        # since 2026-11-10: what the package holds per supergroup; its medians those of the genomes whose copies it
        # holds (since 2026-11-15: a dropped genome's copies are none, its completeness 0 in completeness.tsv, its
        # `tier` says why)
        composition = composition_rows(folder, species, kept)
        write(out, "composition.tsv", COMPOSITION_COLUMNS, composition)
        summary["composition"] = {k: v for k, v in composition[-1].items() if k != "supergroup"}

        # the copies' coding sequences, where a benchmark needs them: exons from features.tsv, copies per locus
        exons = collections.defaultdict(list)
        gene_bases = collections.defaultdict(lambda: [0, 0])  # accession -> its copies' exon and intron bases
        for f in rows_of(os.path.join(folder, "busco", "features.tsv")):
            if f["kind"] in ("exon", "intron") and f["accession"] in genomes:
                gene_bases[f["accession"]][f["kind"] == "intron"] += int(f["end"]) - int(f["start"])
            wanted = f["accession"] in compared or (search and f["accession"] in genomes)
            if f["kind"] in ("exon", "frameshift") and wanted:  # qc.spliced leaves the frameshifts' bases out
                exons[(f["accession"], f["locus"])].append((f["kind"], int(f["start"]), int(f["end"])))
        odb_rows, busco_nearest = [], collections.defaultdict(list)
        if vsearch and nearest is not None:
            for (acc, locus), found in nearest.items():
                if acc in genomes:
                    busco_nearest[locus].append((found[0], found[1], groups.get(species_of[acc], "-")))
        need = compared | (set(genomes) if search else set())
        # each genome's held-out calls and (since 2026-11-09) its clade hold-out's levels, against OrthoDB's gene
        # models: its files read in one look, READ_THREADS genomes at once (since 2026-12-09: one file after another)
        held, levels = {}, {}
        accs = sorted(compared)
        for acc, files in zip(accs, util.threaded(functools.partial(done_files, work), accs)):
            held[acc], levels[acc] = held_out_calls(work, acc, files=files or {}), clade_levels(work, acc, files or {})
        clade_tallies, clade_records = collections.defaultdict(collections.Counter), {}
        for locus in loci:
            cds = {}
            if need and os.path.isfile(os.path.join(folder, "busco", "copies", f"{locus}.fna.gz")):
                cds = {a: qc.spliced(seq, exons[(a, locus)]) for a, seq in package.read_copies(folder, locus).items()
                       if a in need and (a, locus) in calls}
            for acc in accs:
                references = models[species_of[acc]].get(locus)
                if references:
                    odb_rows.append(orthodb_row(acc, species_of[acc], locus, calls.get((acc, locus)),
                                                cds.get(acc, ""), references, ncbi,
                                                held[acc].get(locus) if held[acc] else None))
                    table = ncbi.code_of(species_of[acc])
                    for level, (level_calls, record) in levels[acc].items():
                        t = clade_tallies[(acc, species_of[acc], level)]
                        clade_records[(acc, level)] = record
                        t["loci"] += 1
                        h = level_calls.get(locus)
                        if not h or h["status"] == "Missing":
                            t["missed"] += 1
                            continue
                        t[compare_cds(h["cds"], table, references)[4]] += 1
                        place, span = place_of(calls.get((acc, locus)), h) if calls.get((acc, locus)) else ("-", "-")
                        if place == "same":
                            t["same_gene"] += 1
                            t["span_90"] += float(span) >= 0.9
            if search:
                got = qc.check({(a, locus): s for a, s in cds.items()}, species_of, ncbi, vsearch, threads)
                busco_nearest[locus] = [(c["nearest_id"], c["nearest_depth"], groups.get(species_of[a], "-"))
                                        for (a, _locus), c in got.items()]
        if odb:
            for r in odb_rows:
                sp = species.get(str(r["species_taxid"]), {})
                r.update(name=sp.get("name", "-"), supergroup=sp.get("supergroup", "-"))
            write(out, "orthodb.tsv", ORTHODB_COLUMNS, odb_rows)
            summary["orthodb"] = dict(verdict_summary(odb_rows), species=len(compared))
            log(f"benchmarks: {len(odb_rows)} BUSCOs of {len(compared)} species against OrthoDB's own "
                f"({summary['orthodb']['verdicts']})")
            rows = [r for r in odb_rows if r["held_out_verdict"] != "-"]
            if rows:  # the calls made without the species' own proteins: the measure that is not circular
                summary["orthodb"]["held_out"] = dict(verdict_summary(rows, "held_out_"), place=place_summary(rows))
                log(f"benchmarks: held-out calls of {summary['orthodb']['held_out']['species']} species "
                    f"({summary['orthodb']['held_out']['verdicts']}; {summary['orthodb']['held_out']['place']})")
            elif compared:
                summary["left_out"]["orthodb_held_out"] = "no held-out calls (genomes run before 2026-11-06, or no " \
                                                          "--build_dir)"
            rows = holdout_rows(clade_tallies, clade_records, species)
            if any(r["level"] != "species" for r in rows):  # the clade hold-out (since 2026-11-09)
                write(out, "holdout.tsv", HOLDOUT_COLUMNS, rows)
                summary["orthodb"]["clade_hold_out"] = holdout_summary(rows)
                summary["orthodb"]["reach"] = reach_summary(rows)
                log(f"benchmarks: clade hold-out of {len({r['accession'] for r in rows})} genomes: "
                    + ", ".join(f"{lv} {s['concordant_of_called']} of {s['called']} called"
                                for lv, s in summary["orthodb"]["clade_hold_out"].items()))
            elif compared:
                summary["left_out"]["clade_hold_out"] = "no clade hold-out calls (genomes run before 2026-11-09, or " \
                                                        "--held_out_ranks none)"

        if vsearch:
            markers = dict(busco_nearest)
            markers[ALL_BUSCOS] = [v for locus, vs in busco_nearest.items() if locus in set(loci)
                                   for v in vs]  # the BUSCOs alone
            # since 2026-11-14: the 18S, the ITS, the 28S' D1-D2, the organelle barcodes
            others = resolved.result() if resolved else resolve()
            markers.update(others)
            rows = resolution_rows({m: v for m, v in markers.items() if v})
            write(out, "resolution.tsv", RESOLUTION_COLUMNS, rows)
            write(out, "resolution_hist.tsv", HIST_COLUMNS, resolution_hist({m: v for m, v in markers.items() if v}))
            summary["resolution"] = {}
            for r in rows:  # every copy, and (since 2026-11-10, `congeners`) those whose nearest species is a congener
                if r["marker"] in (ALL_BUSCOS,) + OTHER_MARKERS and r["shared_rank"] in ("all", "genus"):
                    figures = {"copies": r["copies"], "under_99": round(r["under_99"] / r["copies"], 4),
                               "under_97": round(r["under_97"] / r["copies"], 4)}
                    entry = summary["resolution"].setdefault(r["marker"], {})
                    if r["shared_rank"] == "all":
                        entry.update(figures)
                    else:
                        entry["congeners"] = figures
            log(f"benchmarks: resolution of {len(busco_nearest)} BUSCOs and {len(others.get('18S', ()))} species' 18S")
        first, after = apart.result()
    merge(summary, first)
    gene_tables(out, genomes, species, distance, flags, {a: tuple(v) for a, v in gene_bases.items()}, summary)
    merge(summary, after)
    if stages is not None:
        write(out, "stages.tsv", ("step", "seconds"),
              [dict(step=s, seconds=f"{t:.1f}") for s, t in stages] +
              [dict(step="benchmarks", seconds=f"{time.time() - started:.1f}")])
    with open(os.path.join(out, "summary.json"), "w", newline="\n") as fh:
        json.dump(summary, fh, indent=1)
    # since 2026-11-10: the headline figures as Markdown tables, for a reader without a JSON viewer
    name = re.sub(r"^\..+-\d+\.(.+)\.partial$", r"\1", os.path.basename(os.path.normpath(folder)))  # util.part_of's
    with open(os.path.join(out, "summary.md"), "w", newline="\n") as fh:
        fh.write(summary_md(summary, name, clades, composition))
    return summary


def pct(v):
    return "-" if v is None else f"{100 * v:.1f}%"


def summary_md(s, name, clades=None, composition=None):
    """summary.json's figures (s) as Markdown: the headline table (the README's), then (composition.tsv's rows given)
    what the package holds per supergroup."""
    lines = ["| benchmark | figure |", "|---|---|",
             f"| package | {name}{f' (a trial: {clades} clades)' if clades else ''}, {s['species']:,} species' "
             f"genomes, {s['busco_loci']} BUSCOs |"]
    c = s.get("composition")
    if c:
        lines.append(f"| species; with a genome; with rRNA records alone | {c['species']:,}; {c['with_genome']:,}; "
                     f"{c['rrna_only']:,} |")
        lines.append(f"| species with an rRNA record; a whole operon; an organelle gene | {c['with_rrna']:,}; "
                     f"{c['with_operon']:,}; {c['with_organelle']:,} |")
    for rank, r in (s.get("breadth_ranks") or {}).items():  # benchmarks/eukore_bench/resource.py's (2026-11-12)
        if rank in ("genus", "family", "order", "class", "phylum"):
            of = f" of NCBI's {r['ncbi_genome']:,} with a genome" if isinstance(r.get("ncbi_genome"), int) else ""
            named = f" ({r['ncbi_named']:,} named)" if isinstance(r.get("ncbi_named"), int) else ""
            plural = {"genus": "genera", "family": "families", "class": "classes", "phylum": "phyla"}
            held = [f"{r[k]:,}" for k in ("eukore_busco", "eukore") if isinstance(r.get(k), int)]  # since 2026-12-23
            lines.append(f"| {plural.get(rank, rank + 's')} with a genome; "
                         f"{'with a BUSCO gene; ' if len(held) > 1 else ''}with any record | "
                         f"{r['eukore_genome']:,}{of}{named}; {'; '.join(held)} |")
    c = s.get("content")
    if c:
        lines.append("| species holding it from their own assembly (from any source) | " + "; ".join(
            f"{m} {v['same_assembly']:,} ({v['species']:,})" for m, v in c.items()) + " |")
    for panel, r in (s.get("panels") or {}).items():
        rest = ", ".join(f"{r[k]} {label}" for k, label in (("records", "with rRNA records alone"),
                                                           ("absent", "absent"), ("not found", "not found in NCBI"))
                         if r.get(k))
        lines.append(f"| {panel}: entries with a genome | {r['genome']} of {r['entries']}"
                     f"{f' ({rest})' if rest else ''} |")
    u = s.get("upset")  # benchmarks/eukore_bench/databases.py's (2026-11-12)
    if u and len(u.get("databases", ())) > 1:
        lines.append(f"| species in Eukore and in none of {len(u['databases']) - 1} other databases | "
                     f"{u['eukore_alone']:,} |")
    for marker, r in (s.get("novel") or {}).items():
        if r.get("new") not in (None, "-"):
            lines.append(f"| species with a genome's {marker} named in none of {r['references']} | {r['new']:,} of "
                         f"{r['genome']:,} |")
    for name, r in (s.get("agreement") or {}).items():
        lines.append(f"| {name}: records agreeing with Eukore's genomes; another species'; unlike | "
                     f"{r['agree']:,}; {r['disagree']:,}; {r.get('unlike', 0):,} of {r['records']:,} |")
    q = (s.get("quality") or {}).get("genome")  # benchmarks/eukore_bench/checks.py's and tree.py's (2026-11-12)
    if q and q.get("of"):
        flagged, foreign = q["checks"].get("any flag", 0), q["checks"].get("copies another clade's", 0)
        lines.append(f"| genomes NCBI or its reports flag; with copies another clade's | "
                     f"{pct(flagged / q['of'])}; {pct(foreign / q['of'])} of {q['of']:,} |")
    g = s.get("gencode")
    if g:
        lines.append(f"| genetic codes checked against the BUSCO genes: agree with NCBI's; differ; undecided | "
                     f"{g['agrees']:,}; {g['differs']:,}; {g['undecided']:,} of {g['genomes']:,} genomes |")
    t = s.get("tree")
    if t:
        lines.append(f"| NCBI's taxa that are one branch of the BUSCO tree ({t['genomes']:,} genomes, {t['loci']} "
                     f"loci) | " + "; ".join(f"{rank} {pct(v['share'])} of {v['taxa']:,}"
                                            for rank, v in t["ranks"].items()) + " |")
        lines.append(f"| genomes placed apart from their taxon in that tree | {t['strays']:,} |")
    c = s.get("completeness") or {}
    lines.append(f"| median complete BUSCOs per genome | {pct(c.get('median'))} "
                 f"({pct(c.get('at_least_90'))} of genomes at 90% or more) |")
    o = s.get("orthodb")
    if o:
        lines.append(f"| BUSCOs OrthoDB has a gene model of, called | {pct(o['called'])} of {o['pairs']:,} "
                     f"({o['species']} species) |")
        lines.append(f"| of those called, OrthoDB's gene model (5-mers ≥ 90% both ways) | "
                     f"{pct(o['concordant_of_called'])} |")
        h = o.get("held_out")
        if h:
            lines.append(f"| the same, called without the species' own proteins | {pct(h['called'])} called, "
                         f"{pct(h['concordant_of_called'])} of them OrthoDB's gene model ({h['species']} species) |")
            p = h.get("place")
            if p and p.get("both_called"):
                lines.append(f"| of those also called with its own proteins, on the same gene | {pct(p['same_gene'])} "
                             f"of {p['both_called']:,}, {pct(p['span_at_least_90'])} of them sharing 90% of the "
                             f"span; {p['rescued']} called by the rescue pass |")
        for rank, r in (o.get("reach") or {}).items():
            lines.append(f"| nearest dataset species kept shares the {rank} (clade hold-out, {r['genomes']} genomes): "
                         f"called; on the same gene; OrthoDB's gene model | {pct(r['called'])}; {pct(r['same_gene'])}; "
                         f"{pct(r['concordant'])} of {r['loci']:,} |")
    a = s.get("annotation")
    if a:
        lines.append(f"| calls laid on their genome's annotation ({a['genomes']:,} genomes): introns exact; coding "
                     f"bases' recall, precision | {pct(a['introns_exact'])}; {pct(a['bases_recall'])}, "
                     f"{pct(a['bases_precision'])} |")
        for source, r in (a.get("by_source") or {}).items():
            lines.append(f"| the same, {source}'s annotation ({r['genomes']:,} genomes) | {pct(r['introns_exact'])}; "
                         f"{pct(r['bases_recall'])}, {pct(r['bases_precision'])} |")
    for marker, r in (s.get("resolution") or {}).items():
        label = "BUSCO" if marker.startswith("BUSCO") else marker
        if "under_99" in r:
            lines.append(f"| {label} copies under 99% identical to any other species | {pct(r['under_99'])} of "
                         f"{r['copies']:,} |")
        if r.get("congeners"):
            lines.append(f"| {label} copies under 99% identical to their nearest congener | "
                         f"{pct(r['congeners']['under_99'])} of {r['congeners']['copies']:,} |")
    for marker, by in (s.get("thresholds") or {}).items():  # benchmarks/eukore_bench/guidance.py's (2026-11-12)
        label = "BUSCOs" if marker.startswith("BUSCO") else marker
        lines.append(f"| identity that parts taxa, {label} | " + "; ".join(
            f"{rank} {v['threshold']:g}% ({pct(v['accuracy'])} right)" for rank, v in by.items()) + " |")
    for marker, r in (s.get("barcode_gap") or {}).items():
        lines.append(f"| panel species told from their congeners by {marker} (barcode gap) | {pct(r['resolved'])} of "
                     f"{r['species_markers']:,} |")
    m = s.get("markers")
    if m:
        lines.append("| Eukore's own loci against UniProt's same species: concordant | " + ", ".join(
            f"{k} {v['concordant']}/{v['species']}" for k, v in m.items()) + " |")
    r = s.get("rrna")
    if r:
        lines.append(f"| rRNA records; operons with a whole 28S | {r['records']:,}; "
                     f"{pct(r['lsu_complete_of_operons'])} of {r['operons']:,} |")
    p = s.get("primers")
    if p:
        lines.append("| primer pairs: species amplified of those with a record it runs on | " + ", ".join(
            f"{k} {pct(v)}" for k, v in sorted(p.items(), key=lambda kv: -kv[1])) + " |")
    t = s.get("primers_target")
    if t:
        lines.append("| the same, of the species of the clades each pair is for | " + ", ".join(
            f"{k} {pct(v['share'])} ({'/'.join(v['groups'])})" for k, v in sorted(t.items(), key=lambda kv:
                                                                                  -kv[1]["share"])) + " |")
        # of the species whose record holds both primers' sites (since 2026-11-17): what the primers do, a published
        # barcode cut at its primers (most of MIDORI2's COX1) set apart
        held = {k: v for k, v in t.items() if v.get("share_of_sites") is not None}
        if held:
            lines.append("| the same, of those whose record holds both primers' sites | " + ", ".join(
                f"{k} {pct(v['share_of_sites'])} of {v['with_sites']:,}" for k, v in
                sorted(held.items(), key=lambda kv: -kv[1]["share_of_sites"])) + " |")
    for ref, modes in (s.get("detection") or {}).items():
        cells = []
        for mode, rank in (("in", "species"), ("held_out", "genus"), ("novel", "class")):
            got = sorted((int(k.rsplit("_", 1)[1]), v.get("f1")) for k, v in modes.items()
                         if k.rsplit("_", 1)[0] == mode)
            if got:
                cells.append(f"{rank}{' held out' if mode != 'in' else ''} " + "/".join(
                    "-" if f is None else f"{f:.2f}" for _d, f in got))
        depths = "/".join(f"{d:,}" for d in sorted({int(k.rsplit('_', 1)[1]) for k in modes}))
        lines.append(f"| detection F1, {ref} ({depths} reads) | {'; '.join(cells)} |")
    for ref, r in (s.get("reads") or {}).items():
        if r.get("censored"):
            lines.append(f"| {ref}'s genome reads censored (all secondary hits left out) | " + ", ".join(
                f"{mode} {pct(v)}" for mode, v in r["censored"].items()) + " |")
    for ref, v in (s.get("labels") or {}).items():
        lines.append(f"| species named in {ref} by name or synonym | {pct(v)} |")
    for ref, v in (s.get("labels_of_marker") or {}).items():  # since 2026-11-17: of those holding its marker
        what = "an organelle gene" if v["marker"] == "organelle_genes" else "an rRNA record"
        lines.append(f"| species with {what} named in {ref} by name or synonym | {pct(v['share'])} of "
                     f"{v['species']:,} |")
    t = s.get("runtime")
    if t:
        per_gb = f", {t['seconds_per_gb'] / 60:.0f} min per Gb of genome" if t.get("seconds_per_gb") else ""
        lines.append(f"| genome run (BUSCOs, rRNA, tiara), median | {t['median_seconds'] / 60:.1f} min on "
                     f"{t.get('threads', '?')} threads{per_gb} |")
    z = s.get("sizes")  # benchmarks/eukore_bench/history.py's (2026-11-12)
    if z:
        size = f"{z['bytes'] / 1e9:.2f} GB" if z['bytes'] >= 1e9 else f"{z['bytes'] / 1e6:.1f} MB"
        lines.append(f"| the package's size | {size} in {z['files']:,} files |")
    c = s.get("cost")
    if c:
        parts = ([f"genome runs {c['genome_runs_seconds'] / 3600:.1f} h (on {c.get('genome_runs_threads', '?')} "
                  "threads each)"] if c.get("genome_runs_seconds") else []) + \
                ([f"package stage {c['package_stage_seconds'] / 60:.0f} min"] if c.get("package_stage_seconds") else [])
        lines.append(f"| the build's cost | {'; '.join(parts)} |")
    g = s.get("growth")
    if g:
        lines.append(f"| genomes NCBI released in {g['last_year'] - 1} and {g['last_year']} | "
                     f"{pct(g['released_in_last_two_years'])} of {g['genomes']:,} |")
    c = s.get("changes")
    if c:
        lines.append(f"| since {c.get('previous_version', 'the earlier release')}: species added; removed; genomes "
                     f"replaced; updated | {c.get('added', 0):,}; {c.get('removed', 0):,}; {c.get('replaced', 0):,}; "
                     f"{c.get('updated', 0):,} ({c.get('previous', 0):,} to {c.get('species', 0):,} species) |")
    for what, why in (s.get("left_out") or {}).items():
        lines.append(f"| {what} | not measured: {why} |")
    if composition:
        lines += ["", "| supergroup | species | with a genome | rRNA alone | complete BUSCOs, median | genomes ≥ 90% "
                      "complete | with rRNA | with an operon | with an organelle gene |",
                  "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for r in composition:
            lines.append("| " + " | ".join(
                [str(r["supergroup"])] + [f"{int(r[k]):,}" for k in ("species", "with_genome", "rrna_only")] +
                [pct(float(r[k])) if r[k] != "-" else "-" for k in ("complete_median", "complete_90")] +
                [f"{int(r[k]):,}" for k in ("with_rrna", "with_operon", "with_organelle")]) + " |")
    return "\n".join(lines) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("package", help="a package folder (Eukore_<version>/)")
    p.add_argument("--build_dir", "--work", dest="work", metavar="WORK",
                   help="the build's folder (eukore_build.py --build_dir; --work before 2026-11-09): runtime.tsv, and "
                        "the defaults of --odb and --taxdump")
    p.add_argument("--sources", metavar="DIR", help="the build's sources (eukore_build.py --sources; default "
                                                    "WORK/sources): the defaults of --odb and --taxdump")
    p.add_argument("--odb", help="BUSCO's dataset the package was called with (default SOURCES/eukaryota_odb12): "
                                 "orthodb.tsv")
    p.add_argument("--taxdump", help="NCBI's taxdump (default SOURCES/taxdump.tar.gz, else the package's "
                                     "taxonomy/): the whole taxonomy finds the dataset's strains' species")
    p.add_argument("--vsearch", default="vsearch", help="vsearch (resolution.tsv)")
    p.add_argument("--out", help="where the tables go (default PACKAGE/benchmarks; the package's manifest does not "
                                 "list them)")
    p.add_argument("-t", "--threads", type=int, default=4)
    opts = p.parse_args(argv)
    from . import ncbi as ncbi_mod  # noqa: PLC0415
    src = opts.sources or (os.path.join(opts.work, "sources") if opts.work else None)
    odb_folder = opts.odb or (odb_mod.folder_of(src) if src else None)
    taxdump = opts.taxdump or (os.path.join(src, "taxdump.tar.gz") if src else None)
    ncbi = ncbi_mod.Ncbi(taxdump if taxdump and os.path.isfile(taxdump) else os.path.join(opts.package, "taxonomy"))
    summary = run(opts.package, ncbi, odb_folder, shutil.which(opts.vsearch), opts.threads, opts.work,
                  out=opts.out, log=lambda text: print(text, file=sys.stderr, flush=True))
    json.dump(summary, sys.stdout, indent=1)
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
