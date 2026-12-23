"""protal's genome sketch of the package's species (since 2026-11-19; eukore_build.py --protal BIN): made by the package
stage with protal's own `BIN sketch` while the genomes are still on disk (before the prune deletes them), and shipped
as the package's metadata/protal_sketch.bin. protal (the metagenome profiler) merges this fixed eukaryote sketch into
the sketch of its own database builds, so that the eukaryote part is made once per Eukore release; Eukore never reads
it.

The sketch's species (table_rows): each species' representative genome (genomes.tsv's representative t) whose file is
in the genomes' folder; not a transcriptome (source tsa) or EukProt's records (no_assembly), nor a genome whose copies
the package leaves out (tiers poor, partial and contaminated, unless --keep_poor_genomes: package.collect's dropped).
Its key is the representative's accession as genomes.tsv has it, which protal maps to its own species names. The
species' further assemblies still on disk (source assembly or intraspecific, and since 2026-11-20 a genome merged into
the species: an isolate-named species' genome, same_species.py) follow it under the same key: protal keeps their
windows out of the other species' sketches, not out of their own species'. The windows on the BUSCO and marker copies
are left out (protal's alignment covers those genes): each copy's span on its contig, first to last codon, introns and
all, from its genome's loci.tsv and alternates.tsv in WORK/done (positions; a copy joined across contigs gives its best
piece's span alone, as loci.tsv does). A species' entries scale with its representative's size (entries()).

The contigs that are a bacterium's DNA (since 2026-12-09) are left out whole: each flagged contig's span, 1 to its
length, under the locus CONTIG_LOCUS (build's contigs: prokaryote_screen.screen_all_contigs' flagged contigs of these
genomes, against GTDB r226 and r232). protal drops the windows its own prokaryotes share, but not those of a bacterium
its database lacks: protal called sponges, brown algae, fish and plants at ~1e-5 on simulated samples of r232-only
bacteria, by such contigs in their assemblies. They are lines of gene_positions.tsv, so its MD5 in the key changes
with them: a kept sketch is made again.

Its memory (since 2026-11-29): protal 2.5.59's `sketch --memory_gb` sets every round's candidates by the memory
given (the same sketch in far fewer rounds; until then 4 x a species' entries a round, and each round reads every genome
again: the DB0.5 build's 27,749 genomes, 6.2 TB, took ~3 h a round and went on past round 5). The build passes the
memory it may use (its --memory_gb, else 85% of SLURM's allocation: opts.memory) less its own resident memory
(memory_for), where `BIN sketch --help` names the option (takes_memory); an older protal runs without it. The memory
changes no entry, so the key leaves it out.

Its rerun cache (build), WORK/protal_sketch/: genomes.tsv and gene_positions.tsv (protal's --genomes and
--gene_positions), key.json (KEY: the binary's real path, size and mtime, the entries' options, the two files' MD5s;
and what made the sketch), sketch.log (protal's output) and protal_sketch.bin. A rerun with the same key reuses the
sketch; with another it is made again, unless more than LOST_SHARE of the kept sketch's species are the package's still
and without a genome file since (a prune): it cannot be made again from them, and the kept one serves, said stale and
why.
"""

import collections
import contextlib
import datetime
import functools
import json
import math
import os
import shutil
import subprocess

from . import store, util

FOLDER = "protal_sketch"           # in WORK
SKETCH = "protal_sketch.bin"
IN_PACKAGE = "metadata/protal_sketch.bin"
TABLE, POSITIONS, KEY, LOG = "genomes.tsv", "gene_positions.tsv", "key.json", "sketch.log"
NEXT = ".next"                     # a table being written, before the key says whether it is taken
PARTIAL = ".partial"               # the sketch being written by protal
LOST_SHARE = 0.01                  # of a kept sketch's species, their genomes gone since: above it, it is kept (build)
# Entries per species grow with its representative genome's size (since 2026-11-19; protal counts the bases as it
# reads the genome): KMERS x (its size / MB Mb)^EXPONENT, at least KMERS, with no upper bound (entries(); since
# 2026-11-20, protal 2.3.10's --kmers_exponent; KMERS at 500 Mb in proportion, KMERS / 5 to 20 x KMERS, before): a
# prokaryote's 5,000 at a prokaryote's size, 6,600 for a yeast of 12 Mb, 16,700 for 500 Mb, 26,200 for 3 Gb. For all of
# Eukore (33,341 species, 2026-11-17) ~490 M entries, ~5.9 GB on disk, ~37 GB of memory while protal sketch runs (4
# candidates of 19 bytes an entry); protal's database build takes them all (up to 20 x its prokaryotes' entries).
KMERS = 5000
MB = 4
EXPONENT = 0.25
NOT_GENOMES = ("tsa", "no_assembly")  # a transcriptome, EukProt's records: no genome to sketch
# a species' further assemblies (genomes.tsv's representative f); since 2026-11-20 a genome merged into a named species
# (same_species.SOURCE): the named species' further genome, never a species keeping its windows out of that one's
FURTHER = ("assembly", "intraspecific", "merged")
POSITION_COLUMNS = ("contig", "start", "end", "genome", "locus")  # protal reads contig, start, end (1-based, inclusive)
CONTIG_LOCUS = "prokaryote_contig"  # the locus of a flagged contig's whole span (since 2026-12-09)
SUMMARY = "protal sketch: "        # protal's summary line starts so and holds "in the sketch ("
VERSION_SECONDS = 60
GB = 2 ** 30                       # protal's --memory_gb counts GB of 2^30 bytes
MEMORY_LEAST = 1.0                 # GB: with less left for protal, no --memory_gb (its rounds as without one)


def table_rows(genomes, genome_file, left_out=()):
    """The sketch's genomes -> (rows [(species key, accession, path)]: each species' representative first, then its
    further assemblies on disk, the species in their representatives' order; missing [the representatives taken
    without a genome file]). genomes: package.collect's {accession: row} (the intraspecific panel's set by then);
    genome_file: accession -> its path; left_out: the accessions whose copies the package leaves out (collect's
    dropped): their species are not taken. The genomes' folders are listed once each (util.listed; since 2026-11-28:
    each file looked for, one after another, the 2026-11-28 build's ~29,000 on the shared file system in 11 minutes at
    no core)."""
    left_out = set(left_out)
    reps, further = {}, collections.defaultdict(list)
    for acc, g in sorted(genomes.items()):
        sp = int(g["species_taxid"])
        if g.get("representative") == "t" and g.get("source") not in NOT_GENOMES and acc not in left_out \
                and sp not in reps:
            reps[sp] = acc
        elif g.get("representative") != "t" and g.get("source") in FURTHER:
            further[sp].append(acc)
    paths = {a: genome_file(a) for a in [*reps.values(), *(o for sp in reps for o in further.get(sp, ()))]}
    with contextlib.ExitStack() as listings:
        for folder in {os.path.dirname(os.path.abspath(p)) for p in paths.values()}:
            listings.enter_context(util.listed(folder))
        there = {a for a, p in paths.items() if util.exists(p)}
    rows, missing = [], []
    for sp, acc in sorted(reps.items(), key=lambda kv: kv[1]):
        if acc not in there:
            missing.append(acc)
            continue
        rows.append((acc, acc, paths[acc]))
        rows += [(acc, other, paths[other]) for other in further.get(sp, ()) if other in there]
    return rows, missing


def spans_of(got):
    """A done genome's tables (store.members' {name: bytes}: loci.tsv, alternates.tsv) -> its copies' spans
    {(contig, start, end, locus)}, the Missing loci and those without a place left out."""
    out = set()
    for name, data in got.items():
        for r in store.table_of(store.decoded(name, data)):
            if r.get("status") not in (None, "Missing") and str(r.get("start", "")).isdigit() \
                    and str(r.get("end", "")).isdigit() and r.get("contig") not in (None, "", "-"):
                out.add((r["contig"], int(r["start"]), int(r["end"]), r["locus"]))
    return out


def positions(work, accessions, path, threads=util.READ_THREADS, contigs=None):
    """The copies' spans on the genomes (accessions, in WORK/done) into path (POSITION_COLUMNS, a header first) -> (the
    copies' spans written, the accessions without a done genome's loci.tsv: none of their copies' spans known).
    contigs: {accession: [(contig, length)]} of the contigs left out whole (since 2026-12-09: a bacterium's DNA,
    prokaryote_screen.flagged_contigs), each written 1 to its length under CONTIG_LOCUS, a genome without loci.tsv's
    too."""
    from .genomes import ALTERNATES, done_dir  # noqa: PLC0415
    read = functools.partial(store.members, wanted=("loci.tsv", ALTERNATES[0]))
    contigs = contigs or {}
    n, without = 0, []
    with open(path, "w", newline="\n") as fh:
        fh.write("\t".join(POSITION_COLUMNS) + "\n")
        for acc, got in zip(accessions, util.threaded(read, [done_dir(work, a) for a in accessions], threads)):
            spans = set()
            if not got or got.get("loci.tsv") is None:
                without.append(acc)
            else:
                spans = spans_of(got)
                n += len(spans)
            spans |= {(contig, 1, int(length), CONTIG_LOCUS) for contig, length in contigs.get(acc, ())}
            fh.writelines(f"{contig}\t{start}\t{end}\t{acc}\t{locus}\n" for contig, start, end, locus in sorted(spans))
    return n, without


def entries(kmers=KMERS, mb=MB, exponent=EXPONENT):
    """protal sketch's options of the entries per species: kmers x (the genome's size / mb Mb)^exponent, at least kmers,
    no upper bound (kmers_max 0) -> {kmers, kmers_mb, kmers_exponent, kmers_min, kmers_max} (the key's and the
    manifest's)."""
    kmers, mb = int(kmers), int(mb)
    return dict(kmers=kmers, kmers_mb=mb, kmers_exponent=float(exponent), kmers_min=kmers, kmers_max=0)


def binary_state(path):
    """The protal binary as the key takes it: its real path, size and mtime."""
    real = os.path.realpath(path)
    st = os.stat(real)
    return dict(path=real, bytes=st.st_size, mtime=int(st.st_mtime))


def version_of(binary):
    """`BIN --version`'s first line, or None where it does not run."""
    try:
        done = subprocess.run([binary, "--version"], capture_output=True, text=True, timeout=VERSION_SECONDS)
    except (OSError, subprocess.SubprocessError):
        return None
    lines = [s.strip() for s in (done.stdout or "").splitlines() + (done.stderr or "").splitlines() if s.strip()]
    return lines[0] if done.returncode == 0 and lines else None


def takes_memory(binary):
    """Whether `BIN sketch --help` names --memory_gb (protal 2.5.59 or later)."""
    try:
        done = subprocess.run([binary, "sketch", "--help"], capture_output=True, text=True, timeout=VERSION_SECONDS,
                              stdin=subprocess.DEVNULL)
    except (OSError, subprocess.SubprocessError):
        return False
    return "--memory_gb" in (done.stdout or "") + (done.stderr or "")


def resident(proc="/proc"):
    """This process's resident memory, bytes, or None without /proc."""
    try:
        with open(os.path.join(proc, "self", "statm")) as fh:
            return int(fh.read().split()[1]) * os.sysconf("SC_PAGE_SIZE")
    except (OSError, ValueError, IndexError, AttributeError):
        return None


def memory_for(memory, log=print, held=None):
    """protal sketch's --memory_gb: memory (bytes the build may use: opts.memory) less held (this process's resident
    memory, by default read now), in GB of 2^30 rounded down to a tenth -> that, or None where memory is not known or
    less than MEMORY_LEAST is left. Said in the log either way."""
    if not memory:
        log("protal sketch: the build's memory not known (--memory_gb): protal sketch runs without --memory_gb")
        return None
    held = resident() if held is None else held
    held = held if held and held > 0 else 0
    gb = math.floor((memory - held) / GB * 10) / 10
    whence = f"the build's {util.size_text(memory)}" + (f" less this process's {util.size_text(held)}" if held else "")
    if gb < MEMORY_LEAST:
        log(f"protal sketch: {whence} leaves under {MEMORY_LEAST:g} GB: protal sketch runs without --memory_gb")
        return None
    log(f"protal sketch: --memory_gb {gb:g} ({whence})")
    return gb


def read_key(folder):
    """The kept sketch's key.json ({key, about}), or None."""
    try:
        with open(os.path.join(folder, KEY)) as fh:
            got = json.load(fh)
        return got if isinstance(got, dict) and "key" in got else None
    except (OSError, ValueError):
        return None


def differences(old, new):
    """What changed between two keys, in words."""
    out = []
    if old.get("protal") != new.get("protal"):
        o, n = old.get("protal") or {}, new.get("protal") or {}
        out.append(f"another protal ({n.get('path')})" if o.get("path") != n.get("path") else
                   f"protal {n.get('path')} changed since")
    if old.get("entries") != new.get("entries"):
        o, n = old.get("entries") or {}, new.get("entries") or {}
        out.append(", ".join(f"--{k} {o.get(k)} -> {n.get(k)}" for k in dict.fromkeys([*n, *o])
                             if o.get(k) != n.get(k)))
    if old.get("table_md5") != new.get("table_md5"):
        out.append("another genome table")
    if old.get("positions_md5") != new.get("positions_md5"):
        out.append("other gene positions")
    return ", ".join(out) or "its key"


def table_keys(path):
    """The species keys (their representatives' accessions) a table names."""
    try:
        with open(path) as fh:
            return {line.split("\t")[0] for line in fh if "\t" in line}
    except OSError:
        return set()


def summary_of(log_path):
    """protal's summary line in its log (the last starting with SUMMARY and holding `in the sketch (`), or None."""
    try:
        with open(log_path, errors="replace") as fh:
            lines = [s.strip() for s in fh if s.startswith(SUMMARY) and "in the sketch (" in s]
    except OSError:
        return None
    return lines[-1] if lines else None


def tail_of(path, n=5):
    try:
        with open(path, errors="replace") as fh:
            return " | ".join(s.strip() for s in fh.readlines()[-n:] if s.strip())
    except OSError:
        return ""


def about_of(kept, state, stale=None):
    """The manifest's inputs.protal_sketch of a kept sketch (key.json's) -> dict."""
    out = dict(file=IN_PACKAGE, protal=kept["key"]["protal"]["path"], version=kept["about"].get("version"),
               **(kept["key"].get("entries") or {}), species=kept["about"].get("species"),
               genomes=kept["about"].get("genomes"), gene_spans=kept["about"].get("gene_spans"),
               made=kept["about"].get("made"), state=state)
    if kept["about"].get("prokaryote_contigs") is not None:  # a sketch made with the contig screen's (2026-12-09)
        out["prokaryote_contigs"] = kept["about"]["prokaryote_contigs"]
    if stale:
        out["stale"] = stale
    return out


def build(binary, genomes, genome_file, work, kmers=KMERS, mb=MB, threads=1, left_out=(), log=print, exponent=EXPONENT,
          memory=None, contigs=None, table=None):
    """protal's sketch of the package's species (module docstring), made by binary in WORK/protal_sketch/ or kept from
    an earlier run -> (its path, or None where there is none: a failure is said, never raised past here; the
    manifest's inputs.protal_sketch, or None). genomes, genome_file, left_out: table_rows'; or table (since
    2026-12-09): table_rows' result, made before (the sketch job's request); kmers, mb, exponent: entries'; memory: the
    bytes the build may use (opts.memory), protal's --memory_gb made of it as protal starts (memory_for) where the
    binary takes the option; contigs: {accession: [(contig, length)]} of the contigs left out whole (since 2026-12-09:
    prokaryote_screen.flagged_contigs; positions), None where not screened (the manifest then says nothing of them).
    The key changes with them (gene_positions.tsv's MD5)."""
    folder = os.path.join(work, FOLDER)
    os.makedirs(folder, exist_ok=True)
    sketch, partial = os.path.join(folder, SKETCH), os.path.join(folder, SKETCH + PARTIAL)
    rows, missing = table if table is not None else table_rows(genomes, genome_file, left_out)
    keys = list(dict.fromkeys(k for k, _a, _p in rows))
    log(f"protal sketch: {len(keys):,} species' genomes on disk ({len(rows) - len(keys):,} further assemblies of "
        f"them)" + (f"; {len(missing):,} species of the package without their genome file (pruned?), not in it "
                    f"(e.g. {missing[:3]})" if missing else ""))
    nxt = {name: os.path.join(folder, name + NEXT) for name in (TABLE, POSITIONS)}
    with open(nxt[TABLE], "w", newline="\n") as fh:
        fh.writelines(f"{k}\t{p}\n" for k, _a, p in rows)
    n_spans, without = positions(work, [a for _k, a, _p in rows], nxt[POSITIONS], contigs=contigs)
    reps_without = [a for a in without if a in keys]
    log(f"protal sketch: {n_spans:,} BUSCO and marker copies' spans left out of the windows"
        + (f"; no copies known (no done loci.tsv) of {len(reps_without):,} representatives (e.g. {reps_without[:3]}), "
           "the sketch made without their spans" if reps_without else "")
        + (f"; {len(without) - len(reps_without):,} further assemblies without (none called)"
           if len(without) > len(reps_without) else ""))
    n_contigs = None
    if contigs is not None:
        taken = [(a, c) for _k, a, _p in rows for c in contigs.get(a, ())]
        n_contigs = len(taken)
        log(f"protal sketch: {n_contigs:,} contigs of {len({a for a, _c in taken}):,} genomes left out whole "
            f"({sum(int(length) for _a, (_c, length) in taken) / 1e6:,.1f} Mb; a GTDB genome's DNA, "
            f"{CONTIG_LOCUS} in {POSITIONS})")
    options = entries(kmers, mb, exponent)
    key = dict(protal=binary_state(binary), entries=options, table_md5=util.md5(nxt[TABLE]),
               positions_md5=util.md5(nxt[POSITIONS]))
    kept = read_key(folder)
    if kept and os.path.isfile(sketch):
        if kept["key"] == key:
            for path in nxt.values():
                os.remove(path)
            log(f"protal sketch: {sketch} kept (its protal, entries, genomes and gene positions the same; made "
                f"{kept['about'].get('made')})")
            return sketch, about_of(kept, "reused")
        # its species' genomes pruned since: one made now would lack them (since 2026-12-23 told by the species the new
        # sketch would lose, LOST_SHARE of the kept one's: until then by any file of its old table gone, so that one
        # superseded assembly, or one failed download, shipped the last package's sketch)
        held = table_keys(os.path.join(folder, TABLE))
        lost = [a for a in missing if a in held]
        if len(lost) > LOST_SHARE * len(held):
            why = differences(kept["key"], key)
            for path in nxt.values():
                os.remove(path)
            log(f"WARNING: protal sketch: {sketch} kept though stale ({why}): the genomes of {len(lost):,} of its "
                f"{len(held):,} species are gone since it was made ({kept['about'].get('made')}; e.g. {lost[:2]}), so "
                "it cannot be made again")
            return sketch, about_of(kept, "stale", f"{why}; the genomes of {len(lost):,} of its {len(held):,} species "
                                                   "gone")
    for path in (sketch, partial, os.path.join(folder, KEY)):  # made anew: the kept one is not this key's
        if os.path.lexists(path):
            os.remove(path)
    for name, path in nxt.items():
        os.replace(path, os.path.join(folder, name))
    if not rows:
        log("WARNING: protal sketch: no genome of the package's species on disk: none made")
        return None, None
    cmd = [binary, "sketch", "--genomes", os.path.join(folder, TABLE), "--out", partial,
           "--gene_positions", os.path.join(folder, POSITIONS)] \
        + [a for k, v in options.items() for a in (f"--{k}", str(v))] + ["-t", str(max(1, threads))]
    if memory:
        if takes_memory(binary):
            memory_gb = memory_for(memory, log)
            cmd += ["--memory_gb", f"{memory_gb:g}"] if memory_gb else []
        else:
            log(f"protal sketch: {binary} takes no --memory_gb (protal 2.5.59 or later): each round takes 4 x a "
                "species' entries and reads every genome again")
    log("protal sketch: " + " ".join(cmd) + f" (its output: {os.path.join(folder, LOG)})")
    version = version_of(binary)
    try:
        with open(os.path.join(folder, LOG), "w") as out:
            code = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL).returncode
        why = None if code == 0 else f"exit {code}"
    except OSError as e:
        why = f"{type(e).__name__}: {e}"
    if why is None and not os.path.isfile(partial):
        why = f"no {os.path.basename(partial)} written"
    if why:
        if os.path.lexists(partial):
            os.remove(partial)
        log(f"WARNING: protal sketch failed ({why}): no protal sketch in the package; protal's output "
            f"{os.path.join(folder, LOG)}: {tail_of(os.path.join(folder, LOG))[-500:]}")
        return None, None
    os.replace(partial, sketch)
    summary = summary_of(os.path.join(folder, LOG))
    if summary:
        log("  " + summary)
    kept = dict(key=key, about=dict(version=version, species=len(keys), genomes=len(rows), gene_spans=n_spans,
                                    made=datetime.datetime.now().isoformat(timespec="seconds"), summary=summary))
    if n_contigs is not None:
        kept["about"]["prokaryote_contigs"] = n_contigs
    with open(os.path.join(folder, KEY + NEXT), "w", newline="\n") as fh:
        json.dump(kept, fh, indent=1)
    os.replace(os.path.join(folder, KEY + NEXT), os.path.join(folder, KEY))
    log(f"protal sketch: {sketch} made ({os.path.getsize(sketch):,} bytes)")
    return sketch, about_of(kept, "made")


def into_package(sketch, part):
    """A package writer (package.write's writers): the sketch as the unfinished package's metadata/protal_sketch.bin,
    a hard link to it (a copy where the file system makes none), before the manifest lists its size and MD5."""
    dest = os.path.join(part, IN_PACKAGE)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.lexists(dest):
        os.remove(dest)
    try:
        os.link(sketch, dest)
    except OSError:
        shutil.copyfile(sketch, dest)
