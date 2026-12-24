"""The marker-protein screen of protal's sketch genomes' contigs (since 2026-12-20, format 10): a contig is a
prokaryote's where its genes of GTDB's marker proteins, found by DIAMOND blastx, cluster in one GTDB order, densely.
Its flagged contigs join those of the k-mer rule (prokaryote_screen.screen_contigs) in metadata/prokaryote_contigs.tsv
and are left out of protal's sketch whole.

Why: the k-mer rule flags a contig of which one GTDB genome holds 10% of the k-mers of 31, a bacterium of a GTDB
species or genus (93% ANI over the whole contig). A symbiont of a new genus or family shares no such k-mer with GTDB:
protal (2026-12-20) found the sea pansy Renilla reniformis' (GCA_900177555.1) Mycoplasmatales symbiont (Spiroplasma-
like), its marker genes 40-78% identical to GTDB's nearest genus, kept in the sketch, and its simulations of the host
alone gave false bacterial lines (near:Bacteria 0.52, Bacilli 0.19 from host reads alone).

The reference (reference(), in SOURCES/prokaryote_screen/): GTDB's bac120 and ar53 marker proteins of the newest
release (RELEASE; genomic_files_reps/<set>_marker_genes_reps_r<R>.tar.gz, read packed), one representative genome a
genus (the first accession of each genus among the species representatives of the release's metadata, which the k-mer
screen fetches: the packed files hold the representatives' proteins alone), each protein named
<GTDB order>|<accession>|<marker>;
DIAMOND's database markers.dmnd, made once for those files and REFERENCE_VERSION (markers.json).

The query (query()): each genome's contigs of MIN_CONTIG to under MAX_CONTIG bases, the molecules its FASTA titles name
an organelle left out (rrna.organelle_of). A contig of MAX_CONTIG or more is not searched: a prokaryote's ~120 markers
cannot reach the density of the rule there, so a chromosome-level assembly costs only its small contigs. Many genomes
are searched by one DIAMOND run (batches of BATCH_BASES): DIAMOND reads and indexes its reference each run.

The search: diamond blastx SEARCH (frameshifts allowed, the best hit of each stretch of a contig, default
sensitivity); its block size by the memory there (block_size).

The rule (rule(), each genome on its own): only hits of LENGTH amino acids or more count; a hit is whole where it
covers WHOLE of its protein (a prokaryote's genes have no introns). Pass 1: a contig is a prokaryote's where one order
holds LEAST or more of its whole hits, at least half of them, and DENSITY or more a PER bases of contig. Pass 2: also a
contig whose whole hits all fall in one order that pass 1 found on RESIDENT contigs or more, where its whole hits are at
least half of its hits (a symbiont's short contigs, one or two markers each). A contig holding a BUSCO or marker copy
with introns is the eukaryote's own, not flagged (as the k-mer rule's spliced), nor does it count for pass 2; one of
which a GTDB isolate holds the k-mers is a prokaryote's all the same (prokaryote_screen.isolate_held; version 2). An
organelle the organelle pass found among the contigs (organelle_contigs: candidate contigs whose genes it found) is not
flagged either, and no order of the plastids' class opens pass 2 (PLASTID_CLASS; version 2): a plastid in pieces that
pass does not know would make its order resident, and the host's own genes of plastid origin, a whole hit on a contig,
would be taken with it (Arabidopsis, its plastid as two untitled contigs: 4 to 15 nuclear contigs). Pass 1 still takes
a cyanobacterium's contigs.
Why not identity: the host's genes of bacterial or archaeal origin (Hsp70, EF-Tu, ribosomal proteins) match 60-85%,
often whole, but scatter over 100-160 orders at 0.25 hits a Mb or fewer; a symbiont's genes cluster in one order.
Calibrated on six genomes (protal, 2026-12-20): 21 of the sea pansy's 28 Mycoplasmatales contigs (0.33 Mb), nothing in
a tunicate, a sponge, C. elegans, Arabidopsis or Drosophila; docs/methods.md says how it fared on protists, fungi and
algae.

Kept: each genome's hits in WORK/prokaryote_markers/<accession>.tsv under its key (cache_key: the reference, the
search's settings, the query's rules, the genome file's size, the step's MAJOR). The rule is applied when they are
read, so that a change to it searches nothing again.
"""

import collections
import contextlib
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import tempfile

from . import prokaryote_screen, qc, rrna, util, versions

FOLDER = prokaryote_screen.FOLDER           # in SOURCES: GTDB's marker files and the reference beside its sketches
RELEASE = prokaryote_screen.RELEASES[-1]    # the newest release's marker proteins (r232)
SETS = ("bac120", "ar53")
REFERENCE, REFERENCE_STATE = "markers.dmnd", "markers.json"
REFERENCE_VERSION = versions.major("prokaryote_markers_reference")  # the reference's make-up: another is made again
RANK = 6                 # one representative a genus: the first accession of each lineage's first RANK ranks (d .. g)
MIN_CONTIG = 1_000       # contigs searched: of MIN_CONTIG to under MAX_CONTIG bases
MAX_CONTIG = 10_000_000
SEARCH = ("-F", "15", "--range-culling", "--max-target-seqs", "1", "--evalue", "1e-10")
OUTFMT = ("qseqid", "sseqid", "pident", "length", "slen")
LENGTH = 60              # a hit counts from this many amino acids aligned
WHOLE = 0.8              # a whole hit: this share of its protein aligned or more
LEAST = 2                # pass 1: an order's whole hits on the contig, at least
DENSITY, PER = 1, 100_000  # pass 1: whole hits of the order, at least DENSITY a PER bases of contig
RESIDENT = 2             # pass 2: an order pass 1 found on this many contigs or more
PLASTID_CLASS = "c__Cyanobacteriia"  # pass 2: never an order of this class (the plastids' and the host's genes of them)
BATCH_BASES = 2_000_000_000  # query bases of the genomes one DIAMOND run searches (a larger genome alone)
GZ_RATIO = 3.4           # a gzipped FASTA's bases a byte (a batch's size before its genomes are read)
WORK_FOLDER = "prokaryote_markers"          # in WORK: each genome's hits, kept (<accession>.tsv)
KEY = "#key"             # a kept file's first line: KEY, a tab, the key it was made under
QUERY = "#query"         # its second: QUERY, its contigs and bases searched
HIT_COLUMNS = ("contig", "length", "aligned", "protein", "order", "marker", "identity")
# the package table's columns after the k-mer rule's (prokaryote_screen.CONTIG_COLUMNS; format 10): what flagged the
# contig (RULE_KMERS, RULE_MARKERS, both joined by a comma, or -), and the marker rule's order, hits, whole hits of the
# order and pass where it took the contig (- where not; also where a copy with introns keeps it: spliced)
COLUMNS = ("rule", "marker_order", "marker_hits", "marker_whole", "marker_pass")
TABLE_COLUMNS = prokaryote_screen.CONTIG_COLUMNS + COLUMNS
RULE_KMERS, RULE_MARKERS = "gtdb_kmers", "markers"
# The rule's version (its constants above, the search's settings, what it exempts): metadata/prokaryote_screened.tsv's
# marker_screen of a genome it screened, by which protal skips its own screen of that genome (its scripts/
# prokaryote_screen.py is the same rule, its VERSION this number: change both). Raised with any change to what the rule
# flags.
# 1 (2026-12-20): new. 2 (2026-12-23): pass 2 of one order alone, not opened by a plastid's order nor by contigs with a
# copy with introns; such a contig flagged where a GTDB isolate holds it.
RULE_VERSION = 2
SCREENED_TABLE = "metadata/prokaryote_screened.tsv"  # in the package: each sketch genome screened, a row each
SCREENED_COLUMNS = ("accession", "kmer_screen", "marker_screen", "marker_release", "contigs_searched", "bases_searched",
                    "flagged_kmers", "flagged_markers")


# --- the sources and the reference ----------------------------------------------------------------------------------

def release_number(rel=None):
    """A release's number as GTDB's file names hold it (rel: RELEASE where None): 232.0 -> 232."""
    return (rel or RELEASE).name.split(".")[0]


def source_files(rel=None):
    """GTDB's files the marker screen fetches -> [(name in SOURCES/prokaryote_screen, URL)]: each set's marker genes of
    the species representatives (proteins and genes, packed; r232's 10.1 GB). The genomes' taxonomy is the release's
    metadata, which the k-mer screen fetches (prokaryote_screen.fetch: RELEASE.metadata)."""
    rel = rel or RELEASE
    r = release_number(rel)
    return [(f"{s}_marker_genes_reps_r{r}.tar.gz", f"{rel.url}/genomic_files_reps/{s}_marker_genes_reps_r{r}.tar.gz")
            for s in SETS]


def reference_files(rel=None):
    """The files in SOURCES/prokaryote_screen the reference is made of: the marker genes, the release's metadata."""
    rel = rel or RELEASE
    return [n for n, _u in source_files(rel)] + list(rel.metadata)


def fetch(src_dir, download, log=print):
    """GTDB's marker genes (source_files) into SOURCES/prokaryote_screen/, each kept where there and gzip's; a file
    that is not (a host's page in its place: prokaryote_screen.looks_right) removed and fetched again. Raises OSError
    where one was not fetched, once every other file has been tried."""
    folder = prokaryote_screen.folder_of(src_dir)
    os.makedirs(folder, exist_ok=True)
    failed = []
    for name, url in source_files():
        dest = os.path.join(folder, name)
        if os.path.isfile(dest) and prokaryote_screen.looks_right(dest):
            continue
        with contextlib.suppress(FileNotFoundError):
            os.remove(dest)
        log(f"prokaryote markers: fetching {url}")
        try:
            download(url, dest)
            if not prokaryote_screen.looks_right(dest):
                os.remove(dest)
                raise OSError("not a gzip file (a page served in its place)")
        except OSError as e:
            failed.append(f"{url}: {e}")
    if failed:
        raise OSError(f"GTDB's marker genes not fetched: {'; '.join(failed)}")


def has_sources(src_dir):
    """Whether every file of the reference is in SOURCES (reference_files)."""
    folder = prokaryote_screen.folder_of(src_dir)
    return all(os.path.isfile(os.path.join(folder, n)) for n in reference_files())


def representatives(lineages, rank=RANK):
    """The species representatives' GTDB taxonomy {accession: lineage} -> {accession: its order} of one genome a taxon
    of `rank` ranks (the first accession of each, sorted)."""
    chosen = {}
    for acc in sorted(lineages):
        chosen.setdefault(";".join(lineages[acc].split(";")[:rank]), acc)
    return {acc: (lineages[acc].split(";")[3:4] or ["o__"])[0] or "o__" for acc in chosen.values()}


def marker_proteins(packed, keep, out):
    """The proteins of a packed marker genes file (its members */faa/<marker>.faa, read as they come) of the genomes
    keep {accession: order} written to out as >order|accession|marker -> how many."""
    n = 0
    with tarfile.open(packed, "r|gz") as tar:
        for member in tar:
            if not (member.isfile() and "/faa/" in member.name and member.name.endswith(".faa")):
                continue
            marker = os.path.basename(member.name)[:-4]
            take = False
            for raw in tar.extractfile(member):
                line = raw.decode()
                if line.startswith(">"):
                    acc = (line[1:].split() or [""])[0]
                    take = acc in keep
                    if take:
                        out.write(f">{keep[acc]}|{acc}|{marker}\n")
                        n += 1
                elif take:
                    out.write(line.rstrip().rstrip("*") + "\n")
    return n


def file_stamps(folder, names):
    return [dict(file=n, bytes=os.path.getsize(os.path.join(folder, n)), mtime=int(os.path.getmtime(
        os.path.join(folder, n)))) for n in names]


def reference(src_dir, diamond, threads=1, log=print):
    """The DIAMOND database of the marker proteins (module docstring) in SOURCES/prokaryote_screen/, made where there
    is none of these files, RANK and REFERENCE_VERSION -> its state (markers.json: the files, the genomes and proteins,
    its key, the orders of PLASTID_CLASS), or None where GTDB's files are not there (has_sources) or makedb failed
    (said). One made before 2026-12-23 has no plastid_orders: made again (minutes), its key and so the kept hits the
    same."""
    folder = prokaryote_screen.folder_of(src_dir)
    if not has_sources(src_dir):
        return None
    want = dict(version=REFERENCE_VERSION, rank=RANK, release=RELEASE.name,
                files=file_stamps(folder, reference_files()))
    path, state_path = os.path.join(folder, REFERENCE), os.path.join(folder, REFERENCE_STATE)
    try:
        with open(state_path) as fh:
            state = json.load(fh)
        if {k: state.get(k) for k in want} == json.loads(json.dumps(want)) and "plastid_orders" in state \
                and os.path.isfile(path):
            return state
    except (OSError, ValueError):
        pass
    lineages = {acc: tax for acc, tax, _cat in prokaryote_screen.read_metadata(
        [os.path.join(folder, n) for n in RELEASE.metadata], representatives=True).values() if tax not in ("", "-")}
    keep = representatives(lineages)
    log(f"prokaryote markers: the reference of GTDB {RELEASE.name}'s marker proteins, {len(keep):,} genomes of "
        f"{len(lineages):,} (one a genus), into {path}")
    faa = os.path.join(folder, f".markers.{os.getpid()}.faa")
    try:
        with open(faa, "w") as out:
            proteins = sum(marker_proteins(os.path.join(folder, n), keep, out) for n, _u in source_files())
        part = os.path.join(folder, f".markers.{os.getpid()}")
        run = subprocess.run([diamond, "makedb", "--in", faa, "-d", part, "-p", str(max(1, threads)), "--quiet"],
                             capture_output=True, text=True, check=False)
        if run.returncode:
            log(f"WARNING: prokaryote markers: {diamond} makedb failed: {run.stderr.strip()[-300:]}: no marker screen")
            return None
        os.replace(part + ".dmnd", path)
    finally:
        with contextlib.suppress(FileNotFoundError):
            os.remove(faa)
    state = dict(want, genomes=len(keep), proteins=proteins, orders=len(set(keep.values())), plastid_orders=sorted(
        {order for acc, order in keep.items() if PLASTID_CLASS in lineages[acc].split(";")}))
    state["key"] = hashlib.md5(json.dumps(want, sort_keys=True).encode()).hexdigest()
    with open(util.part_of(state_path), "w", newline="\n") as fh:
        json.dump(state, fh, indent=1)
    os.replace(util.part_of(state_path), state_path)
    log(f"prokaryote markers: {proteins:,} proteins of {len(keep):,} genomes in {state['orders']:,} orders")
    return state


# --- the query, the search ------------------------------------------------------------------------------------------

def query(path, out, prefix):
    """A genome's contigs of MIN_CONTIG to under MAX_CONTIG bases, its organelle molecules left out (their FASTA
    titles: rrna.organelle_of), written to out named <prefix>|<contig> (its name's first word) -> {contig: bases}. A
    contig is held until it passes MAX_CONTIG, then dropped."""
    lengths = {}
    name, parts, n, skip = None, [], 0, True

    def close():
        if name is not None and not skip and MIN_CONTIG <= n < MAX_CONTIG:
            out.write(f">{prefix}|{name}\n")
            out.writelines(p + "\n" for p in parts)
            lengths[name] = n
    with util.open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                close()
                name, parts, n = (line[1:].split() or [""])[0], [], 0
                skip = rrna.organelle_of(line) is not None
            elif not skip:
                s = line.strip()
                n += len(s)
                if n >= MAX_CONTIG:
                    skip, parts = True, []
                else:
                    parts.append(s)
    close()
    return lengths


def block_size(memory=None):
    """DIAMOND's --block-size by the memory there (util.memory_budget, or `memory` bytes): about 6 GB a unit of it, half
    the memory, 0.25 to 4."""
    memory = memory or util.memory_budget()[0] or 12e9
    return max(0.25, min(4.0, round(memory / 6e9 / 2 * 4) / 4))


def search(genomes, database, diamond, threads=1, block=None, tmp=None):
    """Genomes [(accession, FASTA)] searched by one DIAMOND run -> {accession: (hits [(contig, bases, aligned, protein
    length, order, marker, identity)], contigs searched, bases searched)}. Raises OSError where DIAMOND fails."""
    block = block or block_size()
    with tempfile.TemporaryDirectory(dir=tmp, prefix="markers.") as folder:
        q, table = os.path.join(folder, "query.fna"), os.path.join(folder, "hits.tsv")
        lengths = []
        with open(q, "w") as out:
            for i, (_acc, path) in enumerate(genomes):
                lengths.append(query(path, out, i))
        found = {acc: ([], len(lengths[i]), sum(lengths[i].values())) for i, (acc, _p) in enumerate(genomes)}
        if not any(lengths):
            return found
        run = subprocess.run([diamond, "blastx", "-q", q, "-d", database, "-o", table, *SEARCH, "-b", f"{block:g}",
                              "-p", str(max(1, threads)), "--tmpdir", folder, "--quiet", "--outfmt", "6", *OUTFMT],
                             capture_output=True, text=True, check=False)
        if run.returncode:
            raise OSError(f"{diamond} blastx failed (exit {run.returncode}): {run.stderr.strip()[-500:]}")
        with open(table) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < len(OUTFMT):
                    continue
                i, _bar, contig = f[0].partition("|")
                order, _b, rest = f[1].partition("|")
                marker = rest.rpartition("|")[2]
                acc = genomes[int(i)][0]
                found[acc][0].append((contig, lengths[int(i)][contig], int(f[3]), int(f[4]), order, marker,
                                      float(f[2])))
    return found


# --- each genome's hits, kept ---------------------------------------------------------------------------------------

def cache_path(work, accession):
    """A genome's kept hits: WORK/prokaryote_markers/<accession>.tsv."""
    from .genomes import safe  # noqa: PLC0415
    return os.path.join(work, WORK_FOLDER, safe(accession) + ".tsv")


def cache_key(state, size):
    """What a genome's hits are kept by -> an MD5 of the reference's key, the search's settings and the query's rules,
    the genome file's size in bytes (another assembly has another size) and the step's MAJOR (versions.py's
    prokaryote_markers)."""
    return hashlib.md5(json.dumps([state["key"], SEARCH, OUTFMT, MIN_CONTIG, MAX_CONTIG, size,
                                   versions.major("prokaryote_markers")]).encode()).hexdigest()


def read_cache(path, key):
    """A genome's kept hits where made under key -> (hits as search gives them, contigs, bases), else None."""
    try:
        with open(path) as fh:
            if fh.readline().rstrip("\n").split("\t") != [KEY, key]:
                return None
            q = fh.readline().rstrip("\n").split("\t")
            head = fh.readline().rstrip("\n").split("\t")
            if q[0] != QUERY or tuple(head) != HIT_COLUMNS:
                return None
            hits = []
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) == len(HIT_COLUMNS):
                    hits.append((f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], float(f[6])))
            return hits, int(q[1]), int(q[2])
    except (OSError, ValueError, IndexError):
        return None


def write_cache(path, key, got):
    """A genome's hits (search's (hits, contigs, bases)) kept under key, written beside and renamed whole."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    part = f"{path}.{os.getpid()}.partial"
    hits, contigs, bases = got
    with open(part, "w", newline="\n") as fh:
        fh.write(f"{KEY}\t{key}\n{QUERY}\t{contigs}\t{bases}\n" + "\t".join(HIT_COLUMNS) + "\n")
        fh.writelines("\t".join(map(str, h)) + "\n" for h in hits)
    os.replace(part, path)


# --- the rule -------------------------------------------------------------------------------------------------------

def rule(hits, exempt=(), own=(), plastid_orders=()):
    """A genome's hits [(contig, bases, aligned, protein length, order, ...)] -> {contig: (order, hits, whole hits of
    the order, pass)} of the contigs the rule takes (module docstring). exempt: contigs left out (organelles the
    organelle pass found), their hits counted nowhere; own: the eukaryote's own (a copy with introns on them), taken
    as the others but opening no pass 2; plastid_orders: the reference's (its state), which open none either."""
    exempt = set(exempt)
    by_contig, bases = collections.defaultdict(list), {}
    for h in hits:
        contig, n, aligned, protein, order = h[:5]
        if contig in exempt or int(aligned) < LENGTH:
            continue
        by_contig[contig].append((int(aligned) >= WHOLE * int(protein), order))
        bases[contig] = int(n)
    out, found_on = {}, collections.Counter()
    for contig, found in sorted(by_contig.items()):
        whole = collections.Counter(o for w, o in found if w)
        if not whole:
            continue
        order = max(sorted(whole), key=whole.get)
        n = whole[order]
        if n >= LEAST and 2 * n >= sum(whole.values()) and n * PER >= DENSITY * bases[contig]:
            out[contig] = (order, len(found), n, 1)
            found_on[order] += contig not in own
    resident = {o for o, c in found_on.items() if c >= RESIDENT and o not in plastid_orders}
    for contig, found in sorted(by_contig.items()):
        whole = [o for w, o in found if w]
        if contig not in out and len(set(whole)) == 1 and whole[0] in resident and 2 * len(whole) >= len(found):
            out[contig] = (whole[0], len(found), len(whole), 2)
    return out


def organelle_contigs(work, accession):
    """The contigs of a genome the organelle pass found an organelle's genes on (WORK/organelle/assembly/
    <accession>.tsv's seqids: titled molecules and candidate contigs alike) -> a set; empty where it searched none."""
    from .organelle import assembly_file, assembly_rows  # noqa: PLC0415
    path = assembly_file(os.path.join(work, "organelle"), accession)
    try:
        return {r["seqid"] for r in assembly_rows(path) if r.get("seqid")}
    except OSError:
        return set()


# --- every genome ---------------------------------------------------------------------------------------------------

def batches(todo, sizes, most=BATCH_BASES):
    """Genomes [(accession, FASTA)] and their files' sizes -> batches of them of about `most` query bases each (a
    gzipped file's size times GZ_RATIO), the largest genomes first, one larger alone."""
    out, cur, at = [], [], 0.0
    weighed = [(item, size * (GZ_RATIO if item[1].endswith(".gz") else 1)) for item, size in zip(todo, sizes)]
    for item, bases in sorted(weighed, key=lambda t: -t[1]):
        if cur and at + bases > most:
            out.append(cur)
            cur, at = [], 0.0
        cur.append(item)
        at += bases
    if cur:
        out.append(cur)
    return out


ELSEWHERE = prokaryote_screen.ELSEWHERE  # a batch another node holds the claim of, or searched


def batch_claim(work, name):
    """A batch's claim while it is searched (genomes.claim_file's): WORK/prokaryote_markers/.<name>.claim."""
    return os.path.join(work, WORK_FOLDER, f".{name}.claim")


def task_threads():
    """The cores this process may use (its affinity: a SLURM job's allocation), DIAMOND's threads in a batch's task."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:  # not Linux
        return os.cpu_count() or 1


def search_batch(item):
    """A task of the marker screen, in screen_all's pool and the helper nodes' (a pass shared with them, a task at a
    time: qc.write_pass' at_once): (WORK, the reference's path, DIAMOND, its threads or None: the cores this process
    may use, the batch's name, [(accession, FASTA, key)]) -> (name, "searched", None) once its genomes' hits are kept
    (write_cache); (name, ELSEWHERE, None) where another node holds the batch's claim or has kept them meanwhile;
    (name, None, why) where the search failed. DIAMOND's block by the memory of this node (block_size), its files in
    this node's temporary folder."""
    from .genomes import claimed_file  # noqa: PLC0415
    work, database, diamond, threads, name, part = item
    try:
        def left():
            return [(a, p, k) for a, p, k in part if read_cache(cache_path(work, a), k) is None]
        if not left():
            return name, ELSEWHERE, None
        with claimed_file(batch_claim(work, name)) as held:
            todo = left() if held else []
            if not todo:
                return name, ELSEWHERE, None
            got = search([(a, p) for a, p, _k in todo], database, diamond, threads or task_threads())
            for acc, _p, key in todo:
                write_cache(cache_path(work, acc), key, got[acc])
            return name, "searched", None
    except (OSError, ValueError, KeyError, IndexError) as e:
        return name, None, f"{type(e).__name__}: {e}"


def screen_all(work, genomes, src_dir, threads=1, log=print, diamond=None, share=None):
    """The contigs of genomes [(accession, FASTA)] (protal's sketch genomes) searched against the reference
    (reference(), made where it is not), BATCH_BASES of genomes a DIAMOND run (search_batch) on `threads` threads, the
    largest first, each genome's hits kept in WORK/prokaryote_markers/ and taken again, not searched, while its key is
    the same. share (eukore_build.shared_pass'): the batches shared with the helper nodes, a batch at a time on each on
    all its cores (qc.write_pass' at_once), a batch at a time here, each searched under its claim, those another node
    holds awaited -> ({accession: (hits,
    contigs, bases)}, the reference's state), or (None, why) where no screen is made (no DIAMOND, no GTDB marker
    files). A batch whose search fails is said, its genomes left out (searched again by the next run)."""
    diamond = diamond or shutil.which("diamond")
    if not diamond:
        return None, "no DIAMOND (envs/eukore.yaml's diamond)"
    state = reference(src_dir, diamond, threads, log)
    if state is None:
        return None, (f"no GTDB marker genes in {prokaryote_screen.folder_of(src_dir)} (--stage fetch fetches them)"
                      if not has_sources(src_dir) else "the reference not made")
    database = os.path.abspath(os.path.join(prokaryote_screen.folder_of(src_dir), REFERENCE))
    work = os.path.abspath(work)  # as a helper node finds it

    def kept_of(item):  # a genome's file size and its hits kept under its key (None where none), or the error
        acc, path = item
        try:
            size = os.path.getsize(path)
        except OSError as e:
            return acc, path, None, None, e
        kept = cache_path(work, acc)
        return acc, path, size, read_cache(kept, cache_key(state, size)) if util.exists(kept) else None, None
    out, todo, sizes = {}, [], {}
    with util.listed(os.path.join(work, WORK_FOLDER)):  # one listing, not a look a genome (cluster storage)
        for acc, path, size, got, err in util.threaded(kept_of, genomes):
            if err is not None:
                log(f"WARNING: prokaryote markers: {acc}: {path} not read ({err}): not screened")
            elif got is None:
                todo.append((acc, os.path.abspath(path)))
                sizes[acc] = size
            else:
                out[acc] = got
    keys = {acc: cache_key(state, sizes[acc]) for acc, _p in todo}
    parts = batches(todo, [sizes[a] for a, _p in todo])
    log(f"prokaryote markers: {len(genomes):,} genomes' contigs of {MIN_CONTIG:,} b to {MAX_CONTIG / 1e6:g} Mb against "
        f"GTDB {RELEASE.name}'s marker proteins ({state.get('genomes', 0):,} genomes, one a genus): {len(out):,} kept, "
        f"{len(todo):,} to search ({sum(sizes.values()) / 1e9:,.1f} GB of files) in {len(parts):,} DIAMOND runs"
        + f" on {threads} threads" + (", shared with the helper nodes" if share else ""))
    if not parts:
        return out, state
    items = [(work, database, diamond, threads, f"{i:05d}.{part[0][0]}", [(a, p, keys[a]) for a, p in part])
             for i, part in enumerate(parts)]
    weight = {it[4]: sum(sizes[a] for a, _p, _k in it[5]) for it in items}
    progress = util.Progress("DIAMOND runs of the marker screen", [weight[it[4]] for it in items], log, 600, "GB", 1e9)
    by_name, failed = {it[4]: it for it in items}, []

    def kept(item):  # a batch's genomes' hits, each kept under its key
        return {a: got for a, _p, k in item[5] for got in [read_cache(cache_path(work, a), k)] if got is not None}
    # shared: this node's own share a batch at a time in a pool of one on `threads` threads, a helper's on all its cores
    # (threads None; at_once 1), those other nodes hold awaited (qc.shared_results: a dead node's claim taken over);
    # else one after another here
    end = share(f"{__name__}:search_batch", (), [it[:3] + (None,) + it[4:] for it in items], at_once=1) \
        if share else None
    try:
        with util.process_pool(1) if end else contextlib.nullcontext() as pool:
            results = qc.shared_results(pool, search_batch, items, lambda t: t[4],
                                        lambda t: len(kept(t)) == len(t[5]), progress=progress) \
                if pool else map(search_batch, items)
            for name, got, why in results:
                item = by_name[name]
                found = kept(item) if why is None else {}
                if why is None and len(found) < len(item[5]):
                    why = "held by another node, not searched here" if got == ELSEWHERE else "its hits not kept"
                if why:
                    failed += [a for a, _p, _k in item[5] if a not in found]
                    log(f"WARNING: prokaryote markers: batch {name} ({len(item[5]):,} genomes): {why}")
                out.update(found)
                progress.step(weight[name], failed=bool(why))
    finally:
        if end:
            end()
    if failed:
        log(f"WARNING: prokaryote markers: {len(failed):,} genomes not searched (e.g. {failed[:3]}): their contigs "
            "judged by the k-mer rule alone, searched by the next run")
    return out, state


# --- the package's table --------------------------------------------------------------------------------------------

def merge(contig_rows, found, spliced_of=lambda acc: (), exempt_of=lambda acc: (), genomes=(), state=None):
    """The k-mer rule's rows (prokaryote_screen.screen_all_contigs', or None where it did not run) and the marker
    screen's {accession: (hits, ...)} (screen_all's, or None) -> the package table's rows (TABLE_COLUMNS, as text), in
    the genomes' order (genomes: [accession], else the rows' and found's): each k-mer row with the marker rule's
    columns, and a row of each contig the marker rule takes that the k-mer rule lists not. A contig is flagged where
    either rule flags it, unless it holds a copy with introns (spliced_of(accession): its contigs, as the k-mer rule
    keeps them); since 2026-12-23 such a contig that a GTDB isolate holds (prokaryote_screen.isolate_held) is judged as
    any other, as its copies are, whose windows the screen calls contaminants. exempt_of(accession): the contigs the
    marker rule leaves out (organelle_contigs); state: the marker reference's (screen_all's: its plastid_orders)."""
    by_genome = collections.defaultdict(list)
    for r in contig_rows or ():
        by_genome[r["accession"]].append(dict(r))
    order = list(dict.fromkeys([*genomes, *by_genome, *(found or {})]))
    out = []
    plastid = (state or {}).get("plastid_orders", ())
    for acc in order:
        rows = by_genome.get(acc, [])
        isolates = {r["contig"] for r in rows if prokaryote_screen.isolate_held(r)}
        taken = rule(found[acc][0], plastid_orders=plastid) if found and acc in found else {}
        own = set()
        if taken:  # the exempt and spliced read only then (a file a genome): neither adds to what the rule takes
            own = set(spliced_of(acc)) - isolates
            taken = rule(found[acc][0], exempt_of(acc), own, plastid)
        lengths = {h[0]: h[1] for h in found[acc][0]} if found and acc in found else {}
        listed = {r["contig"] for r in rows}
        for contig in sorted(set(taken) - listed):  # a contig the k-mer rule lists not: none of its hashes in GTDB
            rows.append(dict(accession=acc, contig=contig, length=lengths[contig],
                             hashes="-", prokaryote_hashes=0 if contig_rows is not None else "-",
                             top_hashes=0 if contig_rows is not None else "-",
                             share="0.0" if contig_rows is not None else "-",
                             ani_estimate="0.0" if contig_rows is not None else "-", gtdb_accession="-",
                             gtdb_taxonomy="-", gtdb_category="-", release="-", flagged="f",
                             spliced="t" if contig in own else "f"))
        for r in rows:
            by = [RULE_KMERS] if r.get("flagged") == "t" or r["contig"] in isolates else []
            got = taken.get(r["contig"])
            if got and (r.get("spliced") != "t" or r["contig"] in isolates):
                by.append(RULE_MARKERS)
            r["flagged"] = "t" if by else "f"
            r["rule"] = ",".join(by) or "-"
            r["marker_order"], r["marker_hits"], r["marker_whole"], r["marker_pass"] = got or ("-", "-", "-", "-")
            out.append({c: str(r.get(c, "-")) for c in TABLE_COLUMNS})
    return out


def screened(genomes, kmers, found, state, rows):
    """Each sketch genome screened (genomes: [accession]), a row of SCREENED_COLUMNS (as text): whether the k-mer rule
    screened it (kmers: it ran; a genome it could not read is said in the log), the marker rule's version where the
    marker screen searched it (found's, else -) and its reference's release, the contigs and bases searched, the
    contigs each rule flags (rows: merge's)."""
    flags = collections.defaultdict(collections.Counter)
    for r in rows:
        for by in r["rule"].split(","):
            flags[r["accession"]][by] += by != "-"
    out = []
    for acc in dict.fromkeys(genomes):
        got = (found or {}).get(acc)
        out.append(dict(accession=acc, kmer_screen="t" if kmers else "f",
                        marker_screen=str(RULE_VERSION) if got else "-",
                        marker_release=(state or {}).get("release", "-") if got else "-",
                        contigs_searched=str(got[1]) if got else "-", bases_searched=str(got[2]) if got else "-",
                        flagged_kmers=str(flags[acc][RULE_KMERS]) if kmers else "-",
                        flagged_markers=str(flags[acc][RULE_MARKERS]) if got else "-"))
    return out


def summary(rows, found, state):
    """The manifest's counts of the marker screen: genomes and bases searched, the contigs it flags (those the k-mer
    rule flags too), their bases and genomes, the orders most often taken, the contigs a copy with introns keeps."""
    marker = [r for r in rows if RULE_MARKERS in r["rule"].split(",")]
    kept = [r for r in rows if r["marker_pass"] != "-" and r["flagged"] != "t"]
    return dict(reference=dict(release=state.get("release"), genomes=state.get("genomes"),
                               proteins=state.get("proteins"), orders=state.get("orders")),
                genomes_searched=len(found), contigs_searched=sum(g[1] for g in found.values()),
                bases_searched=sum(g[2] for g in found.values()), contigs=len(marker),
                also_kmers=sum(RULE_KMERS in r["rule"] for r in marker),
                bases=sum(int(r["length"]) for r in marker), genomes=len({r["accession"] for r in marker}),
                by_pass=dict(collections.Counter(r["marker_pass"] for r in marker)),
                orders=dict(collections.Counter(r["marker_order"] for r in marker).most_common(20)),
                spliced_kept=len(kept), table=SCREENED_TABLE,
                rules=dict(version=RULE_VERSION, length=LENGTH, whole=WHOLE, least=LEAST, density=DENSITY, per=PER,
                           resident=RESIDENT, min_contig=MIN_CONTIG, max_contig=MAX_CONTIG, search=" ".join(SEARCH)))
