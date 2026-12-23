"""The copies' prokaryote screen (since 2026-11-28, format 8): each BUSCO and marker copy's window (its contig 50 kb
either side of it, loci.WINDOW: the genome run's windows.fna.gz in WORK/done, kept after the prune) against GTDB's
species representatives, by their sourmash sketches.

Why: protal's training run on simulated metagenomes (r226 v44, 2026-11-28) found bacterial reads aligning at 99-100%
identity to eukaryote-only BUSCO copies: in contaminated assemblies the copy called was a bacterium's homologue on a
contaminant contig (Calolydella timjamesi's 437331at2759 and 15808at2759, Brucella's; Noctuana haematospila's, a
Wolbachia's; Cassidulina limbata's transcriptome, a Ralstonia's; ...). One such read made protal call the eukaryote:
16-19% of its eukaryote false positives. The checks across species (qc.check) cannot catch them, as no prokaryote holds
a copy of these loci in the package; tiara and FCS-GX, the screens of the windows, did not run on the cluster (tiara's
environment, FCS-GX's ~470 GB database).

What is compared: GTDB's species representatives' FracMinHash sketches as sourmash publishes them (SKETCHES: GTDB
r226, 143,384 genomes, DNA, k 31, scaled 1,000), and the same sketch of each copy's window, made by sourmash's own hash
(sourmash.MinHash: murmur3 of the canonical k-mer, seed 42), left flank, copy and right flank each on its own. A
window's hashes found in a GTDB genome's sketch are k-mers of 31 bases the two share: two genomes at ANI a share a**31
of their k-mers (95%: 0.20, 99%: 0.73), a eukaryote's DNA and a bacterium's none by chance (a hash of the window is one
of GTDB's 4.7e8 with a chance of 3e-8). A prokaryote homologue of a BUSCO gene (50-70% identical, the decision of
2026-11-05: such copies stay) shares no k-mer of 31 with it. Low-complexity k-mers are no evidence: a run of one to
six bases repeated (LOW_PERIODS) is left out of the index, and a window's k-mer of fewer than LOW_TRIPLETS distinct
triplets ("CAAA..A", an imperfect microsatellite) does not count where its hash is found; nor does a hash that GTDB's
genomes of more than COMMON_PHYLA phyla hold (conserved rRNA and tRNA k-mers).

A copy is flagged (busco/copies.tsv's `prokaryote`, confidence low with the flag `prokaryote`; the package's
prokaryote_screen.tsv) where one GTDB genome holds at least SHARE_MIN of its window's hashes and HASHES_MIN of them:
the window is that genome's DNA, or a genome of its species (ANI 95% or more: the share is ani**31 or more over a
whole window of it), at the share's ANI (ani_estimate: share**(1/31), a floor where the window is part eukaryote).
A window of WINDOW_FEW hashes or fewer (a contig or transcript of a few kb) is flagged on one shared hash where it is
half the window's. Reported beside it: the copy's own hashes and those the genome holds, the GTDB genome's taxonomy
and its NCBI category (a MAG, `derived from metagenome`, may itself hold a eukaryote's contig: then the copy, with
introns, is the eukaryote's own and the MAG the contaminated one; `exons` says how many the copy has).

The index (index(), in SOURCES/prokaryote_screen/): the sketches' hashes sorted (hashes.npy, uint64) and each one's
GTDB genome (genome.npy, uint32), the genomes (genomes.tsv: accession, name, GTDB taxonomy, NCBI category, release) and
state.json (the files it was made of, k, max_hash, the hashes and genomes, the common hashes dropped). Made once from
the downloaded files (fetch()), read memory-mapped by every process that screens.

Several GTDB releases at once (since 2026-12-09; RELEASES: r226 and r232). Why: protal called ~10 eukaryotes a sample
at ~1e-5 (sponges, brown algae, fish, plants) on simulated samples of GTDB r232's bacteria absent from r226: their
relatives' contigs in those eukaryotes' assemblies passed a screen against r226 alone. Every release whose sketches are
in SOURCES is indexed; a genome in several (one accession_key) once, from the newest release's sketch, its taxonomy and
category from the newest metadata that lists it. sourmash publishes no sketches of r232: its hashes are read from
YACHT's index of sourmash sketches of r232's representatives (read_yacht; the same k, scale and seed). A release whose
sketches are not served is said and left out; tools/gtdb_sketches.sh makes them from GTDB's genomes.

The whole contigs of protal's sketch genomes (screen_contigs, since 2026-12-09): protal's sketch (protal_sketch.py)
samples every window of each species' genome off its copies, so a bacterium's contig in a eukaryote's assembly that
protal's own prokaryotes lack (one of r232's) reached protal under the eukaryote's name. Each contig is hashed and
judged as a copy's window is (judge, low_complexity); a contig holding a copy with introns is the eukaryote's own,
not flagged unless the GTDB genome is an isolate's (isolate_held). The flagged contigs' whole spans are left out of the
sketch (protal_sketch.positions); each genome's screen is kept in WORK/prokaryote_contigs/ under the index' key, the
package lists them (CONTIG_TABLE).
"""

import collections
import contextlib
import gzip
import hashlib
import json
import os
import zipfile
import zlib

import numpy as np

from . import qc, store, util, versions

FOLDER = "prokaryote_screen"           # in SOURCES
# a GTDB release: its name, its species representatives' sketches (the file, sourmash's URL of it), GTDB's folder of
# it and its metadata files there (the genomes' GTDB taxonomy and NCBI category: a MAG or an isolate's)
Release = collections.namedtuple("Release", "name sketches sketches_url url metadata")
SOURMASH_DB = "https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db"  # sourmash's published databases
# YACHT's GTDB r232 database (Zenodo 23818260, 2026-10-30, CC BY-SA 4.0; 5.1 GB): its index holds the hashes of
# sourmash sketches of r232's 199,923 representatives (read_yacht)
YACHT_R232 = "gtdb-rs232-reps.k31_0.995_pretrained.zip"
YACHT_R232_URL = f"https://zenodo.org/api/records/23818260/files/{YACHT_R232}/content"
# the releases indexed together (since 2026-12-09), oldest first. sourmash publishes no r232 (its newest GTDB collection
# RS226, checked 2026-12-09): r232's hashes are YACHT's index of them; tools/gtdb_sketches.sh makes a release's
# sketches from GTDB's genomes where neither is there
RELEASES = (
    Release("226.0", "gtdb-rs226-reps.k31.sig.zip", f"{SOURMASH_DB}/gtdb-rs226/gtdb-rs226-reps.k31.sig.zip",
            "https://data.gtdb.ecogenomic.org/releases/release226/226.0",
            ("bac120_metadata_r226.tsv.gz", "ar53_metadata_r226.tsv.gz")),
    Release("232.0", YACHT_R232, YACHT_R232_URL, "https://data.gtdb.ecogenomic.org/releases/release232/232.0",
            ("bac120_metadata_r232.tsv.gz", "ar53_metadata_r232.tsv.gz")),
)
# r226's files by their names of before 2026-12-09 (the one release then; its users and tests import them)
SKETCHES, SKETCHES_URL, GTDB_RELEASE, GTDB_URL, METADATA = (RELEASES[0].sketches, RELEASES[0].sketches_url,
                                                            RELEASES[0].name, RELEASES[0].url, RELEASES[0].metadata)
GENOME_COLUMNS = ("index", "accession", "name", "gtdb_taxonomy", "gtdb_category", "release")  # genomes.tsv's, no head
K = 31
SHARE_MIN = 0.1        # of a window's hashes one GTDB genome holds: the window is that genome's (ANI 93% over a whole)
HASHES_MIN = 2         # and so many of them at least
WINDOW_FEW = 4         # a window of this many hashes or fewer (a few kb): one shared hash where it is half of them
FEW_SHARE = 0.5
LOW_PERIODS = 6        # a k-mer that is a run of 1 .. 6 bases repeated: low complexity, left out of the index
LOW_TRIPLETS = 12      # a window's k-mer of fewer distinct triplets: low complexity, no evidence (low_complexity)
COMMON_PHYLA = 3       # a hash held by GTDB genomes of more phyla than this: conserved (rRNA, tRNA), no evidence
VERSION = versions.major("prokaryote_screen_index")  # the index's layout (state.json); another is made again
BUCKETS = 16           # the hash space's ranges the index is sorted in, one at a time (its memory)
STATE = "state.json"
TABLE = "prokaryote_screen.tsv"        # in the package
COLUMNS = ("accession", "species_taxid", "set", "locus", "contig", "window", "window_hashes", "prokaryote_hashes",
           "top_hashes", "share", "ani_estimate", "copy_hashes", "copy_top_hashes", "exons", "gtdb_accession",
           "gtdb_taxonomy", "gtdb_category", "flagged", "kind", "eukaryote_hashes")
COPY_COLUMN = "prokaryote"             # busco/copies.tsv's: share:top/window hashes:GTDB accession:GTDB species, or -
FLAG = "prokaryote"                    # a contaminant copy's flag (confidence low)
MAG_FLAG = "prokaryote_mag"            # a eukaryote's gene a GTDB MAG holds: its flag (confidence medium)
# a flagged copy's kind: a contaminant's (its window a bacterium's DNA), or a eukaryote's gene that a GTDB genome not of
# an isolate holds (a copy with introns, the genome a MAG, a single cell's or an environmental sample's: binned with the
# eukaryote's contig; 2026-11-28, Nannochloris sp. RS's 30343at2759, 3 exons, in UBA4466's MAG)
CONTAMINANT, EUKARYOTE_IN_GTDB = "contaminant", "eukaryote_in_gtdb"


# --- the sources ----------------------------------------------------------------------------------------------------

def folder_of(src_dir):
    return os.path.join(src_dir, FOLDER)


def looks_right(path):
    """Whether a fetched file is what its name says: a .zip a zip, a .gz gzip's. A page a host serves in its place with
    status 200 is not (2026-12-09: farm.cse.ucdavis.edu, in maintenance, sent every file's request to a 43 KB page,
    which was saved as r232's sketches and stopped the index)."""
    if path.endswith(".zip"):
        return zipfile.is_zipfile(path)
    if path.endswith(".gz"):
        with open(path, "rb") as fh:
            return fh.read(2) == b"\x1f\x8b"
    return True


def is_sketches(path):
    """Whether a release's sketches are there: a zip file (looks_right), not a page saved in its place."""
    return os.path.isfile(path) and looks_right(path)


def fetch(src_dir, download, log=print):
    """Each release's sketches and metadata (RELEASES) into SOURCES/prokaryote_screen/ (each kept where there): r226's
    sourmash sketches ~3.7 GB, r232's YACHT index 5.1 GB (Zenodo), ~230 MB of metadata a release. A release's sketches
    not served (since 2026-12-09: a host may be down) are said and the other files fetched: tools/gtdb_sketches.sh
    makes them from GTDB's genomes. A metadata file not fetched raises OSError once every other file has been tried. A
    file that is not what its name says (looks_right: a host's page in its place), fetched now or before, is removed
    and counts as not fetched (since 2026-12-09)."""
    folder = folder_of(src_dir)
    os.makedirs(folder, exist_ok=True)
    failed = []
    for rel in RELEASES:
        for name, url in [(rel.sketches, rel.sketches_url)] + [(m, f"{rel.url}/{m}") for m in rel.metadata]:
            dest = os.path.join(folder, name)
            if os.path.isfile(dest):
                if looks_right(dest):
                    continue
                log(f"prokaryote screen: {dest} ({os.path.getsize(dest):,} bytes) is not a {name.rsplit('.', 1)[-1]} "
                    "file (a page served in its place): removed, fetched again")
                os.remove(dest)
            log(f"prokaryote screen: fetching {url}")
            try:
                download(url, dest)
                if not looks_right(dest):
                    size = os.path.getsize(dest)
                    os.remove(dest)
                    raise OSError(f"{size:,} bytes, not a {name.rsplit('.', 1)[-1]} file (a page served in its "
                                  "place, e.g. the host's maintenance page)")
            except OSError as e:
                if name != rel.sketches:
                    failed.append(f"{url}: {e}")
                    continue
                log(f"WARNING: prokaryote screen: GTDB {rel.name}'s sketches not fetched ({e}): its genomes are not "
                    f"screened until {dest} is there (tools/gtdb_sketches.sh makes it from GTDB's genomes)")
    if failed:
        raise OSError(f"GTDB's metadata not fetched: {'; '.join(failed)}")


def has_sources(src_dir):
    """Whether any release's sketches are in SOURCES (is_sketches; index() indexes those there)."""
    return any(is_sketches(os.path.join(folder_of(src_dir), rel.sketches)) for rel in RELEASES)


def sources_of(folder):
    """The files an index is made of (since 2026-12-09): each release's sketches (is_sketches) and metadata files
    there -> [dict(file, bytes, mtime, release)] (state.json's `source`; another list: the index made again)."""
    out = []
    for rel in RELEASES:
        for name in (rel.sketches, *rel.metadata):
            path = os.path.join(folder, name)
            if is_sketches(path) if name == rel.sketches else os.path.isfile(path):
                out.append(dict(file=name, bytes=os.path.getsize(path), mtime=int(os.path.getmtime(path)),
                                release=rel.name))
    return out


def read_signature(data):
    """A sourmash signature file's bytes (gzipped JSON or plain) -> (name, max_hash, hashes: uint64 array) of its
    DNA sketch of K, or None."""
    try:
        got = json.loads(gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data)
    except (OSError, EOFError, ValueError):
        return None
    for sig in got if isinstance(got, list) else [got]:
        for sketch in (sig.get("signatures") or ()) if isinstance(sig, dict) else ():
            if int(sketch.get("ksize") or 0) == K and str(sketch.get("molecule", "DNA")).upper() == "DNA" \
                    and int(sketch.get("max_hash") or 0) > 0:
                return (sig.get("name") or sig.get("filename") or "", int(sketch["max_hash"]),
                        np.asarray(sketch.get("mins") or [], dtype=np.uint64))
    return None


def _read_members(args):
    """A pool's task: (zip path, member names) -> [(name, max_hash, hashes)] of those members."""
    path, names = args
    out = []
    with zipfile.ZipFile(path) as z:
        for name in names:
            got = read_signature(z.read(name))
            if got is not None:
                out.append(got)
    return out


# --- YACHT's index (since 2026-12-09): the hashes of GTDB r232's representatives, which sourmash does not publish ----
# YACHT (KoslickiLab) builds its databases from sourmash sketches and ships its run index in their place
# (<prefix>_index.yidx, format 1: its repository's docs/yacht_index.md and rust/src/format.rs): every distinct hash of
# the sketches with the one genome (manifest row) holding it, or a set of genomes. Its GTDB r232 database (Zenodo
# 23818260) was sketched by sourmash's branchwater plugin (manysketch, k 31, scaled 1,000, seed 42), each genome named
# "<accession> <organism>": the hashes of sourmash's own sketches, which read_yacht gives back genome by genome.
YACHT_MAGIC, YACHT_HEADER, YACHT_VERSION = b"YACHTIDX", 256, 1
YACHT_SEED = 42                        # sourmash's default seed: the hashes of read_signature's sketches and sketch()'s
YACHT_FLAGS = dict(key64=1, dir64=2, mixed_seed=4)
YACHT_COUNTS = ("ksize", "scaled", "n_rows", "n_keys", "n_sets", "n_members", "bucket_bits", "key_shift")
YACHT_OFFSETS = ("sizes", "unique", "name_offsets", "name_bytes", "name_bytes_len", "dir", "entries", "set_offsets",
                 "set_members", "set_weights", "file_len", "seed")
YACHT_CHUNK = 1 << 24                  # the index' entries turned into genomes' hashes at once (~1 GB of arrays)


def max_hash_of(scaled):
    """sourmash's max_hash of a scale (its _get_max_hash_for_scaled: the largest hash over `scaled`)."""
    return min(int(round((2 ** 64 - 1) / scaled, 0)), 2 ** 64 - 1)


def yacht_member(path):
    """A zip's YACHT index member (its ZipInfo), or None (a zip of sourmash signatures)."""
    with zipfile.ZipFile(path) as z:
        return next((i for i in z.infolist() if i.filename.endswith(".yidx")), None)


def yacht_header(path):
    """A zip's YACHT index -> (its header: a dict of YACHT_COUNTS, YACHT_OFFSETS, version and flags; where its bytes
    start in the zip). Raises ValueError where it is no index of sourmash's hashes of DNA k-mers of K (another k or
    seed, another format), cut short, or compressed in the zip (it is read in place, memory-mapped; YACHT's are
    stored)."""
    import struct  # noqa: PLC0415
    info = yacht_member(path)
    if info is None:
        raise ValueError("no YACHT index (.yidx) in the zip")
    if info.compress_type != zipfile.ZIP_STORED:
        raise ValueError(f"{info.filename} is compressed in the zip (it is read in place: store it)")
    with open(path, "rb") as fh:
        fh.seek(info.header_offset)
        local = fh.read(30)
        start = info.header_offset + 30 + sum(struct.unpack_from("<HH", local, 26))
        fh.seek(start)
        data = fh.read(YACHT_HEADER)
    if len(data) < YACHT_HEADER or data[:8] != YACHT_MAGIC:
        raise ValueError(f"{info.filename} is no YACHT index")
    head = dict(zip(("version", "flags"), struct.unpack_from("<II", data, 8)))
    head.update(zip(YACHT_COUNTS, struct.unpack_from("<8Q", data, 16)))
    head.update(zip(YACHT_OFFSETS, struct.unpack_from("<12Q", data, 112)))
    if head["version"] != YACHT_VERSION:
        raise ValueError(f"{info.filename}: YACHT index format {head['version']}, {YACHT_VERSION} read here")
    if head["flags"] & YACHT_FLAGS["mixed_seed"] or head["seed"] != YACHT_SEED or head["ksize"] != K:
        raise ValueError(f"{info.filename}: k {head['ksize']}, seed {head['seed']} (flags {head['flags']}): not "
                         f"sourmash's hashes of k {K}, seed {YACHT_SEED}")
    if head["file_len"] != info.file_size:
        raise ValueError(f"{info.filename}: {info.file_size:,} bytes, {head['file_len']:,} in its header")
    return head, start


def read_yacht(path):
    """A zip's YACHT index (yacht_header) -> (name, max_hash, hashes: a sorted uint64 array) of each genome (manifest
    row), as read_signature gives a sketch's. One pass over the index' entries (YACHT_CHUNK at a time, in the order of
    their hashes), each entry's hash given to its genome, or to each genome of its shared set, after the hashes before
    it: every genome's hashes in one array, each genome's sorted. The index read memory-mapped from the zip; GTDB
    r232's: 199,923 genomes, 648 M hashes of genomes, the array 5.2 GB. Raises ValueError where a genome has other than
    its count (SIZES) of hashes: a damaged index."""
    head, start = yacht_header(path)
    n_rows, n_keys = head["n_rows"], head["n_keys"]

    def section(name, dtype, count):
        if not count:
            return np.zeros(0, dtype=dtype)
        return np.memmap(path, dtype=dtype, mode="r", offset=start + head[name], shape=(count,))
    sizes = section("sizes", "<u4", n_rows)
    name_at = np.asarray(section("name_offsets", "<u8", n_rows + 1), dtype=np.int64)
    names = bytes(section("name_bytes", "u1", head["name_bytes_len"]))
    folders = section("dir", "<u8" if head["flags"] & YACHT_FLAGS["dir64"] else "<u4", (1 << head["bucket_bits"]) + 1)
    entry = (np.dtype([("key", "<u8"), ("val", "<u4"), ("pad", "<u4")]) if head["flags"] & YACHT_FLAGS["key64"]
             else np.dtype([("key", "<u4"), ("val", "<u4")]))
    entries = section("entries", entry, n_keys)
    set_at = section("set_offsets", "<u8", head["n_sets"] + 1)
    members = section("set_members", "<u4", head["n_members"])
    at = np.zeros(n_rows + 1, dtype=np.int64)
    np.cumsum(sizes, out=at[1:])
    out = np.empty(int(at[-1]), dtype=np.uint64)  # every genome's hashes, genome after genome
    cursor = at[:-1].copy()  # where each genome's next hash goes
    shift = np.uint64(head["key_shift"])
    for a in range(0, n_keys, YACHT_CHUNK):
        b = min(a + YACHT_CHUNK, n_keys)
        chunk = np.asarray(entries[a:b])
        # an entry's hash: its bucket (the directory's range holding it) above the key's bits
        lo = int(np.searchsorted(folders, a, side="right")) - 1
        hi = int(np.searchsorted(folders, b - 1, side="right")) - 1
        edges = np.clip(np.asarray(folders[lo:hi + 2], dtype=np.int64), a, b)
        hashes = (np.repeat(np.arange(lo, hi + 1, dtype=np.uint64), np.diff(edges)) << shift) \
            | chunk["key"].astype(np.uint64)
        val = chunk["val"].astype(np.int64)
        alone = val < n_rows
        rows, held = [val[alone]], [hashes[alone]]
        if not alone.all():  # a shared set's genomes: SET_MEMBERS[SET_OFFSETS[s]:SET_OFFSETS[s + 1]]
            first = np.asarray(set_at[val[~alone] - n_rows], dtype=np.int64)
            lens = np.asarray(set_at[val[~alone] - n_rows + 1], dtype=np.int64) - first
            rows.append(np.asarray(members[np.repeat(first - np.cumsum(lens) + lens, lens)
                                           + np.arange(int(lens.sum()))], dtype=np.int64))
            held.append(np.repeat(hashes[~alone], lens))
        rows, held = np.concatenate(rows), np.concatenate(held)
        order = np.lexsort((held, rows))  # by genome, then hash
        rows, held = rows[order], held[order]
        starts = np.flatnonzero(np.r_[True, rows[1:] != rows[:-1]])
        counts = np.diff(np.r_[starts, len(rows)])
        out[cursor[rows] + np.arange(len(rows)) - np.repeat(starts, counts)] = held
        cursor[rows[starts]] += counts
    if not np.array_equal(cursor, at[1:]):
        raise ValueError(f"{path}: YACHT index' genomes not holding their counts of hashes (a damaged index)")
    max_hash = max_hash_of(head["scaled"])
    for i in range(n_rows):
        yield names[name_at[i]:name_at[i + 1]].decode(), max_hash, out[at[i]:at[i + 1]]


def release_sketches(path, threads=1):
    """A release's sketches file -> (name, max_hash, hashes) of each genome: YACHT's index (read_yacht, here) or
    sourmash's signatures (read by `threads` processes, 500 a task)."""
    if yacht_member(path) is not None:
        yield from read_yacht(path)
        return
    with zipfile.ZipFile(path) as z:
        names = sorted(n for n in z.namelist() if n.endswith((".sig", ".sig.gz")))
    for got in util.ordered(_read_members, [(path, names[i:i + 500]) for i in range(0, len(names), 500)],
                            max(1, threads)):
        yield from got


def unreadable(path):
    """Why a release's sketches file there cannot be indexed (not a zip: a page served in its place; a YACHT index
    yacht_header refuses), or None."""
    if not is_sketches(path):
        return "is not a zip (a page served in its place)"
    try:
        if yacht_member(path) is not None:
            yacht_header(path)
    except (ValueError, OSError, zipfile.BadZipFile) as e:
        return f"cannot be read: {e}"
    return None


def accession_key(text):
    """An assembly accession's number, GCA/GCF and version left out (GTDB's RS_GCF_000006155.2 and a sketch's
    GCA_000006155.2 alike) -> e.g. 000006155, or None."""
    for word in str(text).replace("RS_", "").replace("GB_", "").split():
        if word[:4] in ("GCA_", "GCF_") and len(word) > 4:
            return word[4:].split(".")[0]
    return None


def read_metadata(paths, wanted=None, representatives=False):
    """GTDB's metadata files -> {accession key: (accession, taxonomy, NCBI category)}; wanted: the keys kept (a set;
    since 2026-12-09: the indexed genomes', not every genome's of two releases), None for all; representatives (since
    2026-12-20, the marker screen's reference): the species representatives' alone (gtdb_representative t; every
    genome where a file has no such column)."""
    out = {}
    for path in paths:
        if not os.path.isfile(path):
            continue
        with util.open_text(path) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            col = {c: i for i, c in enumerate(head)}
            acc_i, tax_i = col.get("accession", 0), col.get("gtdb_taxonomy")
            cat_i = col.get("ncbi_genome_category")
            rep_i = col.get("gtdb_representative") if representatives else None
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if rep_i is not None and (f[rep_i] if rep_i < len(f) else "f") != "t":
                    continue
                key = accession_key(f[acc_i])
                if key and (wanted is None or key in wanted):
                    out[key] = (f[acc_i], f[tax_i] if tax_i is not None and tax_i < len(f) else "-",
                                f[cat_i] if cat_i is not None and cat_i < len(f) and f[cat_i] not in ("", "none")
                                else "isolate")
    return out


def low_complexity_hashes(max_hash, k=K):
    """The hashes (sourmash's, under max_hash) of every k-mer that is a run of one to LOW_PERIODS bases repeated."""
    import itertools  # noqa: PLC0415
    import sourmash  # noqa: PLC0415
    mh = sourmash.MinHash(n=0, ksize=k, max_hash=max_hash)
    out = set()
    for period in range(1, LOW_PERIODS + 1):
        for motif in itertools.product("ACGT", repeat=period):
            unit = "".join(motif)
            seq = (unit * (k // period + 2))[:k]
            out.update(h for h in mh.seq_to_hashes(seq) if h < max_hash)
    return np.array(sorted(out), dtype=np.uint64)


def genome_key(name):
    """A sketch's name -> the key a genome is indexed once by across releases: its accession_key, else its name."""
    return accession_key(name) or f"name {name}"


def index(src_dir, threads=1, log=print):
    """The screen's index in SOURCES/prokaryote_screen/ (module docstring), made where there is none of this VERSION
    and these files (sources_of) -> its state, or None where no release's sketches are there. Every release whose
    sketches are there indexed (since 2026-12-09), the newest first: a genome in an older one too (genome_key) is left
    out of that one, its taxonomy and category the newest metadata's that lists it. A release's sketches are sourmash's
    signatures or YACHT's index (release_sketches; r232's, since 2026-12-09). A sketches file that cannot be read
    (unreadable: a page saved in its place) is said and its release left out (since 2026-12-09; it stopped the index
    before)."""
    folder = folder_of(src_dir)
    present = []
    for rel in RELEASES:
        path = os.path.join(folder, rel.sketches)
        why = unreadable(path) if os.path.isfile(path) else None
        if why:
            log(f"WARNING: prokaryote screen: {path} ({os.path.getsize(path):,} bytes) {why}: GTDB {rel.name} left out "
                "of the index; remove it, and the fetch stage fetches it again")
        elif os.path.isfile(path):
            present.append(rel)
    if not present:
        return None
    source = sources_of(folder)
    state = read_state(folder)
    if state and state.get("version") == VERSION and state.get("source") == source \
            and all(os.path.isfile(os.path.join(folder, n)) for n in ("hashes.npy", "genome.npy", "genomes.tsv")):
        return state
    size = sum(s["bytes"] for s in source if s["file"] in {rel.sketches for rel in present})
    log(f"prokaryote screen: indexing GTDB {', '.join(rel.name for rel in present)}'s sketches in {folder} "
        f"({size / 1e9:.1f} GB) on {threads} processes")
    # each sketch's hashes cut into BUCKETS ranges of the hash space as read (a sketch's hashes are sorted), each
    # range sorted and written on its own: the memory of the hashes once, not of the whole index three times (the
    # first version, killed at 21 GB on 23); a part is a view of its sketch's array (YACHT's: of one array of all)
    genomes, released, seen, pieces, max_hash, bounds = [], [], set(), [[] for _ in range(BUCKETS)], None, None
    n_again, n_scale = 0, 0  # a genome of an older release's sketches indexed already; a sketch of another scale
    for rel in reversed(present):  # the newest release first
        release = rel.name
        for name, mh, hashes in release_sketches(os.path.join(folder, rel.sketches), threads):
            if max_hash is None:
                max_hash = mh
                bounds = np.array([max_hash * i // BUCKETS for i in range(1, BUCKETS)], dtype=np.uint64)
            if mh != max_hash or not len(hashes):  # one scale for all (the published files have one)
                n_scale += mh != max_hash
                continue
            key = genome_key(name)
            if key in seen:
                n_again += 1
                continue
            seen.add(key)
            for b, part in enumerate(np.split(hashes, np.searchsorted(hashes, bounds))):
                if len(part):
                    pieces[b].append((part, len(genomes)))
            genomes.append(name)
            released.append(release)
    if not genomes:
        log(f"WARNING: prokaryote screen: no DNA sketch of k {K} in {', '.join(rel.sketches for rel in present)}: no "
            "index")
        return None
    if n_scale:
        log(f"WARNING: prokaryote screen: {n_scale:,} sketches of a scale other than the first's (max_hash "
            f"{max_hash}) left out: make every release's at scaled 1,000 (tools/gtdb_sketches.sh)")
    meta = {}
    for rel in RELEASES:  # oldest first: a newer release's metadata in place of an older's
        meta.update(read_metadata([os.path.join(folder, m) for m in rel.metadata], seen))
    rows = []
    for i, name in enumerate(genomes):
        acc, tax, cat = meta.get(accession_key(name), (name.split()[0] if name else str(i), "-", "-"))
        rows.append((acc, name, tax, cat, released[i]))
    # the hashes GTDB's genomes of more than COMMON_PHYLA phyla hold, and the low-complexity k-mers': no evidence
    phyla = {}  # each genome's phylum as a number (a genome without a taxonomy: one of its own)
    phylum_of = np.array([phyla.setdefault(r[2].split(";")[1] if r[2].count(";") >= 1 else f"genome {i}", len(phyla))
                          for i, r in enumerate(rows)], dtype=np.int64)
    low = low_complexity_hashes(max_hash)
    parts, n_common = [], 0
    for b in range(BUCKETS):
        hashes = np.concatenate([p for p, _g in pieces[b]]) if pieces[b] else np.zeros(0, dtype=np.uint64)
        genome = np.concatenate([np.full(len(p), g, dtype=np.uint32) for p, g in pieces[b]]) if pieces[b] \
            else np.zeros(0, dtype=np.uint32)
        pieces[b] = None
        order = np.argsort(hashes, kind="stable")
        hashes, genome = hashes[order], genome[order]
        del order
        common = common_hashes(hashes, genome, phylum_of, len(phyla))
        n_common += len(common)
        keep = ~np.isin(hashes, np.union1d(common, low))
        part = [os.path.join(folder, f".bucket{b}.{n}.npy") for n in ("hashes", "genome")]
        np.save(part[0], hashes[keep])
        np.save(part[1], genome[keep])
        parts.append(part)
        del hashes, genome, keep
    total = sum(np.load(h, mmap_mode="r").shape[0] for h, _g in parts)
    for i, (name, dtype) in enumerate((("hashes.npy", np.uint64), ("genome.npy", np.uint32))):
        tmp = os.path.join(folder, name + ".part.npy")
        out = np.lib.format.open_memmap(tmp, mode="w+", dtype=dtype, shape=(total,))
        at = 0
        for part in parts:
            got = np.load(part[i], mmap_mode="r")
            out[at:at + len(got)] = got
            at += len(got)
            del got
        out.flush()
        del out
        os.replace(tmp, os.path.join(folder, name))
    for part in parts:
        for path in part:
            os.remove(path)
    with open(os.path.join(folder, "genomes.tsv"), "w", newline="\n") as fh:
        fh.writelines("\t".join(map(str, (i,) + r)) + "\n" for i, r in enumerate(rows))
    by_release = collections.Counter(released)
    state = dict(version=VERSION, source=source, k=K, max_hash=int(max_hash), genomes=len(genomes),
                 hashes=int(total), common_hashes_dropped=n_common, low_complexity_hashes=int(len(low)),
                 gtdb_release=[rel.name for rel in present],
                 # the genomes indexed of each release's sketches, and those an older one held too (taken of the newer)
                 genomes_by_release={rel.name: by_release.get(rel.name, 0) for rel in present},
                 genomes_in_newer_release=n_again, metadata=sum(1 for r in rows if r[2] != "-"),
                 rules=dict(share_min=SHARE_MIN, hashes_min=HASHES_MIN, window_few=WINDOW_FEW, few_share=FEW_SHARE,
                            common_phyla=COMMON_PHYLA, low_periods=LOW_PERIODS))
    with open(os.path.join(folder, STATE), "w", newline="\n") as fh:
        json.dump(state, fh, indent=1)
    _INDEX.pop(src_dir, None)  # this process' memory map of the index before, if any
    log(f"prokaryote screen: index of {len(genomes):,} GTDB genomes ("
        + ", ".join(f"{n:,} of {r}" for r, n in state["genomes_by_release"].items())
        + f"; {n_again:,} of an older release's taken of the newer), {total:,} hashes ({n_common:,} held across more "
        f"than {COMMON_PHYLA} phyla and {len(low):,} low-complexity left out)")
    return state


def index_key(state):
    """An index' key: its state's version, files, scale and rules as an MD5 (what a genome's kept contig screen was
    made under: screen_genome_contigs)."""
    return hashlib.md5(json.dumps({k: state.get(k) for k in ("version", "source", "max_hash", "rules")},
                                  sort_keys=True).encode()).hexdigest()


def common_hashes(hashes, genome, phylum_of, n_phyla):
    """Of sorted hashes and each one's genome, the hashes genomes of more than COMMON_PHYLA phyla hold."""
    if not len(hashes):
        return np.zeros(0, dtype=np.uint64)
    starts = np.flatnonzero(np.r_[True, hashes[1:] != hashes[:-1]])
    sizes = np.diff(np.r_[starts, len(hashes)])
    big = sizes > COMMON_PHYLA  # a hash of so many genomes or more: are they of more phyla?
    if not big.any():
        return np.zeros(0, dtype=np.uint64)
    in_big = np.repeat(big, sizes)
    group = np.repeat(np.arange(len(starts), dtype=np.int64), sizes)[in_big]
    pairs = np.unique(group * (n_phyla + 1) + phylum_of[genome[in_big]])  # each (hash, phylum) once
    counts = np.bincount(pairs // (n_phyla + 1), minlength=len(starts))
    return hashes[starts[counts > COMMON_PHYLA]]


def read_state(folder):
    try:
        with open(os.path.join(folder, STATE)) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


class Index:
    """The index read memory-mapped (shared by the processes on a node through the page cache)."""

    def __init__(self, src_dir):
        folder = folder_of(src_dir)
        self.state = read_state(folder)
        self.hashes = np.load(os.path.join(folder, "hashes.npy"), mmap_mode="r")
        self.genome = np.load(os.path.join(folder, "genome.npy"), mmap_mode="r")
        self.genomes, self.releases = [], []  # each genome's (accession, taxonomy, category), and its release
        with open(os.path.join(folder, "genomes.tsv")) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.genomes.append((f[1], f[3], f[4]))
                self.releases.append(f[5] if len(f) > 5 else "-")  # GENOME_COLUMNS (since 2026-12-09)
        self.max_hash = int(self.state["max_hash"])
        self.src_dir = src_dir

    def found(self, query):
        """A window's hashes (uint64 array) -> those the index holds (a sorted unique array)."""
        if not len(query):
            return np.zeros(0, dtype=np.uint64)
        query = np.unique(query)
        i = np.searchsorted(self.hashes, query)
        ok = i < len(self.hashes)
        ok[ok] = self.hashes[i[ok]] == query[ok]
        return query[ok]

    def holders(self, found):
        """Hashes the index holds -> Counter {genome index: how many of them it holds}."""
        held = collections.Counter()
        if not len(found):
            return held
        lo = np.searchsorted(self.hashes, found)
        hi = np.searchsorted(self.hashes, found, side="right")
        for a, b in zip(lo, hi):
            held.update(set(int(g) for g in self.genome[a:b]))
        return held


_INDEX = {}


def index_of(src_dir):
    """The Index of SOURCES, one per process (a worker's own memory map)."""
    if src_dir not in _INDEX:
        _INDEX[src_dir] = Index(src_dir)
    return _INDEX[src_dir]


# --- the screen -----------------------------------------------------------------------------------------------------

def sketch(seq, max_hash, k=K):
    """sourmash's hashes (under max_hash) of a sequence's k-mers, those with a base other than ACGT left out."""
    import sourmash  # noqa: PLC0415
    if len(seq) < k:
        return np.zeros(0, dtype=np.uint64)
    mh = sourmash.MinHash(n=0, ksize=k, max_hash=max_hash)
    mh.add_sequence(seq.upper(), force=True)
    return np.fromiter(mh.hashes.keys(), dtype=np.uint64)


def low_complexity(kmer, triplets=LOW_TRIPLETS):
    """Whether a k-mer is of low complexity: fewer than `triplets` distinct triplets among its k - 2 (a random k-mer of
    31 holds ~23; a run of one base 1, "CAAA..A" 2, a microsatellite of period p about p)."""
    return len({kmer[i:i + 3] for i in range(len(kmer) - 2)}) < triplets


def informative(seq, found, max_hash, k=K):
    """Of the window's hashes the index holds, those whose k-mers in seq are not of low complexity (low_complexity;
    since the index' low_complexity_hashes cannot hold every near-run, "CAAA..A"); the k-mers read again only for a
    window with a hash found."""
    import sourmash  # noqa: PLC0415
    if not len(found):
        return found
    wanted = set(int(h) for h in found)
    mh = sourmash.MinHash(n=0, ksize=k, max_hash=max_hash)
    bad = {h for kmer, h in mh.kmers_and_hashes(seq.upper(), force=True) if h in wanted and low_complexity(kmer)}
    return np.array(sorted(wanted - bad), dtype=np.uint64)


def window_parts(name):
    """A window's name (loci.call's `locus|contig|w1-w2`; a TSA's contig holds | itself) -> (locus, contig, w1, w2),
    or None."""
    head, _bar, span = name.rpartition("|")
    locus, _bar, contig = head.partition("|")
    a, _dash, b = span.partition("-")
    if not (locus and contig and a.isdigit() and b.isdigit()):
        return None
    return locus, contig, int(a), int(b)


def judge(n, top):
    """A window of n hashes, top of them held by one GTDB genome -> whether the copy is flagged (module docstring)."""
    if n <= 0 or top <= 0:
        return False
    share = top / n
    if top >= HASHES_MIN and share >= SHARE_MIN:
        return True
    return n <= WINDOW_FEW and share >= FEW_SHARE


def kind_of(flagged, exons, category, contig_spliced=False, transcriptome=False):
    """A flagged copy's kind: EUKARYOTE_IN_GTDB where it has introns (exons 2 or more), or its contig holds another
    copy that has (contig_spliced: the contig is the eukaryote's), and its GTDB genome is not an isolate's (a MAG, a
    single cell's, an environmental sample's: the genome holds the eukaryote's contig, binned with it), else
    CONTAMINANT; - where not flagged. A transcriptome's copy is always CONTAMINANT (since 2026-11-30): a transcript
    has no introns, its `exons` are miniprot's pieces across a frameshift or a gap (the DB0.5 build: one project's 8
    transcriptomes on one Hyphococcus genome for 437331at2759, 2 of them taken for the eukaryote's own by 2 pieces)."""
    if not flagged:
        return "-"
    return EUKARYOTE_IN_GTDB if not transcriptome and (spliced(exons) or contig_spliced) \
        and category not in ("isolate", "-", "") else CONTAMINANT


def spliced(exons):
    """Whether a copy's exons (a count, or - where not known) are 2 or more."""
    try:
        return int(exons) >= 2
    except (TypeError, ValueError):
        return False


def screen_windows(windows, spans, idx, transcriptome=False):
    """A genome's windows {name: sequence} and its copies' spans {locus: (contig, start, end[, exons])} (1-based, its
    loci.tsv's) -> {locus: result dict} of the windows whose hashes a GTDB genome holds (none: not in it). The
    window's flanks and its copy hashed apart. A contig holding a copy with introns is the eukaryote's (kind_of);
    transcriptome: the genome is a transcriptome (kind_of: its copies' pieces are no introns)."""
    out = {}
    spliced_contigs = {s[0] for s in spans.values() if len(s) > 3 and spliced(s[3])}
    for name, seq in windows.items():
        parts = window_parts(name)
        if parts is None:
            continue
        locus, contig, w1, w2 = parts
        span = spans.get(locus)
        if span and span[0] == contig:
            a, b = max(0, span[1] - w1), max(0, min(len(seq), span[2] - w1 + 1))
        else:
            a, b = 0, len(seq)
        pieces = [sketch(seq[:a], idx.max_hash), sketch(seq[a:b], idx.max_hash), sketch(seq[b:], idx.max_hash)]
        every = np.concatenate(pieces)
        n = len(np.unique(every))
        found = informative(seq, idx.found(every), idx.max_hash)
        if not len(found):
            continue
        g, top = idx.holders(found).most_common(1)[0]
        n_copy = len(np.unique(pieces[1]))
        held_copy = idx.holders(np.intersect1d(found, pieces[1]))
        acc, tax, cat = idx.genomes[g]
        share = top / n if n else 0.0
        exons = span[3] if span and len(span) > 3 else "-"
        flagged = judge(n, top)
        out[locus] = dict(contig=contig, window=f"{w1}-{w2}", window_hashes=n, prokaryote_hashes=len(found),
                          top_hashes=top, share=round(share, 3), ani_estimate=round(share ** (1 / K), 4),
                          copy_hashes=n_copy, copy_top_hashes=held_copy.get(g, 0), exons=exons, gtdb_accession=acc,
                          gtdb_taxonomy=tax, gtdb_category=cat, flagged="t" if flagged else "f",
                          kind=kind_of(flagged, exons, cat, contig in spliced_contigs, transcriptome),
                          eukaryote_hashes=0,
                          # for eukaryote_common (no columns): the hashes found, those of the copy, the kind's inputs
                          _found=[int(h) for h in found], _found_copy=[int(h) for h in np.intersect1d(found, pieces[1])],
                          _spliced=contig in spliced_contigs, _transcriptome=bool(transcriptome))
    return out


EUKARYOTA = 2759
EUKARYOTE_PHYLA = 2    # a copy's hash that windows of species of more phyla than this hold: eukaryote DNA (since 2026-11-30)


def phylum_of(ncbi):
    """A species taxid -> its NCBI phylum's taxid; without a phylum (many protists) the taxon two below Eukaryota on its
    lineage (Sar's Alveolata, ...), else the taxid itself."""
    cache = {}

    def of(taxid):
        t = int(taxid)
        if t not in cache:
            p = ncbi.rank_ids(t).get("phylum")
            if p is None:
                lineage = list(ncbi.ancestors(ncbi.merged.get(t, t)))[::-1]  # root first
                i = lineage.index(EUKARYOTA) + 2 if EUKARYOTA in lineage else len(lineage)
                p = lineage[i] if i < len(lineage) else t
            cache[t] = p
        return cache[t]
    return of


def eukaryote_common(hits, group_of, idx, most=EUKARYOTE_PHYLA):
    """The copies' hashes a GTDB genome holds that the copies of species of more than `most` phyla hold too: a
    eukaryote gene's k-mer, conserved (histone H3, EF-1a, actin, tubulin), which a GTDB genome holds as eukaryote DNA (a
    MAG binned with a eukaryote's contig, an isolate's assembly with its host's), not evidence of a bacterium in the
    eukaryote's assembly. hits [(species taxid, screen_windows' result)] are judged again without them, in place
    (rejudge; `eukaryote_hashes` says how many were left out) -> (the common hashes, the hits flagged before and not
    now). Only the copy's own hashes are tested: a contaminant contig's flanks, the bacterium's DNA, count whatever
    eukaryotes hold them (a reagent's bacterium in assemblies of many phyla). Since 2026-11-30: the DB0.5 build flagged
    143 species' H3 on one GTDB genome (GB_GCA_024225635.1, a Desulforapulum), 34 species' TEF1 on another, each on one
    hash in a window of 1-2 (WINDOW_FEW): 16% of its flags."""
    groups = collections.defaultdict(set)
    for sp, hit in hits:
        g = group_of(sp)
        for h in hit.get("_found_copy", ()):
            groups[h].add(g)
    common = {h for h, g in groups.items() if len(g) > most}
    unflagged = 0
    for _sp, hit in hits:
        drop = common.intersection(hit.get("_found_copy", ()))
        if drop:
            before = hit["flagged"] == "t"
            rejudge(hit, drop, idx)
            unflagged += before and hit["flagged"] != "t"
    return common, unflagged


def rejudge(hit, drop, idx):
    """A screen_windows result judged again without the hashes `drop` (eukaryote_common), in place."""
    found = np.array(sorted(set(hit["_found"]) - drop), dtype=np.uint64)
    copy = np.array(sorted(set(hit["_found_copy"]) - drop), dtype=np.uint64)
    hit.update(eukaryote_hashes=len(drop), prokaryote_hashes=len(found))
    held = idx.holders(found)
    if not held:  # its GTDB genome kept, to be read: the hashes it held were the eukaryote's
        hit.update(top_hashes=0, share=0.0, ani_estimate=0.0, copy_top_hashes=0, flagged="f", kind="-")
        return
    g, top = held.most_common(1)[0]
    acc, tax, cat = idx.genomes[g]
    n = hit["window_hashes"]
    share = top / n if n else 0.0
    flagged = judge(n, top)
    hit.update(top_hashes=top, share=round(share, 3), ani_estimate=round(share ** (1 / K), 4),
               copy_top_hashes=idx.holders(copy).get(g, 0), gtdb_accession=acc, gtdb_taxonomy=tax, gtdb_category=cat,
               flagged="t" if flagged else "f",
               kind=kind_of(flagged, hit["exons"], cat, hit.get("_spliced", False), hit.get("_transcriptome", False)))


def screen_genome(work, accession, src_dir, transcriptome=False):
    """A done genome's windows screened (screen_windows) -> {locus: result} ({} without windows or index);
    transcriptome: screen_windows'."""
    from .genomes import done_dir  # noqa: PLC0415
    folder = done_dir(work, accession)
    text = store.text(folder, "windows.fna.gz")
    if not text:
        return {}
    windows, name = {}, None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
        elif name:
            windows[name] = windows.get(name, "") + line.strip()
    spans = {}
    for r in store.table(folder, "loci.tsv"):
        if r.get("status") not in (None, "Missing") and str(r.get("start", "")).isdigit():
            spans[r["locus"]] = (r["contig"], int(r["start"]), int(r["end"]), r.get("exons", "-"))
    return screen_windows(windows, spans, index_of(src_dir), transcriptome)


def copy_value(result):
    """A copy's busco/copies.tsv `prokaryote`: share:top/window hashes:GTDB accession:GTDB species of a flagged copy,
    else -."""
    if not result or result.get("flagged") != "t":
        return "-"
    species = result["gtdb_taxonomy"].rsplit(";", 1)[-1] if result["gtdb_taxonomy"] not in ("", "-") else "-"
    return f"{result['share']:.2f}:{result['top_hashes']}/{result['window_hashes']}:{result['gtdb_accession']}:{species}"


def flags_of(kind):
    """A flagged copy's (tier, flag) by its kind: a contaminant's low, a eukaryote gene a GTDB MAG holds medium."""
    return ("medium", MAG_FLAG) if kind == EUKARYOTE_IN_GTDB else ("low", FLAG)


def summary(rows, ncbi=None, supergroup_of=None):
    """The table's rows -> the manifest's counts: copies and species flagged (contaminants, and eukaryote genes a GTDB
    MAG holds), by set and supergroup, and the GTDB genera most often the source."""
    flagged = [r for r in rows if r.get("flagged") == "t" and r.get("kind", CONTAMINANT) == CONTAMINANT]
    in_gtdb = [r for r in rows if r.get("flagged") == "t" and r.get("kind") == EUKARYOTE_IN_GTDB]
    by_group = collections.defaultdict(lambda: [0, set()])
    for r in flagged:
        sg = supergroup_of(int(r["species_taxid"])) if supergroup_of else "-"
        by_group[sg][0] += 1
        by_group[sg][1].add(r["species_taxid"])
    genera = collections.Counter(
        next((x for x in r["gtdb_taxonomy"].split(";") if x.startswith("g__")), "-") for r in flagged)
    common = [r for r in rows if int(r.get("eukaryote_hashes") or 0) > 0]
    return dict(copies_screened_with_hits=len(rows), copies=len(flagged),
                # copies whose own hashes the copies of species of many phyla hold (eukaryote_common; 2026-11-30)
                eukaryote_hashes=dict(copies=len(common), not_flagged=sum(r.get("flagged") != "t" for r in common)),
                species=len({r["species_taxid"] for r in flagged}),
                genomes=len({r["accession"] for r in flagged}),
                by_set=dict(collections.Counter(r["set"] for r in flagged)),
                by_supergroup={k: dict(copies=v[0], species=len(v[1])) for k, v in sorted(by_group.items())},
                gtdb_genera=dict(genera.most_common(20)),
                eukaryote_in_gtdb=dict(copies=len(in_gtdb), species=len({r["species_taxid"] for r in in_gtdb}),
                                       gtdb_genomes=dict(collections.Counter(
                                           r["gtdb_accession"] for r in in_gtdb).most_common(20))))


# --- the whole contigs of protal's sketch genomes (since 2026-12-09) ------------------------------------------------

CONTIG_FOLDER = "prokaryote_contigs"   # in WORK: each genome's contig screen, kept (<accession>.tsv)
CONTIG_TABLE = "metadata/prokaryote_contigs.tsv"  # in the package: the sketch genomes' contigs a GTDB genome holds
# its columns: the genome and contig, the contig's bases and hashes, those the index holds and the most one GTDB genome
# holds (share, ani_estimate: a window's), that genome and its release, whether flagged; spliced: the contig holds a
# copy with introns (the eukaryote's own, not flagged here; prokaryote_markers.merge flags one an isolate holds)
CONTIG_COLUMNS = ("accession", "contig", "length", "hashes", "prokaryote_hashes", "top_hashes", "share",
                  "ani_estimate", "gtdb_accession", "gtdb_taxonomy", "gtdb_category", "release", "flagged", "spliced")
CONTIG_KEY = "#key"                    # a kept screen's first line: CONTIG_KEY, a tab, the key it was made under
PIECE = 1 << 22                        # a contig's bases hashed at once (4 Mb), k - 1 of them again with the next
ELSEWHERE = qc.ELSEWHERE               # a genome's contig screen where another node holds its claim or made it


def fasta_pieces(path, size=None):
    """A FASTA file (plain or gzipped) one contig at a time, in pieces of about `size` bases (default PIECE) ->
    (contig: its name's first word, piece, whether its last) in the file's order; a contig without bases one empty last
    piece. A contig of Gb is never whole in memory."""
    size = size or PIECE
    name, buf, n = None, [], 0
    with util.open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf), True
                name, buf, n = (line[1:].split() or [""])[0], [], 0
            elif name is not None:
                s = line.strip()
                buf.append(s)
                n += len(s)
                if n >= size:
                    yield name, "".join(buf), False
                    buf, n = [], 0
    if name is not None:
        yield name, "".join(buf), True


def screen_contigs(path, idx, spliced_in=(), accession="-"):
    """A genome's FASTA (plain or gzipped) screened contig by contig -> rows (dicts of CONTIG_COLUMNS, in the file's
    order) of the contigs whose hashes the index holds, flagged "t" where judge takes the contig for that GTDB genome's
    DNA (or its species'). Each contig hashed as sketch() hashes a window (sourmash's hashes under the index' max_hash,
    a k-mer with a base other than ACGT left out; the index' common and low-complexity hashes are not in it), in
    pieces (fasta_pieces): one contig's hashes in memory at a time, not its sequence nor the genome's hashes.
    Low-complexity k-mers (low_complexity, as informative leaves them out of a window) are looked for where they could
    change the verdict: a contig judged flagged has its found hashes' k-mers read again (a second pass over the file,
    those contigs alone) and is judged again without them. spliced_in: the contigs holding a copy with introns
    (spliced_contigs): the eukaryote's own, never flagged (a GTDB genome holding one is a MAG binned with it, as
    kind_of says of a copy)."""
    import sourmash  # noqa: PLC0415
    own = set(spliced_in)
    rows, again = [], {}  # again: {contig: (its row's index, its found hashes)} of those judged flagged
    parts, carry, length = [], "", 0  # the contig's pieces' hashes (uint64 arrays), its last k - 1 bases, its bases
    for name, piece, last in fasta_pieces(path):
        length += len(piece)
        seq = carry + piece.upper()
        if len(seq) >= K:
            mh = sourmash.MinHash(n=0, ksize=K, max_hash=idx.max_hash)
            mh.add_sequence(seq, force=True)
            parts.append(np.fromiter(mh.hashes.keys(), dtype=np.uint64, count=len(mh)))
        carry = seq[-(K - 1):]
        if not last:
            continue
        hashes = np.unique(np.concatenate(parts)) if parts else np.zeros(0, dtype=np.uint64)
        bases, parts, carry, length = length, [], "", 0  # the next contig's from nothing
        found = idx.found(hashes)
        if not len(found):
            continue
        row = contig_row(accession, name, bases, len(hashes), found, idx, name in own)
        if row["flagged"] == "t":
            again[name] = (len(rows), found)
        rows.append(row)
    if again:
        low = low_complexity_found(path, {c: f for c, (_i, f) in again.items()}, idx.max_hash)
        for contig, (i, found) in again.items():
            if low.get(contig):
                kept = np.setdiff1d(found, np.array(sorted(low[contig]), dtype=np.uint64))
                r = rows[i]
                rows[i] = contig_row(accession, contig, r["length"], r["hashes"], kept, idx) if len(kept) else None
        rows = [r for r in rows if r is not None]
    return rows


def contig_row(accession, contig, length, n, found, idx, own=False):
    """A contig's row (CONTIG_COLUMNS) of its n hashes and those of them the index holds (found, not empty): the GTDB
    genome holding most of them, the share of the contig's hashes it holds, and whether flagged (judge; never where
    own: the contig holds a copy with introns)."""
    g, top = idx.holders(found).most_common(1)[0]
    acc, tax, cat = idx.genomes[g]
    share = top / n if n else 0.0
    return dict(accession=accession, contig=contig, length=length, hashes=n, prokaryote_hashes=len(found),
                top_hashes=top, share=round(share, 3), ani_estimate=round(share ** (1 / K), 4), gtdb_accession=acc,
                gtdb_taxonomy=tax, gtdb_category=cat, release=idx.releases[g],
                flagged="t" if judge(n, top) and not own else "f", spliced="t" if own else "f")


def low_complexity_found(path, found, max_hash):
    """Of contigs' found hashes {contig: hashes}, those whose k-mers in the FASTA are of low complexity
    (low_complexity) -> {contig: set of hashes}; the other contigs' pieces skipped."""
    import sourmash  # noqa: PLC0415
    mh = sourmash.MinHash(n=0, ksize=K, max_hash=max_hash)
    wanted = {c: set(int(h) for h in hs) for c, hs in found.items()}
    out, carry = collections.defaultdict(set), ""
    for name, piece, last in fasta_pieces(path):
        if name not in wanted:
            continue
        seq = carry + piece.upper()
        if len(seq) >= K:
            w = wanted[name]
            out[name].update(h for kmer, h in mh.kmers_and_hashes(seq, force=True) if h in w and low_complexity(kmer))
        carry = "" if last else seq[-(K - 1):]
    return dict(out)


def spliced_contigs(work, accession):
    """The contigs of a done genome (WORK/done, either form) holding a BUSCO or marker copy with introns (2 exons or
    more: its loci.tsv's and alternates.tsv's rows) -> a set; empty without a done genome."""
    from .genomes import ALTERNATES, done_dir  # noqa: PLC0415
    got = store.members(done_dir(work, accession), ("loci.tsv", ALTERNATES[0])) or {}
    return {r["contig"] for name, data in got.items() for r in store.table_of(store.decoded(name, data))
            if r.get("status") not in (None, "Missing") and spliced(r.get("exons"))
            and r.get("contig") not in (None, "", "-")}


def contig_cache(work, accession):
    """A genome's kept contig screen: WORK/prokaryote_contigs/<accession>.tsv."""
    from .genomes import safe  # noqa: PLC0415
    return os.path.join(work, CONTIG_FOLDER, safe(accession) + ".tsv")


def contig_key(state, genome_path, own):
    """What a genome's contig screen is kept by -> an MD5 of the index' key (index_key: another index, the genome
    screened again), the genome file's size (a genome fetched again after a prune keeps its screen; another assembly
    has another size), its contigs holding a copy with introns (own) and the contig screen's MAJOR
    (versions.py's prokaryote_contigs: its rules changed, every genome screened again)."""
    return hashlib.md5(json.dumps([index_key(state), os.path.getsize(genome_path), sorted(own),
                                   versions.major("prokaryote_contigs")]).encode()).hexdigest()


def read_contig_cache(path, key):
    """A kept contig screen's rows (text) where it was made under key, else None."""
    try:
        with open(path) as fh:
            if fh.readline().rstrip("\n").split("\t") != [CONTIG_KEY, key]:
                return None
            head = fh.readline().rstrip("\n").split("\t")
            return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]
    except OSError:
        return None


def write_contig_cache(path, key, rows):
    """A genome's contig screen kept under key (written beside and renamed whole) -> its rows as text (as
    read_contig_cache reads them)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    text = [{c: str(r[c]) for c in CONTIG_COLUMNS} for r in rows]
    part = f"{path}.{os.getpid()}.partial"
    with open(part, "w", newline="\n") as fh:
        fh.write(f"{CONTIG_KEY}\t{key}\n" + "\t".join(CONTIG_COLUMNS) + "\n")
        fh.writelines("\t".join(r[c] for c in CONTIG_COLUMNS) + "\n" for r in text)
    os.replace(part, path)
    return text


def contig_claim(work, accession):
    """A genome's claim while its contigs are screened (genomes.claim_file's; since 2026-12-09, the helper nodes
    screening genomes too): WORK/prokaryote_contigs/.<accession>.claim."""
    from .genomes import safe  # noqa: PLC0415
    return os.path.join(work, CONTIG_FOLDER, f".{safe(accession)}.claim")


def screen_genome_contigs(item):
    """A task of the contig screen, in screen_all_contigs' pool and the helper nodes' (a pass shared with them,
    qc.write_pass; since 2026-12-09): (WORK, accession, its FASTA, SOURCES) -> (accession, (its rows as text, "kept":
    its screen kept under this key, or "screened"), None); (accession, ELSEWHERE, None) where another node holds the
    genome's claim (contig_claim) or screened it meanwhile; (accession, None, why it failed: its contigs not
    screened)."""
    from .genomes import claimed_file  # noqa: PLC0415
    work, acc, path, src_dir = item
    try:
        own = spliced_contigs(work, acc)
        idx = index_of(src_dir)
        key = contig_key(idx.state, path, own)
        cache = contig_cache(work, acc)
        got = read_contig_cache(cache, key)
        if got is not None:
            return acc, (got, "kept"), None
        with claimed_file(contig_claim(work, acc)) as held:
            if not held or read_contig_cache(cache, key) is not None:
                return acc, ELSEWHERE, None
            return acc, (write_contig_cache(cache, key, screen_contigs(path, idx, own, acc)), "screened"), None
    except (OSError, EOFError, ValueError, zlib.error) as e:
        return acc, None, f"{type(e).__name__}: {e}"


def _size(path):
    try:
        return os.path.getsize(path)
    except OSError:
        return 0


def screen_all_contigs(work, genomes, src_dir, threads=1, log=print, share=None):
    """The contigs of genomes [(accession, its FASTA)] screened (screen_contigs; protal's sketch genomes:
    protal_sketch.table_rows' accessions and paths), the largest first, `threads` genomes at once by a pool of
    processes, each genome's result taken as it is ready (qc.shared_results; since 2026-12-09: until then in the
    genomes' order, util.ordered, and the 2026-12-09 build's 59 other workers waited 40 minutes on its largest genome,
    29.6 GB, one core's 86 minutes); each genome's screen kept in WORK/prokaryote_contigs/ and taken again, not made,
    while its key (contig_key: the index, the genome file's size, its spliced contigs) is the same. share
    (eukore_build.shared_pass's; since 2026-12-09): the genomes shared with the helper nodes (qc.write_pass), each
    screened under its claim (contig_claim), those another node holds awaited -> rows (CONTIG_COLUMNS, as text, in the
    genomes' order) of every contig a GTDB genome holds hashes of, or None without the index (index() makes it). A
    genome that cannot be read is said, and has no rows."""
    folder = folder_of(src_dir)
    state = read_state(folder)
    if state is None or not os.path.isfile(os.path.join(folder, "hashes.npy")):
        log(f"prokaryote contigs: no index in {folder}: the sketch genomes' contigs not screened")
        return None
    work, src_dir = os.path.abspath(work), os.path.abspath(src_dir)  # as a helper node finds them
    genomes = list(genomes)
    sizes = list(util.threaded(_size, [p for _a, p in genomes]))
    order = sorted(range(len(genomes)), key=lambda i: -sizes[i])  # the largest first: no genome of Gb last
    log(f"prokaryote contigs: {len(genomes):,} genomes' contigs ({sum(sizes) / 1e9:,.1f} GB) against GTDB "
        f"{', '.join(state.get('gtdb_release') or [])} on {threads} processes"
        + (", shared with the helper nodes" if share else ""))
    progress = util.Progress("genomes' contigs screened", [sizes[i] for i in order], log, 600, "GB", 1e9)
    out, hows, failed = [[] for _ in genomes], collections.Counter(), []
    items = [(work, genomes[i][0], os.path.abspath(genomes[i][1]), src_dir) for i in order]
    at, keys = {acc: i for i, (acc, _p) in enumerate(genomes)}, {}

    def made_elsewhere(acc):  # a genome another node screened: its rows under this index' key, or None
        try:
            if acc not in keys:
                keys[acc] = contig_key(state, os.path.abspath(genomes[at[acc]][1]), spliced_contigs(work, acc))
            return read_contig_cache(contig_cache(work, acc), keys[acc])
        except OSError:  # its task, tried again here, says why
            return None
    end = share(f"{__name__}:screen_genome_contigs", (), items) if share else None
    # forked as util.ordered's were (forked_pool: the final job's objects out of the workers' collections); one worker
    # of its own where the helpers share the genomes (those they hold awaited by a pool's)
    pool_of = util.forked_pool(threads) if threads > 1 else util.process_pool(1) if end else contextlib.nullcontext()
    try:
        with pool_of as pool:
            results = qc.shared_results(pool, screen_genome_contigs, items, lambda t: t[1],
                                        lambda t: made_elsewhere(t[1]) is not None, progress=progress) \
                if pool else map(screen_genome_contigs, items)
            for acc, got, why in results:
                i, how = at[acc], "elsewhere"
                if why is None and got == ELSEWHERE:
                    got = made_elsewhere(acc)
                    why = None if got is not None else "held by another node, not screened here"
                elif why is None:
                    got, how = got
                if why:
                    failed.append((acc, why))
                    hows["failed"] += 1
                else:
                    out[i] = got
                    hows[how] += 1
                progress.step(sizes[i], failed=bool(why), skipped=how == "kept")
    finally:
        if end:
            end()
    rows = [r for got in out for r in got]
    flagged = [r for r in rows if r["flagged"] == "t"]
    log(f"prokaryote contigs: {len(flagged):,} contigs of {len({r['accession'] for r in flagged}):,} genomes flagged "
        f"({sum(int(r['length']) for r in flagged) / 1e6:,.1f} Mb, a GTDB genome's DNA: left out of protal's sketch); "
        f"{len(rows) - len(flagged):,} contigs with a few GTDB hashes not; {hows['screened']:,} genomes screened "
        f"here, {hows['elsewhere']:,} by other nodes, {hows['kept']:,} kept (made before, or meanwhile)")
    if failed:
        log(f"WARNING: prokaryote contigs: {len(failed):,} genomes not read (e.g. {failed[:3]}): their contigs not "
            "screened")
    return rows


def flagged_contigs(rows):
    """screen_all_contigs' rows -> {accession: [(contig, length)]} of the flagged contigs (protal_sketch.build's
    contigs: their whole spans left out of protal's sketch)."""
    out = collections.defaultdict(list)
    for r in rows or ():
        if r["flagged"] == "t":
            out[r["accession"]].append((r["contig"], int(r["length"])))
    return dict(out)


def isolate_held(row):
    """Whether a contig's row is of one kept for its copy with introns (spliced) that is a prokaryote's all the same:
    judged one GTDB genome's DNA, and that genome of a category by which kind_of takes a copy with introns for a
    contaminant (an isolate's: no eukaryote binned with it)."""
    return row.get("spliced") == "t" and str(row["hashes"]).isdigit() and kind_of(
        judge(int(row["hashes"]), int(row["top_hashes"])), "-", row["gtdb_category"], True) == CONTAMINANT


def contig_summary(rows):
    """screen_all_contigs' rows (or the package table's, prokaryote_markers.merge's: since 2026-12-20 a contig the
    marker rule alone takes has `hashes` -) -> the manifest's counts: the contigs flagged, their bases and genomes, by
    rule; of those the k-mer rule flags, by release and the GTDB genera most often the source; the contigs the k-mer
    rule would flag that a copy with introns keeps."""
    flagged = [r for r in rows if r["flagged"] == "t"]
    kmers = [r for r in flagged if "gtdb_kmers" in r.get("rule", "gtdb_kmers").split(",")]
    genera = collections.Counter(
        next((x for x in r["gtdb_taxonomy"].split(";") if x.startswith("g__")), "-") for r in kmers)
    return dict(contigs_with_hits=sum(str(r["hashes"]).isdigit() for r in rows), contigs=len(flagged),
                bases=sum(int(r["length"]) for r in flagged), genomes=len({r["accession"] for r in flagged}),
                by_release=dict(collections.Counter(r["release"] for r in kmers)),
                by_rule=dict(collections.Counter(r.get("rule", "gtdb_kmers") for r in flagged)),
                spliced_kept=sum(r["spliced"] == "t" and r["flagged"] != "t" and str(r["hashes"]).isdigit()
                                 and judge(int(r["hashes"]), int(r["top_hashes"])) for r in rows),
                gtdb_genera=dict(genera.most_common(20)))
