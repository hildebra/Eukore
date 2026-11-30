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
GTDB genome (genome.npy, uint32), the genomes (genomes.tsv: accession, name, GTDB taxonomy, NCBI category) and
state.json (the sketches' file, size and MD5, k, max_hash, the hashes and genomes, the common hashes dropped). Made
once from the downloaded files (fetch()), read memory-mapped by every process that screens.
"""

import collections
import gzip
import json
import os
import zipfile

import numpy as np

from . import store, util, versions

FOLDER = "prokaryote_screen"           # in SOURCES
SKETCHES = "gtdb-rs226-reps.k31.sig.zip"
SKETCHES_URL = "https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db/gtdb-rs226/" + SKETCHES
GTDB_RELEASE = "226.0"
GTDB_URL = "https://data.gtdb.ecogenomic.org/releases/release226/226.0"
# the representatives' GTDB taxonomy and NCBI category (a MAG or an isolate's): GTDB's metadata files
METADATA = ("bac120_metadata_r226.tsv.gz", "ar53_metadata_r226.tsv.gz")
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


def fetch(src_dir, download, log=print):
    """GTDB's sketches and metadata into SOURCES/prokaryote_screen/ (each kept where there): ~3.7 GB and ~230 MB."""
    folder = folder_of(src_dir)
    os.makedirs(folder, exist_ok=True)
    for name, url in [(SKETCHES, SKETCHES_URL)] + [(m, f"{GTDB_URL}/{m}") for m in METADATA]:
        dest = os.path.join(folder, name)
        if not os.path.isfile(dest):
            log(f"prokaryote screen: fetching {url}")
            download(url, dest)


def has_sources(src_dir):
    return os.path.isfile(os.path.join(folder_of(src_dir), SKETCHES))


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


def accession_key(text):
    """An assembly accession's number, GCA/GCF and version left out (GTDB's RS_GCF_000006155.2 and a sketch's
    GCA_000006155.2 alike) -> e.g. 000006155, or None."""
    for word in str(text).replace("RS_", "").replace("GB_", "").split():
        if word[:4] in ("GCA_", "GCF_") and len(word) > 4:
            return word[4:].split(".")[0]
    return None


def read_metadata(paths):
    """GTDB's metadata files -> {accession key: (accession, taxonomy, NCBI category)}."""
    out = {}
    for path in paths:
        if not os.path.isfile(path):
            continue
        with util.open_text(path) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            col = {c: i for i, c in enumerate(head)}
            acc_i, tax_i = col.get("accession", 0), col.get("gtdb_taxonomy")
            cat_i = col.get("ncbi_genome_category")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                key = accession_key(f[acc_i])
                if key:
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


def index(src_dir, threads=1, log=print):
    """The screen's index in SOURCES/prokaryote_screen/ (module docstring), made where there is none of this VERSION
    and these sketches -> its state, or None where there are no sketches."""
    folder = folder_of(src_dir)
    zpath = os.path.join(folder, SKETCHES)
    if not os.path.isfile(zpath):
        return None
    source = dict(file=SKETCHES, bytes=os.path.getsize(zpath), mtime=int(os.path.getmtime(zpath)))
    state = read_state(folder)
    if state and state.get("version") == VERSION and state.get("source") == source \
            and all(os.path.isfile(os.path.join(folder, n)) for n in ("hashes.npy", "genome.npy", "genomes.tsv")):
        return state
    log(f"prokaryote screen: indexing {zpath} ({source['bytes'] / 1e9:.1f} GB) on {threads} processes")
    with zipfile.ZipFile(zpath) as z:
        names = sorted(n for n in z.namelist() if n.endswith((".sig", ".sig.gz")))
    chunks = [(zpath, names[i:i + 500]) for i in range(0, len(names), 500)]
    # each sketch's hashes cut into BUCKETS ranges of the hash space as read (a sketch's hashes are sorted), each
    # range sorted and written on its own: the memory of the hashes once, not of the whole index three times (the
    # first version, killed at 21 GB on 23)
    genomes, pieces, max_hash, bounds = [], [[] for _ in range(BUCKETS)], None, None
    for got in util.ordered(_read_members, chunks, max(1, threads)):
        for name, mh, hashes in got:
            if max_hash is None:
                max_hash = mh
                bounds = np.array([max_hash * i // BUCKETS for i in range(1, BUCKETS)], dtype=np.uint64)
            if mh != max_hash or not len(hashes):  # one scale for all (the published file has one)
                continue
            for b, part in enumerate(np.split(hashes, np.searchsorted(hashes, bounds))):
                if len(part):
                    pieces[b].append((part.copy(), len(genomes)))
            genomes.append(name)
    if not genomes:
        log(f"WARNING: prokaryote screen: no DNA sketch of k {K} in {zpath}: no index")
        return None
    meta = read_metadata([os.path.join(folder, m) for m in METADATA])
    rows = []
    for i, name in enumerate(genomes):
        acc, tax, cat = meta.get(accession_key(name), (name.split()[0] if name else str(i), "-", "-"))
        rows.append((acc, name, tax, cat))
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
    state = dict(version=VERSION, source=source, k=K, max_hash=int(max_hash), genomes=len(genomes),
                 hashes=int(total), common_hashes_dropped=n_common, low_complexity_hashes=int(len(low)),
                 gtdb_release=GTDB_RELEASE, metadata=sum(1 for r in rows if r[2] != "-"),
                 rules=dict(share_min=SHARE_MIN, hashes_min=HASHES_MIN, window_few=WINDOW_FEW, few_share=FEW_SHARE,
                            common_phyla=COMMON_PHYLA, low_periods=LOW_PERIODS))
    with open(os.path.join(folder, STATE), "w", newline="\n") as fh:
        json.dump(state, fh, indent=1)
    log(f"prokaryote screen: index of {len(genomes):,} GTDB genomes, {total:,} hashes ({n_common:,} held "
        f"across more than {COMMON_PHYLA} phyla and {len(low):,} low-complexity left out)")
    return state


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
        self.genomes = []
        with open(os.path.join(folder, "genomes.tsv")) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.genomes.append((f[1], f[3], f[4]))  # accession, taxonomy, category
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
