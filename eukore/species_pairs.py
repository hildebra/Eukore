"""Species pairs whose BUSCO and marker copies are near-identical (since 2026-11-28, format 8; metadata/species_pairs.tsv):
GTDB's species clusters in spirit, measured on the copies the package holds, across every genus.

Why: in protal's training run (r226 v44, 2026-11-28) 43-48% of the eukaryote false positives were reads of one
species aligning at ~99% to a species of another genus in the package. Many are one organism under two names (NCBI
keeps synonyms and a fungus' sexual and asexual stage names apart: Hypomyces perniciosus and Mycogone perniciosa,
Epichloe and its asexual Neotyphodium), some a misnamed genome ("Sarcopodium sp. QM3-1" holding Fusarium oxysporum's
copies), some species too young for their copies to tell (within a genus). Holding one name out in protal's tests
leaves its twin in the database. The same-species merge (same_species.py) compares the sketches of a genus' species
alone and merges an isolate-named species only; this table lists every pair, whatever their genera, for a user to
decide.

What is measured: the checks across species (qc.check: each locus' copies searched against the others, vsearch, 70%
at least, the first 32 hits) give each copy's identity to its nearest copies of other species. For two species a and
b: their identity at a locus is the best of their copies' (both directions, a species' merged genomes with it); the
pair's loci_shared are the loci both hold a copy of; its median_identity is the lower median over loci_shared, a
shared locus the search reports no identity of at RECORD_MIN or more counted as under it (a pair is listed where at
least half its shared loci reach PAIR_MIN, so the median is a measured one). Listed: median_identity PAIR_MIN or more
over LIST_LOCI or more shared loci; and a pair a taxonomy names one species (below) with LIST_LOCI loci or more of
RECORD_MIN or more, whatever its median (median_identity - where under PAIR_MIN: Hypomyces perniciosus and Mycogone
perniciosa, one Open Tree taxon, 96% ANI apart). same_species t: SAME_ID or more over LOCI_MIN or more (the user's
proposal of 2026-11-28), or a taxonomy naming the two one species.

What BUSCO identity tells (the 2026-11-17 build's barcode gap, 133 panel species with further assemblies): a species'
own assemblies' copies are 99.6% alike at the median species (25% of species under 98.9%, 10% under 95.7%: diverse
species, and named "species" that are several, Blastocystis' subtypes); a species' nearest congener is 99% or more
alike at the median locus for 45 of 123 species (100% for Aspergillus flavus, Fusarium oxysporum, Oryza sativa). The
threshold cannot tell one species from two young ones: `reason` and `taxonomy` say which a pair is.

Beside it (annotate): the genomes' whole-genome ANI and shares (their sourmash sketches, same_species' measures: ani,
share_a = the share of a's genome b holds; a hybrid or allopolyploid holds its parent whole, not the reverse); what a
taxonomy says of the pair (`taxonomy`): NCBI's synonyms (one names the other, names.dmp's synonym, anamorph,
teleomorph, ...), Open Tree's taxonomy (one taxon holding both NCBI taxids, or one's name a synonym of the other's;
Open Tree takes Index Fungorum's), EUKARYOME's (both placed at one EUKARYOME species), and at the genus level NCBI's
synonyms linking the two genera (a species of one filed under the other: Marssonina brunnea is Drepanopeziza
brunnea, the asexual and sexual genus) or one epithet in both names (perniciosus, perniciosa); the reason:
- synonym: a taxonomy names the two one species;
- congeners: one NCBI genus (the same species under two names, or two young species);
- genus_synonym: two genera a taxonomy links (stage names, a genus sunk into another) or one epithet in both: a
  stage-name pair or a species moved, its names apart in NCBI;
- hybrid_or_polyploid: one genome holds the other whole (share SHARE_WHOLE or more) and is held by half or less;
- cross_genus: two genera nothing links: a misnamed genome, or a synonym no taxonomy holds;
and which to keep (`keep_accession`, `keep_name`): the species a taxonomy accepts (the one naming the other a synonym,
Open Tree's name), else a named species over an isolate's ("Genus sp. X"), type material, the better tier, more
loci, the older taxid.
"""

import array
import collections
import functools
import glob
import gzip
import os
import re
import tarfile

import numpy as np

from . import store, util

RECORD_MIN = 98.0      # a locus' identity kept at this or more (under it: below PAIR_MIN, which a median needs alone)
PAIR_MIN = 98.0        # listed at this median identity or more
LIST_LOCI = 5          # over so many shared loci at least
SAME_ID = 99.0         # same_species: median identity at least
LOCI_MIN = 20          # over so many shared loci at least
SHARE_WHOLE = 0.7      # a genome held whole by another (same_species.SHARE_MIN)
SHARE_HALF = 0.5
TABLE = "metadata/species_pairs.tsv"
COLUMNS = ("taxid_a", "name_a", "accession_a", "taxid_b", "name_b", "accession_b", "shared_rank", "loci_shared",
           "loci_98", "loci_99", "median_identity", "same_species", "ani", "share_a", "share_b", "reason", "taxonomy",
           "keep_accession", "keep_name", "note")
REASONS = ("synonym", "congeners", "genus_synonym", "hybrid_or_polyploid", "cross_genus")
RANKS = ("genus", "family", "order", "class", "phylum")
TIER_ORDER = {"genome": 0, "draft": 1, "transcriptome": 2}


# --- the identities -------------------------------------------------------------------------------------------------

class Identities:
    """The best identity of each (species a, species b, locus) at RECORD_MIN or more, kept compact (arrays) while
    the hits stream in."""

    def __init__(self, species_of):
        self.species_of = species_of  # {accession: species taxid}
        self.index = {sp: i for i, sp in enumerate(sorted({int(s) for s in species_of.values()}))}
        self.taxid = sorted(self.index, key=self.index.get)
        self.loci = {}
        self.keys, self.values = array.array("q"), array.array("h")

    def locus_index(self, locus):
        return self.loci.setdefault(locus, len(self.loci))

    def add(self, locus, query, target, identity):
        """One hit: copies' names (an accession, an alternate's `accession#k` left out) and identity %."""
        if identity < RECORD_MIN or "#" in query or "#" in target:
            return
        a, b = self.species_of.get(query), self.species_of.get(target)
        if a is None or b is None:
            return
        a, b = self.index[int(a)], self.index[int(b)]
        if a == b:
            return
        if a > b:
            a, b = b, a
        n = len(self.index)
        self.keys.append((a * n + b) * 4096 + self.locus_index(locus))
        self.values.append(int(round(identity * 10)))

    def pairs(self):
        """{(taxid a, taxid b): sorted identities (%, one per locus, the best)}."""
        if not self.keys:
            return {}
        keys = np.frombuffer(self.keys, dtype=np.int64)
        values = np.frombuffer(self.values, dtype=np.int16)
        order = np.lexsort((-values, keys))  # each key's best first
        keys, values = keys[order], values[order]
        first = np.r_[True, keys[1:] != keys[:-1]]
        keys, values = keys[first], values[first] / 10.0
        pair = keys // 4096
        out = {}
        starts = np.flatnonzero(np.r_[True, pair[1:] != pair[:-1]])
        ends = np.r_[starts[1:], len(pair)]
        n = len(self.index)
        for s, e in zip(starts, ends):
            a, b = divmod(int(pair[s]), n)
            out[(self.taxid[a], self.taxid[b])] = np.sort(values[s:e])
        return out


def from_check(hits_of, species_of):
    """qc.check's hits ({locus: {query: [(identity, target)]}}) -> Identities."""
    got = Identities(species_of)
    for locus, found in hits_of.items():
        for query, hits in found.items():
            for identity, target in hits:
                got.add(locus, query, target, identity)
    return got


def from_kept(folder, species_of, log=print):
    """The checks' kept searches (WORK/qc/busco/*.hits.gz: query, target, identity; a large locus in parts,
    `<locus>~<i>.<digest>`) -> Identities."""
    got = Identities(species_of)
    paths = sorted(glob.glob(os.path.join(folder, "*.hits.gz")))
    for path in paths:
        locus = os.path.basename(path).split(".")[0].split("~")[0]
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 3:
                    try:
                        got.add(locus, f[0], f[1], float(f[2]))
                    except ValueError:
                        continue
    log(f"species pairs: {len(paths):,} kept searches of {folder} read, {len(got.keys):,} identities of "
        f"{RECORD_MIN:g}% or more")
    return got


def median_low(identities, shared):
    """The lower median of a pair's identities over its shared loci, the loci without one under RECORD_MIN -> the
    median, or None where it is one of those."""
    shared = max(shared, len(identities))
    i = (shared - 1) // 2 - (shared - len(identities))  # its place among the measured, ascending
    return float(identities[i]) if i >= 0 else None


def rows_of(identities, loci_of):
    """Identities.pairs() and {species taxid: set of loci it holds a copy of} -> the listed pairs' measures [dict],
    and the candidates a taxonomy may name one species (`candidate` True: LIST_LOCI loci or more of RECORD_MIN or
    more, the median under PAIR_MIN, median_identity -; annotate keeps them where a taxonomy names the two one species:
    since 2026-11-28 Hypomyces perniciosus and Mycogone perniciosa, one Open Tree taxon, 96% ANI apart, 58 of 129 loci
    98% alike)."""
    out = []
    for (a, b), ids in identities.items():
        shared = len(loci_of.get(a, set()) & loci_of.get(b, set()))
        shared = max(shared, len(ids))
        if shared < LIST_LOCI:
            continue
        med = median_low(ids, shared)
        common = dict(taxid_a=a, taxid_b=b, loci_shared=shared, loci_98=int((ids >= 98.0).sum()),
                      loci_99=int((ids >= 99.0).sum()))
        if med is None or med < PAIR_MIN:
            if len(ids) >= LIST_LOCI:
                out.append(dict(common, median_identity="-", same_species="f", candidate=True))
            continue
        out.append(dict(common, median_identity=round(med, 1),
                        same_species="t" if med >= SAME_ID and shared >= LOCI_MIN else "f"))
    return sorted(out, key=lambda r: (r.get("candidate", False), -(r["median_identity"] if r["median_identity"] != "-"
                                                                    else 0), -r["loci_shared"], r["taxid_a"],
                                      r["taxid_b"]))


# --- what taxonomies say ---------------------------------------------------------------------------------------------

def genus_of(ncbi, taxid, cache):
    """A taxon's NCBI genus' name (its genus by rank, else the first word of its name)."""
    if taxid in cache:
        return cache[taxid]
    g = ncbi.rank_ids(taxid).get("genus") if hasattr(ncbi, "rank_ids") else None
    name = ncbi.name.get(g) if g else (ncbi.name.get(taxid, "").split() or ["-"])[0]
    cache[taxid] = name
    return name


def epithet(name):
    """A binomial's epithet, its Latin ending cut (perniciosus, perniciosa -> pernicios), or None."""
    words = [w for w in str(name).split() if w not in ("cf.", "aff.", "x", "×")]
    if len(words) < 2 or words[1] in ("sp.", "spp.") or not words[1].isalpha() or not words[1].islower():
        return None
    return re.sub(r"(us|um|a|is|e|i|ae|es)$", "", words[1])


def genus_links(ncbi, genera):
    """{genus name: {genus names NCBI's synonyms of its species' file under another genus}} of the genera wanted, from
    every species-level taxon's synonyms (a species of genus G with a synonym "H sp" links G and H, both ways)."""
    wanted = set(genera)
    links = collections.defaultdict(set)
    cache = {}
    for t, names in ncbi.synonyms.items():
        firsts = {n.split()[0] for n in names if len(n.split()) >= 2 and n.split()[0][:1].isupper()}
        if not firsts or ncbi.rank.get(t) not in ("species", "subspecies", "varietas", "forma", "strain", "no rank"):
            continue
        own = (ncbi.name.get(t, "").split() or ["-"])[0]  # its genus by its name first: the lineage's only if wanted
        if own not in wanted and not (firsts & wanted):
            continue
        g = genus_of(ncbi, t, cache)
        if g not in wanted and not (firsts & wanted):
            continue
        for h in firsts - {g}:
            links[g].add(h)
            links[h].add(g)
    return links


def read_ott(path, taxids, names):
    """Open Tree's taxonomy (its release archive) -> ({NCBI taxid: (OTT uid, OTT name)} of the taxids, {OTT uid:
    {synonym name: type}} of their taxa, and {name: OTT uid} of the names wanted (an NCBI species' name as a synonym of
    another OTT taxon)). Every NCBI id of a taxon's sourceinfo is read (a taxon may hold several)."""
    taxids, names = set(map(int, taxids)), set(names)
    of_taxid, synonyms, of_name = {}, collections.defaultdict(dict), {}
    if not path or not os.path.isfile(path):
        return of_taxid, synonyms, of_name
    with tarfile.open(path, "r:gz") as tar:
        members = {m.name.rsplit("/", 1)[-1]: m for m in tar if m.name.endswith(("/taxonomy.tsv", "/synonyms.tsv"))}
        for raw in tar.extractfile(members["taxonomy.tsv"]):
            line = raw.decode(errors="replace")
            if "ncbi:" not in line:
                continue
            f = line.rstrip("\n").split("\t|\t")
            if len(f) < 5:
                continue
            for s in f[4].split(","):
                if s.startswith("ncbi:") and s[5:].isdigit() and int(s[5:]) in taxids:
                    of_taxid[int(s[5:])] = (f[0], f[2])
        uids = {u for u, _n in of_taxid.values()}
        if "synonyms.tsv" in members:
            for raw in tar.extractfile(members["synonyms.tsv"]):
                f = raw.decode(errors="replace").rstrip("\n").split("\t|\t")
                if len(f) < 3:
                    continue
                if f[1] in uids:
                    synonyms[f[1]][f[0]] = f[2] or "synonym"
                if f[0] in names:
                    of_name[f[0]] = f[1]
    return of_taxid, synonyms, of_name


def backing(a, b, ncbi, ott=None, eukaryome_of=None, links=None, cache=None):
    """What a taxonomy says of species a and b -> (species level: [words], genus level: [words], the taxid a
    taxonomy accepts of the two or None)."""
    cache = {} if cache is None else cache
    na, nb = ncbi.name.get(a, str(a)), ncbi.name.get(b, str(b))
    species, genus, accepted = [], [], None
    sa, sb = set(ncbi.synonyms.get(a, ())), set(ncbi.synonyms.get(b, ()))
    if nb in sa:
        species.append(f"NCBI: {nb} a synonym of {na}")
        accepted = a
    if na in sb:
        species.append(f"NCBI: {na} a synonym of {nb}")
        accepted = accepted or b
    if ott:
        of_taxid, synonyms, of_name = ott
        oa, ob = of_taxid.get(a), of_taxid.get(b)
        if oa and ob and oa[0] == ob[0]:
            species.append(f"Open Tree: one taxon, {oa[1]} (ott{oa[0]})")
            accepted = accepted or (a if oa[1] == na else b if oa[1] == nb else None)
        else:
            for (x, nx, ox), (y, ny) in (((a, na, oa), (b, nb)), ((b, nb, ob), (a, na))):
                if ox and (ny in synonyms.get(ox[0], {}) or of_name.get(ny) == ox[0]):
                    species.append(f"Open Tree: {ny} a synonym of {ox[1]} (ott{ox[0]})")
                    accepted = accepted or x
    if eukaryome_of:
        ea, eb = eukaryome_of(a), eukaryome_of(b)
        if ea and ea == eb:
            species.append(f"EUKARYOME: one species, {ea}")
    ga, gb = genus_of(ncbi, a, cache), genus_of(ncbi, b, cache)
    if ga != gb:
        if links and (gb in links.get(ga, ()) or ga in links.get(gb, ())):
            genus.append(f"NCBI: genera {ga} and {gb} linked by synonyms")
        ea_, eb_ = epithet(na), epithet(nb)
        if ea_ and ea_ == eb_:
            genus.append(f"one epithet ({na.split()[1]}, {nb.split()[1]})")
    return species, genus, accepted


def shared_rank(ncbi, a, b, cache=None):
    """The deepest rank two species' NCBI lineages share (genus .. phylum), or none."""
    from .qc import depth  # noqa: PLC0415
    d = depth(ncbi, a, b, cache)
    return ("none", "phylum", "class", "order", "family", "genus")[d]


def read_sketches(sketch_of, accessions, threads=1):
    """{accession: sketch_of(accession)} of the distinct accessions (None and - left out), `threads` at once by a pool
    of processes (util.ordered; sketch_of then a module's function, e.g. sketch_reader's), else one after another."""
    wanted = list(dict.fromkeys(a for a in accessions if a not in (None, "-"))) if sketch_of else []
    return dict(zip(wanted, util.ordered(sketch_of, wanted, max(1, min(threads, len(wanted))))))


def annotate(rows, ncbi, info, sketch_of=None, ott=None, eukaryome_of=None, log=print, threads=1):
    """rows_of's rows completed (COLUMNS): names, accessions, the shared rank, the sketches' ANI and shares
    (sketch_of: accession -> same_species.read_sketch's or None), what taxonomies say, the reason and which to keep.
    info: {species taxid: dict(accession, name, tier, type_material, loci)} of the species' representatives.
    threads: the listed pairs' sketches read so many at once (read_sketches; since 2026-11-28: one after another, as
    the loop came to them, from each packed done genome on the shared file system: the 2026-11-28 build's 41,894
    pairs took 33 minutes at 0.4 cores)."""
    from .same_species import ani_of, containments, isolate_named  # noqa: PLC0415
    cache, rank_cache = {}, {}
    genera = {genus_of(ncbi, r[k], cache) for r in rows for k in ("taxid_a", "taxid_b")}
    links = genus_links(ncbi, genera) if rows else {}
    listed = []  # what taxonomies say first: a candidate none names one species is not listed, nor its sketches read
    for r in rows:
        species, genus, accepted = backing(r["taxid_a"], r["taxid_b"], ncbi, ott, eukaryome_of, links, cache)
        if r.get("candidate", False) and not species:  # under PAIR_MIN, and no taxonomy names the two one species
            continue
        listed.append((r, species, genus, accepted))
    sketches = read_sketches(sketch_of, [info.get(r[k], {}).get("accession", "-") for r, *_x in listed
                                         for k in ("taxid_a", "taxid_b")], threads)
    out = []
    for r, species, genus, accepted in listed:
        a, b = r["taxid_a"], r["taxid_b"]
        ia, ib = info.get(a, {}), info.get(b, {})
        na, nb = ncbi.name.get(a, ia.get("name", str(a))), ncbi.name.get(b, ib.get("name", str(b)))
        row = dict(r, name_a=na, name_b=nb, accession_a=ia.get("accession", "-"), accession_b=ib.get("accession", "-"),
                   shared_rank=shared_rank(ncbi, a, b, rank_cache), ani="-", share_a="-", share_b="-")
        row.pop("candidate", None)
        if species:  # a taxonomy names them one species: the same species whatever their copies' identity
            row["same_species"] = "t"
        xa, xb = sketches.get(row["accession_a"]), sketches.get(row["accession_b"])
        whole = None
        if xa is not None and xb is not None:
            c_ab, c_ba = containments(xa, xb)
            top = max(c_ab, c_ba)
            if top > 0:
                row.update(ani=f"{ani_of(top):.4f}", share_a=f"{c_ab / top:.3f}", share_b=f"{c_ba / top:.3f}")
                sa_, sb_ = c_ab / top, c_ba / top
                whole = (sa_ >= SHARE_WHOLE and sb_ <= SHARE_HALF) or (sb_ >= SHARE_WHOLE and sa_ <= SHARE_HALF)
        same_genus = genus_of(ncbi, a, cache) == genus_of(ncbi, b, cache)
        if species:
            reason = "synonym"
        elif whole:
            reason = "hybrid_or_polyploid"
        elif same_genus:
            reason = "congeners"
        elif genus:
            reason = "genus_synonym"
        else:
            reason = "cross_genus"
        row["taxonomy"] = "; ".join(species + genus) or "-"
        row["reason"] = reason
        keep, why = keep_of(a, b, na, nb, ia, ib, accepted, isolate_named)
        row["keep_accession"] = info.get(keep, {}).get("accession", "-")
        name = ncbi.name.get(keep, str(keep))
        if reason == "synonym" and ott and ott[0].get(keep) and ott[0][keep][1] not in (na, nb):
            name = ott[0][keep][1]  # Open Tree's accepted name of the one taxon
        row["keep_name"] = name
        notes = [f"kept by {why}"]
        if reason == "cross_genus":
            notes.append("no taxonomy links the two: a misnamed genome, or a synonym none holds")
        if reason == "hybrid_or_polyploid":
            notes.append("one genome holds the other whole: a hybrid's or allopolyploid's parent, or a partial "
                         "assembly")
        row["note"] = "; ".join(notes)
        out.append(row)
    log(f"species pairs: {len(out):,} pairs at a median identity of {PAIR_MIN:g}% or more over {LIST_LOCI} shared loci "
        f"or more, or named one species by a taxonomy "
        f"({sum(r['same_species'] == 't' for r in out):,} same_species: {SAME_ID:g}% over {LOCI_MIN}, or a taxonomy's); by "
        f"reason {dict(collections.Counter(r['reason'] for r in out))}")
    return out


def keep_of(a, b, na, nb, ia, ib, accepted, isolate_named):
    """Which of two species to keep -> (taxid, why)."""
    if accepted in (a, b):
        return accepted, "the taxonomy's accepted name"

    def key(t, name, i):
        return (bool(isolate_named(name)), i.get("type_material", "-") in ("-", "", None),
                TIER_ORDER.get(i.get("tier"), 3), -int(i.get("loci") or 0), t)
    ka, kb = key(a, na, ia), key(b, nb, ib)
    best = a if ka <= kb else b
    whys = ("a named species over an isolate's", "type material", "the better tier", "more loci", "the older taxid")
    why = next((w for w, x, y in zip(whys, ka, kb) if x != y), "the older taxid")
    return best, why


def summary(rows, supergroup_of=None):
    """The manifest's counts of the table."""
    same = [r for r in rows if r["same_species"] == "t"]
    out = dict(pairs=len(rows), same_species=len(same),
               by_reason=dict(collections.Counter(r["reason"] for r in rows)),
               same_species_by_reason=dict(collections.Counter(r["reason"] for r in same)),
               species_in_same_species_pairs=len({r[k] for r in same for k in ("taxid_a", "taxid_b")}))
    if supergroup_of:
        out["same_species_by_supergroup"] = dict(collections.Counter(supergroup_of(int(r["taxid_a"])) for r in same))
    return out


def sketch_reader(work):
    """accession -> its done genome's sourmash sketch (same_species.read_sketch), or None: a module's function with
    its WORK, which a pool's worker can be given (read_sketches)."""
    return functools.partial(done_sketch, work)


def done_sketch(work, acc):
    """A done genome's sourmash sketch (same_species.read_sketch), or None."""
    from .genomes import done_dir  # noqa: PLC0415
    from .metadata import SKETCH  # noqa: PLC0415
    from .same_species import read_sketch  # noqa: PLC0415
    got = store.members(done_dir(work, acc), (SKETCH,))
    return read_sketch(got.get(SKETCH)) if got else None
