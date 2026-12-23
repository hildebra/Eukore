"""A finished package amended (since 2026-11-28; eukore_build.py --stage amend): what a package made before these
steps lacks, added to it in place, with no rebuild:
- protal's genome sketch (with --protal: metadata/protal_sketch.bin, protal_sketch.py), of the genomes still or again
  on disk (--amend_fetch, on a node with internet, fetches those the prune deleted, alone: fetch_missing);
- the copies' prokaryote screen (prokaryote_screen.py): prokaryote_screen.tsv, busco/ and markers/copies.tsv's
  `prokaryote` column, a flagged copy's confidence `low` and its flag `prokaryote`;
- the species pairs (species_pairs.py: metadata/species_pairs.tsv), from the copies' checks kept in WORK/qc/busco/
  (the package stage's last searches; a package whose checks are gone gets none);
then the manifest: the files' sizes and MD5s, `inputs.protal_sketch`, `inputs.prokaryote_screen`,
`inputs.species_pairs`, the copies' confidence counts, `format` 8 (the package now holds format 8's files and columns)
and `amended` (when, by which Eukore, what). A package of format 8 made by the package stage holds the same. Only a
package of format 7 is amended (since 2026-12-23, refuse): a later one's sketch leaves out the contigs screened as
prokaryotes' and its pairs follow its species groups, which an amendment knows nothing of.

What it reads: the package's genomes.tsv (each genome's species, representative, source, tier), species.tsv (the
EUKARYOME lineages), busco/ and markers/copies.tsv, metadata/assembly.tsv.gz (each genome's download URL), and WORK:
the done genomes (windows, loci.tsv, sketches) and WORK/qc/busco/.
"""

import collections
import datetime
import gzip
import json
import os

from . import package, protal_sketch, prokaryote_screen, species_pairs, store, tiers, util
from . import __version__

AMENDS_FORMAT, AMENDED_FORMAT = 7, 8
FETCHED_FURTHER = ("intraspecific", "merged")  # sources of the further assemblies fetch_missing fetches
COPY_TABLES = ("busco/copies.tsv", "markers/copies.tsv")


def genome_rows(package_dir):
    """The package's genomes.tsv -> {accession: row} (species_taxid an int)."""
    out = {}
    for r in package.read_table(package_dir, "genomes.tsv"):
        r["species_taxid"] = int(r["species_taxid"])
        out[r["accession"]] = r
    return out


def copy_keys(package_dir):
    """The package's copies -> ({accession: {locus: set}}, the copies chosen by lineage {(accession, locus)}), read
    as a stream (millions of rows)."""
    held, lineage = collections.defaultdict(dict), set()
    for rel in COPY_TABLES:
        path = os.path.join(package_dir, rel)
        if not os.path.isfile(path):
            continue
        s = rel.split("/")[0]
        with util.open_text(path) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            a, lo, ch = head.index("accession"), head.index("locus"), head.index("choice") if "choice" in head else None
            for line in fh:
                f = line.rstrip("\n").split("\t")
                held[f[a]][f[lo]] = s
                if ch is not None and f[ch] == "lineage":
                    lineage.add((f[a], f[lo]))
    return held, lineage


def left_out(genomes, held):
    """The representatives whose copies the package leaves out (tiers.DROPPED, none in its copies tables)."""
    return {a for a, g in genomes.items() if g.get("representative") == "t" and g.get("tier") in tiers.DROPPED
            and not held.get(a)}


def urls(package_dir, genomes):
    """{accession: the URL its genome was fetched from}: metadata/assembly.tsv.gz's genome_url, else its NCBI folder's
    FASTA (genomes.tsv's ftp, the fetched copy's folder where RefSeq's)."""
    out = {}
    path = os.path.join(package_dir, "metadata", "assembly.tsv.gz")
    if os.path.isfile(path):
        with gzip.open(path, "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            if "genome_url" in head:
                a, u = head.index("accession"), head.index("genome_url")
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) > u and f[u] not in ("", "-"):
                        out[f[a]] = f[u]
    for acc, g in genomes.items():
        ftp = g.get("ftp") or "-"
        if acc in out or not ftp.startswith("http"):
            continue
        folder = ftp.rstrip("/")
        fetched = g.get("fetched") or acc
        if fetched != acc and fetched[:4] == "GCF_":  # the RefSeq copy's folder: its contigs are the ones called
            num = fetched[4:].split(".")[0]
            folder = (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{num[0:3]}/{num[3:6]}/{num[6:9]}/"
                      f"{fetched}_{folder.rsplit('/', 1)[-1].split('_', 2)[-1]}")
        out[acc] = f"{folder}/{folder.rsplit('/', 1)[-1]}_genomic.fna.gz"
    return out




def size_of(row):
    """A genome row's genome_size, 0 where none is known (`-`)."""
    s = str(row.get("genome_size") or "")
    return int(s) if s.isdigit() else 0


def fetch_missing(package_dir, genomes_folder, downloads=4, scratch=None, log=print):
    """The package's genomes protal's sketch takes that are not in genomes_folder, fetched (util.fetch_file through
    genomes.fetch_genome, downloads at a time) -> (fetched, failed [(accession, why)]): the representatives and
    (since 2026-12-23) their species' further assemblies of FETCHED_FURTHER, the panel's and the merged genomes. Not
    those of source `assembly`: genomes.tsv lists every assembly of a species, fetched or not (the 2026-11-17
    package's 40,161 hold 29 Tb), so it does not say which a sketch took."""
    from . import genomes as genomes_mod  # noqa: PLC0415
    rows = genome_rows(package_dir)
    held, _lineage = copy_keys(package_dir)
    wanted, missing = protal_sketch.table_rows(rows, lambda a: genomes_mod.genome_file(genomes_folder, a),
                                               left_out(rows, held))
    there = {a for _rep, a, _p in wanted}
    taken = {rows[a]["species_taxid"] for a in [*missing, *(rep for rep, _a, _p in wanted)]}
    further = [a for a, g in sorted(rows.items()) if g.get("source") in FETCHED_FURTHER and a not in there
               and g.get("representative") != "t" and g["species_taxid"] in taken]
    url_of = urls(package_dir, rows)
    todo = [a for a in missing + further if url_of.get(a)]
    log(f"amend: {len(wanted):,} genomes of the sketch on disk; {len(missing):,} representatives and {len(further):,} "
        f"further assemblies not, {len(todo):,} with a URL fetched now "
        f"({sum(size_of(rows[a]) for a in todo) / 1e9:,.1f} Gb), {downloads} at a time")
    if scratch:
        os.makedirs(scratch, exist_ok=True)
    progress = util.Progress("genomes fetched", [size_of(rows[a]) for a in todo], log, 600)

    def one(acc):
        try:
            return acc, genomes_mod.fetch_genome(dict(accession=acc, url=url_of[acc]),
                                                 genomes_mod.genome_file(genomes_folder, acc), scratch=scratch)
        except OSError as e:  # this genome's failure, not the others'
            return acc, f"{type(e).__name__}: {e}"
    failed, fetched = [], 0
    for acc, why in util.threaded(one, todo, max(1, downloads)):
        progress.step(size_of(rows[acc]), failed=bool(why))
        if why:
            failed.append((acc, why))
        else:
            fetched += 1
    if failed:
        log(f"WARNING: amend: {len(failed):,} genomes not fetched (e.g. {failed[:3]}): the sketch is made without them")
    return fetched, failed


def screen(package_dir, work, src_dir, threads=1, log=print, ncbi=None):
    """The package's copies' windows screened -> (rows: prokaryote_screen.COLUMNS of every copy a GTDB genome shares
    a hash with, the index' state), or (None, None) without the index."""
    state = prokaryote_screen.index(src_dir, threads, log)
    if state is None:
        log(f"amend: no GTDB sketches in {prokaryote_screen.folder_of(src_dir)} (--stage fetch fetches them): no "
            "prokaryote screen")
        return None, None
    rows = genome_rows(package_dir)
    held, lineage = copy_keys(package_dir)
    accessions = sorted(held)
    exons = collections.defaultdict(dict)
    for rel in COPY_TABLES:  # each copy's exons (the table's), for the screen's rows
        path = os.path.join(package_dir, rel)
        if os.path.isfile(path):
            with util.open_text(path) as fh:
                head = fh.readline().rstrip("\n").split("\t")
                a, lo, ex = head.index("accession"), head.index("locus"), head.index("exons")
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    exons[f[a]][f[lo]] = f[ex]
    out = []
    progress = util.Progress("genomes screened", [1] * len(accessions), log, 600, "", 1)
    for acc, got in zip(accessions, util.ordered(
            _screen_one, [(work, a, src_dir, rows.get(a, {}).get("source") == "tsa") for a in accessions],
            max(1, threads))):
        for locus, hit in sorted(got.items()):
            if locus in held[acc] and (acc, locus) not in lineage:
                out.append(dict(hit, accession=acc, species_taxid=rows.get(acc, {}).get("species_taxid", "-"),
                                set=held[acc][locus], locus=locus, exons=exons[acc].get(locus, "-")))
        progress.step(1)
    if ncbi is not None:  # a copy's hashes that copies of species of many phyla hold: eukaryote DNA (since 2026-11-30)
        common, unflagged = prokaryote_screen.eukaryote_common(
            [(r["species_taxid"], r) for r in out if str(r["species_taxid"]).isdigit()],
            prokaryote_screen.phylum_of(ncbi), prokaryote_screen.index_of(src_dir))
        log(f"amend: {len(common):,} copy hashes held by copies of species of more than "
            f"{prokaryote_screen.EUKARYOTE_PHYLA} phyla (eukaryote DNA): {unflagged:,} copies no longer flagged")
    return out, state


def _screen_one(args):
    work, acc, src_dir, transcriptome = args
    return prokaryote_screen.screen_genome(work, acc, src_dir, transcriptome)


def pairs(package_dir, work, ncbi, ott=None, log=print, threads=1):
    """The species pairs of the package (species_pairs.py) from the kept checks (WORK/qc/busco/) -> rows, or None
    where none are kept; their genomes' sketches read `threads` at once."""
    folder = os.path.join(work, "qc", "busco")
    rows = genome_rows(package_dir)
    species_of = {a: g["species_taxid"] for a, g in rows.items()}
    held, _lineage = copy_keys(package_dir)
    if not os.path.isdir(folder):
        log(f"amend: no kept checks in {folder}: no species pairs")
        return None
    got = species_pairs.from_kept(folder, species_of, log)
    loci = collections.defaultdict(set)
    for acc, of in held.items():
        if acc in species_of:
            loci[species_of[acc]].update(of)
    listed = species_pairs.rows_of(got.pairs(), loci)
    info = {g["species_taxid"]: dict(accession=a, name=g.get("organism"), tier=g.get("tier"),
                                     type_material=g.get("type_material"), loci=g.get("loci"))
            for a, g in rows.items() if g.get("representative") == "t"}
    eukaryome = {}
    for r in package.read_table(package_dir, "species.tsv"):
        if r.get("eukaryome_match") in ("species", "synonym"):
            eukaryome[int(r["taxid"])] = r.get("eukaryome", "-").rsplit(";", 1)[-1]
    taxids = {r[k] for r in listed for k in ("taxid_a", "taxid_b")}
    names = {ncbi.name.get(t, "") for t in taxids}
    ott_data = species_pairs.read_ott(ott, taxids, names) if ott else None
    return species_pairs.annotate(listed, ncbi, info, species_pairs.sketch_reader(work), ott_data, eukaryome.get, log,
                                  threads=threads)


LOW_FLAGS = ("own_species", "prokaryote", "fcs", "window_prokaryote", "paralog", "poor_genome")  # copy_confidence's


def rewrite_copies(package_dir, flagged):
    """busco/ and markers/copies.tsv with their `prokaryote` column (flagged: {(accession, locus): (its value, its
    kind)}): a contaminant's copy low and flagged `prokaryote`, a eukaryote gene a GTDB MAG holds medium at least and
    flagged `prokaryote_mag` (prokaryote_screen.flags_of) -> the copies' confidence counts."""
    order = {t: i for i, t in enumerate(package.TIERS)}  # high .. low
    counts = collections.Counter()
    for rel in COPY_TABLES:
        path = os.path.join(package_dir, rel)
        if not os.path.isfile(path):
            continue
        with util.open_text(path) as fh, open(util.part_of(path), "w", newline="\n") as out:
            head = fh.readline().rstrip("\n").split("\t")
            new = head + ([prokaryote_screen.COPY_COLUMN] if prokaryote_screen.COPY_COLUMN not in head else [])
            out.write("\t".join(new) + "\n")
            col = {c: i for i, c in enumerate(new)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                f += ["-"] * (len(new) - len(f))
                value, kind = flagged.get((f[col["accession"]], f[col["locus"]]), ("-", "-"))
                f[col[prokaryote_screen.COPY_COLUMN]] = value
                if value != "-":
                    tier, flag = prokaryote_screen.flags_of(kind)
                    flags = [x for x in f[col["flags"]].split(",")
                             if x not in ("-", "", prokaryote_screen.FLAG, prokaryote_screen.MAG_FLAG)]
                    at = max((i + 1 for i, x in enumerate(flags) if x in LOW_FLAGS), default=0)  # after the low ones
                    if flag == prokaryote_screen.FLAG:
                        at = flags.index("own_species") + 1 if "own_species" in flags else 0
                    f[col["flags"]] = ",".join(flags[:at] + [flag] + flags[at:])
                    if order.get(tier, 0) > order.get(f[col["confidence"]], 0):
                        f[col["confidence"]] = tier
                counts[f[col["confidence"]]] += 1
                out.write("\t".join(f) + "\n")
        os.replace(util.part_of(path), path)
    return dict(counts)


def update_manifest(package_dir, inputs, counts, what):
    """The manifest after the amendment: the files listed anew (sizes, MD5s: those what adds or changes hashed again,
    the others of the same size as they were), the inputs and counts added, format 8, `amended`."""
    manifest = package.read(package_dir)
    manifest["inputs"].update(inputs)
    for key in ("protal_sketch", "prokaryote_screen", "species_pairs"):  # null where not made (as the package stage)
        manifest["inputs"].setdefault(key, None)
    manifest["counts"].update(counts)
    old_format = manifest.get("format")
    manifest["format"] = AMENDED_FORMAT
    manifest.setdefault("amended", []).append(dict(
        when=datetime.datetime.now().isoformat(timespec="seconds"), eukore=__version__, format_before=old_format,
        what=what))
    files, made = {}, {*what["added"], *what["changed"]}
    for dirpath, _dirs, names in os.walk(package_dir):
        for name in sorted(names):
            path = os.path.join(dirpath, name)
            rel = os.path.relpath(path, package_dir).replace(os.sep, "/")
            if rel == package.MANIFEST or name.endswith((".part", ".partial")):
                continue
            old = manifest["files"].get(rel)
            size = os.path.getsize(path)
            files[rel] = old if old and old[0] == size and rel not in made else [size, util.md5(path)]
    manifest["files"] = dict(sorted(files.items()))
    with open(os.path.join(package_dir, package.MANIFEST + ".part"), "w", newline="\n") as fh:
        json.dump(manifest, fh, indent=1)
    os.replace(os.path.join(package_dir, package.MANIFEST + ".part"), os.path.join(package_dir, package.MANIFEST))
    return manifest


def supergroup_of(ncbi):
    from . import labels  # noqa: PLC0415
    cache = {}

    def of(t):
        if t not in cache:
            cache[t] = labels.supergroup(ncbi, t)
        return cache[t]
    return of


def refuse(package_dir):
    """Ends the run (SystemExit) where the package is unfinished or not of format AMENDS_FORMAT, nothing written yet."""
    manifest = package.read(package_dir)
    if manifest is None:
        raise SystemExit(f"--stage amend: {package_dir}: no finished package (no manifest)")
    if manifest.get("format") != AMENDS_FORMAT:
        raise SystemExit(
            f"--stage amend: {package_dir} is of format {manifest.get('format')}, only format {AMENDS_FORMAT} is "
            "amended: nothing changed. Write the package again from WORK instead (tools/eukore.sh final: the package "
            "stage, with --protal for protal's sketch), which takes WORK's kept results")


def run(package_dir, work, src_dir, ncbi, genomes_folder, protal=None, sketch_options=None, threads=1, ott=None,
        no_screen=False, no_pairs=False, log=print, memory=None):
    """The amendment (module docstring) -> the manifest written. memory: the bytes the run may use (protal's
    --memory_gb made of it: protal_sketch.build)."""
    refuse(package_dir)
    from . import genomes as genomes_mod  # noqa: PLC0415
    inputs, counts, what = {}, {}, dict(added=[], changed=[])
    group_of = supergroup_of(ncbi)
    if protal:
        rows = genome_rows(package_dir)
        held, _lineage = copy_keys(package_dir)
        options = dict(sketch_options or {})
        path, about = protal_sketch.build(protal, rows, lambda a: genomes_mod.genome_file(genomes_folder, a), work,
                                          options.get("kmers", protal_sketch.KMERS), options.get("mb", protal_sketch.MB),
                                          threads, left_out(rows, held), log,
                                          options.get("exponent", protal_sketch.EXPONENT), memory=memory)
        inputs["protal_sketch"] = about
        if path:
            protal_sketch.into_package(path, package_dir)
            what["added"].append(protal_sketch.IN_PACKAGE)
    if not no_screen:
        rows, state = screen(package_dir, work, src_dir, threads, log, ncbi)
        if rows is not None:
            package._tsv(os.path.join(package_dir, prokaryote_screen.TABLE), prokaryote_screen.COLUMNS, rows)
            flagged = {(r["accession"], r["locus"]): (prokaryote_screen.copy_value(r), r.get("kind", "-")) for r in rows
                       if r["flagged"] == "t"}
            counts["copy_confidence"] = rewrite_copies(package_dir, flagged)
            summary = prokaryote_screen.summary(rows, supergroup_of=group_of)
            inputs["prokaryote_screen"] = dict(state, counts=summary)
            what["added"].append(prokaryote_screen.TABLE)
            what["changed"] += [r for r in COPY_TABLES if os.path.isfile(os.path.join(package_dir, r))]
            log(f"amend: prokaryote screen: {summary['copies']:,} copies of {summary['species']:,} species flagged "
                f"(by supergroup {summary['by_supergroup']})")
    if not no_pairs:
        rows = pairs(package_dir, work, ncbi, ott, log, threads)
        if rows is not None:
            os.makedirs(os.path.join(package_dir, "metadata"), exist_ok=True)
            package._tsv(os.path.join(package_dir, species_pairs.TABLE), species_pairs.COLUMNS, rows)
            inputs["species_pairs"] = dict(rules=rules(), **species_pairs.summary(rows, group_of))
            what["added"].append(species_pairs.TABLE)
    store.close()
    return update_manifest(package_dir, inputs, counts, what)


def rules():
    """The species pairs' thresholds (the manifest's)."""
    return dict(record_min=species_pairs.RECORD_MIN, pair_min=species_pairs.PAIR_MIN, list_loci=species_pairs.LIST_LOCI,
                same_id=species_pairs.SAME_ID, loci_min=species_pairs.LOCI_MIN)
