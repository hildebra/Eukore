#!/usr/bin/env python3
"""Build Eukore, the standalone eukaryote reference (docs/FORMAT.md; since 2026-11-05).

    python3 eukore_build.py --build_dir WORK --out OUT -t 16                 # all stages on a node with internet
    python3 eukore_build.py --build_dir WORK --out OUT --stage fetch -t 8    # a cluster: the node with internet,
    python3 eukore_build.py --build_dir WORK --out OUT --stage process -t 32 #   then any node (nothing fetched),
    python3 eukore_build.py --build_dir WORK --out OUT --stage package       #   then the package
    python3 eukore_build.py --build_dir WORK --out OUT --stage process,package -t 32  # or both in one run

Stages:
- fetch: the sources into WORK/sources or --sources (NCBI's GenBank and RefSeq assembly tables of the --groups, NCBI's taxdump,
  BUSCO's eukaryota_odb12, EUKARYOME 2.1, ROD v1.2, RefSeq's organelle genomes, NCBI's FCS-GX and ANI reports, which
  rank the genomes: eukore/quality.py, PR2's and KSGP's taxonomies, the inputs of Eukore's marker set: KOfam's
  profiles, Swiss-Prot's and NCBI's proteins, eukore/markers.py), then each species' genome (genomes.jobs) into
  OUT/genomes (--genomes); downloads alone, nothing computed (since 2026-11-11);
- process: Eukore's marker set built of its inputs where it is not (one process run at a time), then each genome's
  BUSCO genes called (a genome searched for fewer than those called is run again) and its rRNA
  extracted (WORK/done/<accession>/); a genome not fetched yet waits for the next run; then the organelle genes
  (mitochondrial and plastid rRNA, mitochondrial COX1) of RefSeq's organelle genomes, and of the assemblies' own
  organelle molecules where RefSeq has none (WORK/organelle);
- package: the same-species merge (since 2026-11-20: an isolate-named species whose genome is a named species' of its
  genus filed under that species, by the genomes' sourmash sketches: eukore/same_species.py), the copies' checks
  across species, the published rRNA reads' regions (WORK/published), the organelle genes
  of any assembly not searched yet, with --protal protal's genome sketch of the species (since 2026-11-19:
  eukore/protal_sketch.py), OUT/genomes (--genomes) cut back to --keep_gb where given (genomes.prune: the
  model species' and the smallest kept first; without it no genome file is deleted), then OUT/Eukore_<version>/ and,
  unless --no_release, OUT/release/: the website's data (website/) and the downloads, BGZF (eukore/release.py);
- release: OUT/release/ again of a finished OUT/Eukore_<version>/.
`all` runs fetch, process and package in turn; stages that follow one another may be given together (since
2026-11-10: `--stage process,package`, a cluster's last job after the process runs of a SLURM array; tools/eukore.sh
submits the chain). Every stage is resumable: a rerun does only what is not done. Every compressed file is BGZF
(gzip in blocks: bgzip -@ decompresses it on many threads), compressed on -t threads.
"""

import argparse
import atexit
import bisect
import collections
import concurrent.futures
import contextlib
import datetime
import functools
import glob
import gzip
import hashlib
import json
import multiprocessing
import os
import random
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
import types

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from eukore import genomes, ncbi as ncbi_mod, odb as odb_mod, package, rrna, sources, species, util  # noqa: E402
from eukore import annotation, benchmarks, labels, metadata as metadata_mod, organelle as organelle_mod  # noqa: E402
from eukore import groups as groups_mod, intraspecific as intraspecific_mod, markers as markers_mod, quality  # noqa: E402
from eukore import placement, primers as primers_mod, regions as regions_mod  # noqa: E402
from eukore import refscreen, release as release_mod  # noqa: E402
from eukore import audit as audit_mod, chimeras, eukaryome as eukaryome_mod, links, screen as screen_mod  # noqa: E402
from eukore import __version__  # noqa: E402
from eukore import store  # noqa: E402
from eukore import tiers as tiers_mod  # noqa: E402
from eukore import qc as qc_mod  # noqa: E402
from eukore import versions  # noqa: E402
from eukore import protal_sketch  # noqa: E402
from eukore import same_species  # noqa: E402
from eukore import amend as amend_mod, prokaryote_markers, prokaryote_screen, species_pairs  # noqa: E402
from eukore import dropped as dropped_mod, species_groups  # noqa: E402

TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
TAXDUMP_AGE = 7 * 86400  # a taxdump this much older than the assembly tables is fetched again (fetch_sources)
NO_ASSEMBLY = os.path.join(sources.DATA, "no_assembly.fna.gz")
PUBLISHED_BATCH = 250  # published reads a barrnap + ITSx run
# the published reads' regions, kept in WORK/published: a new name where their borders change (the step
# published_regions' MAJOR, versions.STEPS, its history there), so that a rerun annotates them again (its batches named
# anew: published_batches). Without ITSx in a file of its own: published_file
PUBLISHED_REGIONS = f"regions.{versions.major('published_regions')}.tsv"
FCS_THREADS = 4  # cores of each FCS-GX run (GX_NUM_CORES); -t / FCS_THREADS runs at once
PACK_THREADS = 8  # done folders packed at once (pack_pass: small files read, one written)
QC_TASKS_GUESS = 8  # the helpers --qc_helpers starts where --qc_tasks does not say (tools/eukore.conf.example's)
LEFTOVER_AGE = 86400  # a download's .part (or a TOGA2 .2bit) untouched this long (seconds) is a killed run's


def say(text):
    # one write (print's text and end are two): lines said by threads at once never split
    sys.stdout.write(f"[{datetime.datetime.now():%H:%M:%S}] {text}\n")
    sys.stdout.flush()


# --- sources -----------------------------------------------------------------------------------------------------

def taxdump_md5(src_dir):
    """NCBI's MD5 of its taxdump now (TAXDUMP_URL.md5, a line `<md5>  taxdump.tar.gz`), or None where it is not
    fetched (offline, NCBI down: the taxdump there is kept)."""
    path = os.path.join(src_dir, "taxdump.tar.gz.md5")
    try:
        sources.download(TAXDUMP_URL + ".md5", path)
        with open(path) as fh:
            got = (fh.read().split() or [""])[0].lower()
    except OSError as e:
        say(f"WARNING: NCBI's taxdump MD5 not fetched ({e}): the taxdump there is kept unless older than the tables")
        return None
    return got if re.fullmatch(r"[0-9a-f]{32}", got) else None


def fetch_sources(src_dir, groups, ksgp_tax=None, refresh=False, midori2=True, gtdb=True, gtdb_markers=True):
    """Every source into src_dir (kept when there and whole), downloaded and unpacked, nothing computed (since
    2026-11-11 the marker set's inputs alone, the process stage builds it: its hmmsearch of ~230,000 candidates ran on
    the download node). refresh (--refresh): those that choose the genomes and their gene models fetched again
    (NCBI's assembly tables, its FCS-GX and ANI reports, the annotation indexes; each old one kept where its download
    fails), so that the plan takes NCBI's newer assemblies and annotations. gtdb_markers (since 2026-12-20): GTDB's
    marker genes too (the marker screen's, prokaryote_markers.fetch; ~10 GB)."""
    os.makedirs(os.path.join(src_dir, "ncbi_assemblies"), exist_ok=True)
    for group in groups:
        for kind, base in (("genbank", sources.ASSEMBLIES_URL), ("refseq", sources.REFSEQ_URL)):
            dest = os.path.join(src_dir, "ncbi_assemblies", f"{kind}_{group}.txt")
            if refresh or not os.path.isfile(dest):
                say(f"NCBI: fetching {kind}'s {group} assembly table")
                try:
                    # (a page a host serves in the table's place is refused, the old table kept: sources.download)
                    sources.download(f"{base}/{group}/assembly_summary.txt", dest)
                except OSError as e:
                    if not os.path.isfile(dest):
                        raise
                    say(f"WARNING: {kind}'s {group} assembly table not fetched again ({e}): the old one kept")
    taxdump = os.path.join(src_dir, "taxdump.tar.gz")
    # the taxdump fetched again where NCBI's is another (its taxdump.tar.gz.md5; since 2026-11-16 at every fetch stage:
    # until then only with --refresh or older than the assembly tables by TAXDUMP_AGE, and the 2026-11 builds' lacked 39
    # of their tables' species), else with the assembly tables (--refresh), or where it is older than they are
    tables_time = max((os.path.getmtime(p) for p in glob.glob(os.path.join(src_dir, "ncbi_assemblies", "*.txt"))),
                      default=0)
    stale = os.path.isfile(taxdump) and tables_time - os.path.getmtime(taxdump) > TAXDUMP_AGE
    newest = taxdump_md5(src_dir)
    newer = newest is not None and os.path.isfile(taxdump) and util.md5(taxdump) != newest
    if not os.path.isfile(taxdump) or refresh or stale or newer:
        say("NCBI: fetching the taxdump" + (" again (NCBI's is newer)" if newer else
                                            " again (older than the assembly tables)" if stale else
                                            " again (--refresh)" if refresh and os.path.isfile(taxdump) else ""))
        try:
            # fetch_file: renamed into place once whole, the old one till then; checked against NCBI's MD5
            sources.download(TAXDUMP_URL, taxdump, newest)
        except OSError as e:
            if not os.path.isfile(taxdump):
                raise
            say(f"WARNING: the taxdump not fetched again ({e}): the old one kept")
    odb_mod.fetch(src_dir, sources.download, say)
    for name in ("EUKARYOME", "EUKARYOME_SSU", "ROD", "UniVec"):  # the second and last since 2026-11-14
        sources.fetch(src_dir, name, sources.download, shutil.which("7za") or shutil.which("7z") or "7za", say)
    # the optional sources each on its own: one that fails (a site moved, down) is said, the others still fetched
    # (until 2026-11-06 one failure stopped the stage, NCBI's quality reports then missing from the genome ranking)
    for what, fetch in (("RefSeq's organelle release", lambda: organelle_mod.fetch(src_dir, sources.download, say)),
                        ("Rfam's SSU model", lambda: regions_mod.fetch(src_dir, sources.download, say)),
                        ("Eukore's marker set's inputs (KOfam, Swiss-Prot, NCBI's proteins)",
                         lambda: markers_mod.fetch(src_dir, sources.download, say)),
                        ("ENA's list of TSA transcriptomes",
                         lambda: genomes.fetch_tsa(src_dir, sources.download, say, refresh)),
                        ("NCBI's FCS-GX and ANI reports",
                         lambda: quality.fetch(src_dir, sources.download, say, refresh)),
                        ("PR2's and KSGP's taxonomies", lambda: labels.fetch(src_dir, sources.download, say, ksgp_tax)),
                        # since 2026-11-28: GTDB's species representatives' sketches, the copies' prokaryote screen
                        *([("GTDB's sketches and metadata (the prokaryote screen)",
                            lambda: prokaryote_screen.fetch(src_dir, sources.download, say))] if gtdb else []),
                        # since 2026-12-20: GTDB's marker genes, the sketch genomes' contigs' marker screen
                        *([("GTDB's marker genes (the marker screen)",
                            lambda: prokaryote_markers.fetch(src_dir, sources.download, say))]
                          if gtdb and gtdb_markers else []),
                        ("Ensembl's, VEuPathDB's and TOGA2's annotation indexes",
                         lambda: annotation.fetch_indexes(src_dir, sources.download, say, refresh)),
                        # since 2026-11-14: MIDORI2's newest release (Zenodo), unless the user gives its files
                        *([("MIDORI2's gene files",
                            lambda: labels.fetch_midori2(src_dir, sources.download, say, refresh))] if midori2 else [])):
        # (the read benchmark's background: benchmarks/eukore-bench-prep.sh's since 2026-11-12)
        try:
            fetch()
        except OSError as e:
            say(f"WARNING: {what} not fetched ({e}): the build goes on without it; a rerun of --stage fetch tries "
                "again")


def tables(src_dir, kind, groups):
    return [p for g in groups for p in [os.path.join(src_dir, "ncbi_assemblies", f"{kind}_{g}.txt")]
            if os.path.isfile(p)]


# --- the genomes' rRNA hook --------------------------------------------------------------------------------------

def rrna_hook(path, job, out_folder, barrnap=None, itsx=None, threads=1):
    """A genome's rRNA into its done folder (rrna.extract_genome; a model species' curated rDNA unit where the genome
    gives no operon) -> its counts."""
    sets = job.get("itsx", "all")  # ITSx's profile sets of the genome's lineage (genomes.jobs)
    rows = rrna.extract_genome(path, barrnap, itsx, threads, sets)
    if job.get("rdna_unit", "-") != "-" and not any(r["kind"] == "rDNA" for r in rows):
        unit = species.unit_fasta(job["rdna_unit"], os.path.join(out_folder, job["rdna_unit"] + ".fna"))
        if unit:
            rows += [dict(r, contig=job["rdna_unit"])
                     for r in rrna.extract_genome(unit, barrnap, itsx, threads, sets)]
            os.remove(unit)
    return rrna.save(out_folder, rows)


# --- stages ------------------------------------------------------------------------------------------------------

def plan(opts, src_dir, ncbi):
    """The genome set -> (jobs, GenBank rows)."""
    assemblies = sources.read_assemblies(tables(src_dir, "genbank", opts.groups))
    refseq_rows = sources.read_assemblies(tables(src_dir, "refseq", opts.groups))
    unknown = {r["species_taxid"] for r in assemblies} - set(ncbi.parent) - set(ncbi.merged)
    if unknown:
        say(f"WARNING: {len(unknown)} species of the assembly tables are not in the taxdump "
            f"(e.g. {sorted(unknown)[:3]}; "
            "a taxdump older than the tables?): left out (selection.tsv: not in the taxdump)")
    if quality.paths(src_dir):
        say(f"NCBI's FCS-GX and ANI reports: {quality.annotate(assemblies, refseq_rows, src_dir)} assemblies flagged")
    else:
        say("WARNING: no NCBI FCS-GX or ANI reports (--stage fetch fetches them): genomes ranked without them")
    no_assembly = genomes.no_assembly_genomes(NO_ASSEMBLY, os.path.join(opts.work, "no_assembly"), ncbi)
    # the genomes NCBI serves no FASTA of (the fetch stage's notes, since 2026-11-14): their species' next assembly
    unavailable = genomes.read_unavailable(opts.work)
    if unavailable:
        say(f"{len(unavailable)} assemblies NCBI serves no genome of (WORK/{genomes.UNAVAILABLE}; e.g. "
            f"{sorted(unavailable)[:3]}): their species take their next assembly")
    job_map = genomes.jobs(ncbi, assemblies, refseq_rows, species.eukaryotes(species.read_table()), opts.inside,
                           no_assembly, unavailable)
    # TOGA2's genomes of the vertebrate species NCBI has none of (DNA Zoo's, Bat1K's), with their gene models, and in
    # place of NCBI's where far more contiguous and as long
    toga2 = annotation.read_toga2(src_dir)
    job_map.update(genomes.toga2_jobs(ncbi, toga2, job_map, opts.inside, opts.groups))
    sizes_dir = os.path.join(src_dir, annotation.INDEX_DIR, "assembly_sizes")

    def kept(url, name):  # a small file of the genome comparison, kept in SRC (the fetch stage's: every stage the same)
        path = os.path.join(sizes_dir, name)
        if url and not os.path.isfile(path) and "fetch" in opts.stages:
            os.makedirs(sizes_dir, exist_ok=True)
            util.fetch_file(url, path, gzip_check=False)
        return path
    swaps = genomes.prefer_toga2(
        ncbi, toga2, job_map, lambda j: genomes.assembly_stats(kept(genomes.stats_url(j), f"{j['fetch']}.stats.txt")),
        lambda r: genomes.total_length(kept(genomes.chrom_sizes_url(r), f"{r['accession']}.chrom.sizes")))
    for old, new in swaps.items():
        del job_map[old]
        job_map[new["accession"]] = new
    if swaps:
        say(f"TOGA2: {len(swaps)} species' genomes TOGA2's in place of NCBI's (contig N50 {genomes.TOGA2_BETTER:g} "
            f"times or more, {genomes.TOGA2_LENGTH:.0%} of its length or more)")
    tsa_rows = []
    if not getattr(opts, "no_tsa", False):  # since 2026-11-07: transcriptomes of the species with no genome
        tsa_rows = genomes.read_tsa(genomes.tsa_path(src_dir))
        tsa = genomes.tsa_jobs(ncbi, tsa_rows, job_map, opts.inside)
        job_map.update(tsa)
        if tsa:
            say(f"TSA: {len(tsa)} species without a genome have a transcriptome (ENA's TSA sets)")
    say(f"genome set: {len(job_map)} genomes ({dict(genomes.why_counts(job_map.values()))}); "
        f"{sum(j['size'] or 0 for j in job_map.values()) / 1e9:.0f} Gb")
    # the crossed species every source of genomes left out (since 2026-12-09; ncbi.crossed): the package stage's
    # metadata/species_dropped.tsv (dropped.py)
    opts.crossed = dropped_mod.crossed_species(ncbi, assemblies, toga2, tsa_rows, no_assembly, opts.inside)
    if opts.crossed:
        kinds = collections.Counter(ncbi.is_crossed(sp) for sp in opts.crossed)
        say(f"genome set: {len(opts.crossed):,} crossed species left out ({dict(kinds)}; e.g. "
            f"{'; '.join(ncbi.name.get(sp, str(sp)) for sp in sorted(opts.crossed)[:3])})")
    # a species' genome another assembly takes the place of (TOGA2's; NCBI's newer, after --refresh): its file
    # deleted once the new one is done, with --keep_gb (drop_superseded)
    changed = genomes.supersede(opts.work, job_map)
    if changed:
        say(f"genome set: {len(changed)} species' genomes changed since the last plan (e.g. {changed[:3]}); the old "
            "files are deleted once the new ones are done" + ("" if opts.keep_gb is not None else " (with --keep_gb)"))
    others = annotation.assign(job_map, annotation.read_index(src_dir), veupathdb=bool(opts.veupathdb_key))
    say(f"gene models: {sum(1 for j in job_map.values() if annotation.gff_url(j)):,} genomes may have NCBI's, "
        f"{others:,} VEuPathDB's, Ensembl's or TOGA2's (annotation.py"
        f"{'' if opts.veupathdb_key else '; no VEuPathDB API key: none of its'})")
    return job_map, assemblies


def loci_of(opts, src_dir):
    """The BUSCOs called: every one of the dataset (since 2026-11-05: the user picks among them, protal its euk30),
    or --loci's: a build stops where none of them is the dataset's, and says which are not (until 2026-11-06 a file of
    another dataset's ids gave a package of no BUSCOs)."""
    every = odb_mod.all_loci(odb_mod.folder_of(src_dir))
    if not opts.loci:
        return every
    with open(opts.loci) as fh:
        wanted = {line.split("\t")[0].strip() for line in fh if line.strip() and not line.startswith(("#", "locus"))}
    unknown = sorted(wanted - set(every))
    if len(unknown) == len(wanted):
        sys.exit(f"--loci {opts.loci}: none of its {len(wanted)} BUSCOs is in {odb_mod.LINEAGE} (e.g. {unknown[:3]})")
    if unknown and not getattr(opts, "loci_said", False):
        say(f"WARNING: --loci: {len(unknown)} of its BUSCOs are not in {odb_mod.LINEAGE}, left out: {unknown[:5]}")
        opts.loci_said = True
    return [locus for locus in every if locus in wanted]


def markers_of(opts, src_dir):
    """Eukore's own marker dataset (markers.py; since 2026-11-07), or None (--no_markers, or not built: the process
    stage builds it, since 2026-11-11; the fetch stage until then)."""
    return None if getattr(opts, "no_markers", False) else markers_mod.ready(src_dir)


def called_loci(opts, src_dir, unbuilt=False):
    """The loci called: the BUSCOs (loci_of) and the markers, as every stage counts a genome done for them (since
    2026-11-08: the fetch stage and the package's warning counted the BUSCOs alone, so that a genome pruned before the
    markers came was never fetched again for them). unbuilt (the fetch stage's): data/markers.tsv's markers where the
    set is not built from it yet (since 2026-11-11 the process stage builds it after the fetch)."""
    marker_folder = markers_of(opts, src_dir)
    if marker_folder:
        return loci_of(opts, src_dir) + odb_mod.all_loci(marker_folder)
    if unbuilt and not getattr(opts, "no_markers", False):
        return loci_of(opts, src_dir) + [m["locus"] for m in markers_mod.read_table()]
    return loci_of(opts, src_dir)


def queries_of(opts):
    """Eukore's own query proteins (tiers.query_proteins, the last package's; since 2026-11-14) -> (path, digest), or
    (None, None) without them or with --no_eukore_queries."""
    path = os.path.join(opts.work, tiers_mod.QUERIES)
    if getattr(opts, "no_eukore_queries", False) or not os.path.isfile(path):
        return None, None
    try:
        with open(os.path.join(opts.work, tiers_mod.QUERIES_STATE)) as fh:
            return path, json.load(fh).get("digest")
    except (OSError, ValueError):
        return path, util.md5(path)


def query_reruns(opts, ncbi, job_map):
    """The genomes of the groups Eukore's own queries serve (their state's `groups`): a done one run without them is
    run again where its genome is here (plan_of)."""
    path, _digest = queries_of(opts)
    if not path:
        return set()
    try:
        with open(os.path.join(opts.work, tiers_mod.QUERIES_STATE)) as fh:
            served = set(json.load(fh).get("groups") or ())
    except (OSError, ValueError):
        return set()
    out = {a for a, j in job_map.items() if j["why"][0] in ("ncbi", "model", "toga2", "tsa")
           and groups_mod.group_of(ncbi, int(j["species_taxid"])) in served}
    if out:
        say(f"Eukore's own queries ({path}): {len(out):,} genomes of {', '.join(sorted(served))} take them; a done one "
            "run without them is run again where its genome is here")
    return out


def write_queries(opts, ncbi, collected, kinds):
    """Eukore's own query proteins (tiers.query_proteins) of the package's copies into WORK/eukore_queries.faa.gz and
    their state (digest, groups), for the next build's genomes."""
    reps = {a: g for a, g in collected["genomes"].items() if g["representative"] == "t"}
    statuses = collections.defaultdict(dict)
    for r in collected["copy_rows"]:
        if r["locus"] not in kinds:
            statuses[r["accession"]][r["locus"]] = r["status"]
    busco = set().union(*(g.get("_searched") or () for g in reps.values())) - set(kinds)
    group_of = {a: groups_mod.group_of(ncbi, int(g["species_taxid"])) for a, g in reps.items()}
    served = tiers_mod.query_groups(reps, statuses, group_of, busco)

    def genus_of(sp):
        return ncbi.rank_ids(sp).get("genus", sp)
    rows = tiers_mod.query_proteins(collected["copy_rows"], collected["proteins"], reps, set(served), group_of,
                                    genus_of, kinds)
    if not rows:
        return
    path = os.path.join(opts.work, tiers_mod.QUERIES)
    with gzip.open(util.part_of(path), "wt") as fh:
        fh.writelines(f">{n}\n{s}\n" for n, s in rows)
    digest = hashlib.md5("".join(f"{n}\t{s}\n" for n, s in rows).encode()).hexdigest()[:12]
    with open(util.part_of(os.path.join(opts.work, tiers_mod.QUERIES_STATE)), "w", newline="\n") as fh:
        json.dump({"digest": digest, "groups": served, "proteins": len(rows)}, fh, indent=1)
    os.replace(util.part_of(path), path)
    os.replace(util.part_of(os.path.join(opts.work, tiers_mod.QUERIES_STATE)),
               os.path.join(opts.work, tiers_mod.QUERIES_STATE))
    say(f"Eukore's own queries: {len(rows):,} proteins of {', '.join(served)} into {path} (the next build's genomes "
        "of those groups take them)")


def odb_of(opts, src_dir):
    """The loci called (called_loci), in one dataset object (with Eukore's own queries: queries_of)."""
    marker_folder = markers_of(opts, src_dir)
    return odb_mod.Odb(odb_mod.folder_of(src_dir), called_loci(opts, src_dir), [marker_folder] if marker_folder else [],
                       queries_of(opts)[0])


def loci_items(opts, src_dir):
    """The loci called as package.write takes them: locus, its name, cutoff, the HMM's length, and its set (busco, or
    markers: Eukore's own, since 2026-11-07)."""
    odb = odb_of(opts, src_dir)
    return [dict(locus=l, name=odb.names.get(l, "-"), cutoff=odb.cutoff[l], hmm_length=odb.length[l],
                 set="markers" if l in odb.markers else "busco") for l in odb.loci]


def settings_of(opts, src_dir, ncbi, staged_only):
    folder = odb_mod.folder_of(src_dir)
    odb = odb_of(opts, src_dir)
    hmm_db = odb.hmm_db(os.path.join(opts.work, f"loci_{odb.digest()}.hmm"))  # a new locus or decoy: a new file
    tiara = None if opts.no_tiara else shutil.which(opts.tiara)
    return dict(work=opts.work, genomes=opts.genomes, miniprot=opts.miniprot, hmmsearch=opts.hmmsearch,
                threads=opts.threads_per_genome, staged_only=staged_only, odb=folder, loci=odb.loci, hmm_db=hmm_db,
                markers=markers_of(opts, src_dir),
                odb_lineages=odb_mod.species_lineages(odb, ncbi), odb_own=odb_mod.own_taxids(odb, ncbi), tiara=tiara,
                # the clade hold-out (since 2026-11-09): the dataset species' ranks, the ranks left out in turn
                odb_ranks={t: {r: x for r, x in ncbi.rank_ids(t).items() if r in genomes.DEPTH_RANKS}
                           for t in odb.species()},
                held_out_ranks=opts.held_out_ranks,
                rescue=not opts.no_rescue and bool(shutil.which("esl-translate")),
                esl_translate=shutil.which("esl-translate"), sourmash=sourmash_of(opts),
                veupathdb_key=opts.veupathdb_key, vsearch=shutil.which("vsearch"), scratch=opts.scratch,
                pack=not opts.done_folders,  # a genome's results one file (store.py; since 2026-11-10)
                tsa_rrna=not opts.no_tsa_rrna,  # a transcriptome's rRNA extracted too (since 2026-11-14)
                # Eukore's own query proteins and their digest (since 2026-11-14; done.json `queries`)
                queries=queries_of(opts)[0], queries_digest=queries_of(opts)[1],
                rrna=functools.partial(rrna_hook, barrnap=shutil.which("barrnap"), itsx=shutil.which("ITSx"),
                                       threads=opts.threads_per_genome) if shutil.which("barrnap") else None)


def sourmash_of(opts):
    """sourmash, which sketches each genome (metadata.SKETCH), or None (--no_sketches, or not on the PATH)."""
    return None if opts.no_sketches else shutil.which(opts.sourmash)


def describe_pass(opts, job_map):
    """The metadata of each done genome still on disk that lacks it (metadata.py: a genome run before 2026-11-07, or
    whose measure failed), before the prune deletes the genomes -> how many were described, failed. Each under its
    genome's claim (describe_one; since 2026-11-10), so that several builds on a WORK (a SLURM array's tasks, after
    their genomes) share them out."""
    sourmash = sourmash_of(opts)
    todo = []
    # the done genomes read by threads at once (genomes.prefetch), the genome's file looked for last, where its
    # metadata is missing (since 2026-11-11: each genome's reads one after another, the genome's file first)
    with genomes.cached_summaries():
        genomes.prefetch(opts.work, job_map)
        for acc, j in sorted(job_map.items()):
            folder, path = genomes.done_dir(opts.work, acc), genomes.genome_file(opts.genomes, acc)
            if not j.get("path") and genomes.is_done(opts.work, acc) \
                    and metadata_mod.missing(folder, sourmash, genomes.names_of(opts.work, acc)) \
                    and os.path.isfile(path):
                fetched = genomes.file_assembly(path, j, genomes.done_summary(opts.work, acc))
                todo.append((acc, path, opts.work, fetched, sourmash))
    if not todo:
        return 0, 0
    say(f"assembly metadata: {len(todo)} genomes to describe" + ("" if sourmash else " (no sourmash: no sketches)"))
    failed = []
    # every --report_minutes (until 2026-11-08 at each 5% of the genomes: hours apart, or minutes)
    progress = progress_of(opts, "genomes described", [job_map[t[0]].get("size") or 0 for t in todo])
    # a genome's scan on one core and its sketch (sourmash) on another: -t / 2 at once (until 2026-11-08 -j, -t / 4)
    workers = max(1, opts.threads // (2 if sourmash else 1))
    with util.process_pool(workers) as pool:
        for acc, why in util.unordered(pool, describe_one, todo, progress,
                                       lambda: running(opts, progress, workers)):
            if why:
                failed.append((acc, why))
            progress.step(job_map[acc].get("size") or 0, failed=bool(why),
                          note=f" (e.g. {failed[0]})" if failed else "")
    return len(todo) - len(failed), len(failed)


def describe_one(args):
    """A pool's task: (accession, genome path, WORK, fetched accession, sourmash) -> (accession, why it failed or
    None): the genome's metadata it lacks (metadata.describe) made in a temporary folder and put with its results
    (store.put: a folder's or a packed genome's), under its claim. A genome another build holds is left to it; what
    is missing is looked at once the genome is claimed (another build's task may have made it since the plan)."""
    acc, path, work, fetched, sourmash = args
    folder = genomes.done_dir(work, acc)
    try:
        with genomes.claimed(work, acc) as held:
            want = metadata_mod.missing(folder, sourmash) if held else None
            if not want:
                return acc, None
            with tempfile.TemporaryDirectory() as tmp:
                why = metadata_mod.describe(path, tmp, acc, fetched, sourmash, want)
                made = {n: os.path.join(tmp, n) for n in os.listdir(tmp) if not n.startswith(".")}
                if made:
                    store.put(folder, made)
            return acc, why
    except Exception as e:  # noqa: BLE001  a genome's failure, never the pool's
        return acc, f"metadata: {type(e).__name__}: {e}"


def pack_pass(opts):
    """The done folders of the WORK packed, each into its one file (store.pack; since 2026-11-10: a build before then
    left a folder of 8-14 small files a genome), unless --done_folders. Safe beside other builds: a pack and a change
    of one genome wait for each other, the readers take both forms. In a random order, so that several builds'
    passes (a SLURM array's tasks) seldom meet at one genome."""
    if opts.done_folders:
        return
    folders = store.unpacked(os.path.join(opts.work, "done"))
    if not folders:
        return
    say(f"done folders: {len(folders):,} to pack, each into one file (WORK/done/<accession>.zip)")
    random.shuffle(folders)
    failed = []

    def pack(folder):
        try:
            store.pack(folder)
        except OSError as e:
            failed.append((os.path.basename(folder), str(e)[:100]))
    with concurrent.futures.ThreadPoolExecutor(max(1, min(PACK_THREADS, opts.threads))) as pool:
        list(pool.map(pack, folders))
    store.close()
    say(f"  {len(folders) - len(failed):,} packed"
        + (f", {len(failed):,} failed (left as folders, read as before; e.g. {failed[:2]})" if failed else ""))


def screen_of(opts, src_dir, stages):
    """The prokaryote screen's index (prokaryote_screen.index; since 2026-11-28) -> its state, or None where the
    copies are not screened (--no_prokaryote_screen, no GTDB sketches fetched, no sourmash)."""
    if opts.no_prokaryote_screen:
        return None
    if not prokaryote_screen.has_sources(src_dir):
        say(f"WARNING: no GTDB sketches in {prokaryote_screen.folder_of(src_dir)} (--stage fetch fetches them): the "
            "copies' windows not screened for prokaryotes (busco/copies.tsv's prokaryote -)")
        return None
    import importlib.util  # noqa: PLC0415
    if importlib.util.find_spec("sourmash") is None:
        say("WARNING: no sourmash module (envs/eukore.yaml's): the copies' windows not screened for prokaryotes")
        return None
    with timed(stages, "prokaryote screen's index", opts):
        return prokaryote_screen.index(src_dir, opts.threads, say)


def pairs_of(opts, src_dir, ncbi, collected, tree=None):
    """The species pairs' rows (species_pairs.py; since 2026-11-28) of the checks' identities: their genomes'
    sketches, Open Tree's taxonomy (SOURCES' labels folder) and EUKARYOME's (tree: a species placed by its name or a
    synonym) said beside them."""
    genomes_ = collected["genomes"]
    rows = species_pairs.rows_of(collected["pair_identities"].pairs(), collected["pair_loci"] or {})
    info = {int(g["species_taxid"]): dict(accession=a, name=g.get("organism"), tier=g.get("tier"),
                                          type_material=g.get("type_material"), loci=g.get("loci"))
            for a, g in genomes_.items() if g.get("representative") == "t"}
    taxids = {r[k] for r in rows for k in ("taxid_a", "taxid_b")}
    ott_path = os.path.join(labels.folder_of(src_dir), labels.OTT_FILE)
    ott = species_pairs.read_ott(ott_path, taxids, {ncbi.name.get(t, "") for t in taxids}) if rows else None

    def eukaryome_of(sp):  # by its name or a synonym alone, nothing added to the tree nor counted (as learn reads it)
        if tree is None or ncbi.rank.get(sp) != "species":
            return None
        node, how = tree._by_name(ncbi, sp, sp, True, tree.ncbi_names(ncbi, sp), add=False)
        return tree.text(node) if node and how in ("species", "synonym") else None
    return species_pairs.annotate(rows, ncbi, info, species_pairs.sketch_reader(opts.work), ott, eukaryome_of, say,
                                  threads=opts.threads)


def amend_stage(opts):
    """--stage amend (since 2026-11-28; eukore/amend.py): with --amend_fetch the genomes the finished package's protal
    sketch takes that are not on disk fetched, alone (a node with internet); else the package given protal's sketch
    (--protal), the copies' prokaryote screen and the species pairs in place, its manifest written anew, the genomes
    cut back to --keep_gb where given, then OUT/release/ again (unless --no_release)."""
    package_dir = os.path.join(opts.out, f"Eukore_{opts.version}")
    if package.read(package_dir) is None:
        sys.exit(f"--stage amend: {package_dir}: no finished package (no {package.MANIFEST})")
    if opts.amend_fetch:  # a download node's job: GTDB's sketches (the screen's) and the sketch's genomes
        if not opts.no_prokaryote_screen:
            try:
                prokaryote_screen.fetch(opts.sources, sources.download, say)
            except OSError as e:
                say(f"WARNING: GTDB's sketches not fetched ({e}): the amendment screens no copy")
        fetched, failed = amend_mod.fetch_missing(package_dir, opts.genomes, max(1, opts.downloads), opts.scratch, say)
        say(f"amend: {fetched:,} genomes fetched into {opts.genomes}" + (f", {len(failed):,} failed" if failed else ""))
        return 0
    try:
        ncbi = ncbi_mod.Ncbi(os.path.join(opts.sources, "taxdump.tar.gz"))
    except FileNotFoundError:
        sys.exit(f"--stage amend: no taxdump.tar.gz in {opts.sources} (--sources)")
    binary = None
    if opts.protal:
        binary = shutil.which(opts.protal)
        if not binary:
            sys.exit(f"--stage amend: --protal {opts.protal}: no such program")
    if not opts.no_prokaryote_screen and not prokaryote_screen.has_sources(opts.sources):
        say(f"WARNING: no GTDB sketches in {prokaryote_screen.folder_of(opts.sources)}: --stage fetch fetches them "
            "(or put prokaryote_screen.RELEASES' sketches there; tools/gtdb_sketches.sh makes a release's sourmash "
            "does not serve); the copies are not screened")
    started = time.time()
    amend_mod.run(package_dir, opts.work, opts.sources, ncbi, opts.genomes, binary,
                  dict(kmers=opts.protal_sketch_kmers, mb=opts.protal_sketch_mb, exponent=opts.protal_sketch_exponent),
                  opts.threads, os.path.join(labels.folder_of(opts.sources), labels.OTT_FILE),
                  no_screen=opts.no_prokaryote_screen, no_pairs=opts.no_species_pairs, log=say, memory=opts.memory)
    say(f"amend: {package_dir} amended in {util.duration(time.time() - started)}: {package.check(package_dir) or 'whole'}")
    if opts.keep_gb is not None:  # the genomes fetched again for the sketch cut back as the package stage cuts them
        firsts = {a for r in species.read_table() for a in species.accessions(r)}
        with genomes.cached_summaries():
            rows_kept = genomes.prune(opts.genomes, opts.work, opts.keep_gb * 1e9, set(), firsts)
        say(f"genomes kept in {opts.genomes}: {sum(s for _a, s, st in rows_kept if st != 'deleted') / 1e9:.1f} GB "
            f"(--keep_gb {opts.keep_gb:g}), {sum(st == 'deleted' for *_x, st in rows_kept)} deleted")
    if not opts.no_release:
        release_mod.write(package_dir, os.path.join(opts.out, "release"), say, threads=opts.threads)
    return 0


def protal_binary(opts):
    """--protal's program, or None where none is to be made (said)."""
    if not getattr(opts, "protal", None):
        say(f"protal sketch: none made (no --protal): the package holds no {protal_sketch.IN_PACKAGE}")
        return None
    binary = shutil.which(opts.protal)
    if not binary:
        say(f"WARNING: --protal {opts.protal}: no such program: no protal sketch in the package")
    return binary


def sketch_inputs(opts, binary, genomes_, dropped, screen_state):
    """What protal's sketch is made of (sketch_made), as JSON holds it: the binary, the entries' options, the table's
    rows and the representatives without a genome file (protal_sketch.table_rows of package.collect's genomes, the
    panel's set, and its dropped), whether the contigs are screened (screen_state: the prokaryote screen's index), and
    whether by their marker proteins too (since 2026-12-20: the prokaryote screen on, not --no_marker_screen)."""
    genome_file = functools.partial(genomes.genome_file, os.path.abspath(opts.genomes))
    rows, missing = protal_sketch.table_rows(genomes_, genome_file, dropped)
    return dict(binary=binary, kmers=opts.protal_sketch_kmers, mb=opts.protal_sketch_mb,
                exponent=opts.protal_sketch_exponent, rows=[list(r) for r in rows], missing=missing,
                screen=bool(screen_state),
                markers=not getattr(opts, "no_prokaryote_screen", False) and not getattr(opts, "no_marker_screen", False))


def sketch_made(opts, inputs, stages, share=None, marker_share=None):
    """protal's sketch of inputs (sketch_inputs') in WORK/protal_sketch/, the contigs of its genomes screened first
    where inputs say so (each genome's screen kept in WORK/prokaryote_contigs; share: shared_pass' or
    pass_only's, the genomes shared with the helper nodes), since 2026-12-20 by their marker proteins too (each
    genome's hits kept in WORK/prokaryote_markers; marker_share: its batches shared so) -> (the sketch's path or None,
    the manifest's inputs.protal_sketch or None, the contigs' screen: ContigScreen, or None where neither rule ran).
    The final job's step and the sketch job's (--stage sketch): what one made the other finds kept. A failure is
    said, never raised."""
    rows = [tuple(r) for r in inputs["rows"]]
    accessions = [a for _k, a, _p in rows]
    contig_rows = found = marker_state = None
    if inputs["screen"]:
        with timed(stages, "prokaryote contig screen", opts):
            try:
                # shared with the helper nodes (--qc_helpers; since 2026-12-09), each genome under its claim
                contig_rows = prokaryote_screen.screen_all_contigs(
                    opts.work, [(a, p) for _k, a, p in rows], opts.sources, opts.threads, say, share=share)
            except (Exception, util.WorkerDied) as e:  # noqa: BLE001  the sketch is made without it
                say(f"WARNING: prokaryote contig screen failed ({type(e).__name__}: {e}): protal's sketch made "
                    "without its contigs left out")
                contig_rows = None
    else:
        say("prokaryote contigs: no prokaryote screen (--no_prokaryote_screen, no GTDB sketches or no sourmash): "
            "protal's sketch made without its contigs left out")
    if inputs.get("markers"):
        with timed(stages, "prokaryote marker screen", opts):
            try:
                # its batches shared with the helper nodes (a batch at a time on each), each under its claim
                found, marker_state = prokaryote_markers.screen_all(
                    opts.work, [(a, p) for _k, a, p in rows], opts.sources, opts.threads, say, share=marker_share)
                if found is None:
                    say(f"WARNING: prokaryote markers: no marker screen ({marker_state}): the contigs judged by "
                        "the k-mer rule alone")
                    marker_state = None
            except (Exception, util.WorkerDied) as e:  # noqa: BLE001  the sketch is made without it
                say(f"WARNING: prokaryote marker screen failed ({type(e).__name__}: {e}): the contigs judged by the "
                    "k-mer rule alone")
                found = marker_state = None
    screened = None
    if contig_rows is not None or found is not None:
        merged = prokaryote_markers.merge(
            contig_rows, found, spliced_of=lambda a: prokaryote_screen.spliced_contigs(opts.work, a),
            exempt_of=lambda a: prokaryote_markers.organelle_contigs(opts.work, a), genomes=accessions,
            state=marker_state)
        screened = ContigScreen(merged, prokaryote_markers.screened(accessions, contig_rows is not None, found,
                                                                    marker_state, merged),
                                prokaryote_markers.summary(merged, found, marker_state) if found is not None else None)
        by_rule = collections.Counter(r["rule"] for r in merged if r["flagged"] == "t")
        say(f"prokaryote contigs: {sum(by_rule.values()):,} contigs flagged"
            + (" (" + ", ".join(f"{n:,} by {by}" for by, n in by_rule.most_common()) + ")" if by_rule else ""))
    contigs = prokaryote_screen.flagged_contigs(screened.rows) if screened else None
    with timed(stages, "protal genome sketch", opts):
        try:
            path, about = protal_sketch.build(
                inputs["binary"], None, None, opts.work, inputs["kmers"], inputs["mb"], opts.threads, (), say,
                inputs["exponent"], memory=getattr(opts, "memory", None), contigs=contigs,
                table=(rows, inputs["missing"]))
        except (Exception, util.WorkerDied) as e:  # noqa: BLE001  the package is written without it
            say(f"WARNING: protal sketch failed ({type(e).__name__}: {e}): no protal sketch in the package")
            return None, None, screened
    return path, about, screened


# The contigs' screen of protal's sketch genomes (sketch_made's): the package table's rows (prokaryote_markers.merge:
# both rules' columns), the genomes screened (prokaryote_markers.screened), the marker screen's counts (its summary,
# None where it did not run)
ContigScreen = collections.namedtuple("ContigScreen", "rows screened markers")


def protal_step(opts, collected, stages, screen_state=None, job=None):
    """protal's genome sketch of the package's species (eukore/protal_sketch.py; since 2026-11-19), with --protal,
    before the prune deletes the genomes -> (a package writer putting it in as metadata/protal_sketch.bin, or None;
    the manifest's inputs.protal_sketch, or None where the package holds none; the contigs' screen, ContigScreen, or
    None). Since 2026-12-09 (format 9) the sketch's genomes' contigs are screened against the prokaryote screen's index
    (screen_state: GTDB r226's and r232's representatives; prokaryote_screen.screen_all_contigs) first, since
    2026-12-20 (format 10) by their marker proteins too (prokaryote_markers.screen_all), the flagged contigs left out
    of the sketch whole and listed in metadata/prokaryote_contigs.tsv. job (since 2026-12-09:
    SketchJob, --protal_job): the job of its own that made both meanwhile, waited for here, its results then found
    kept (made here where it failed). A failure is said, never the build's end."""
    binary = protal_binary(opts)
    if not binary:
        return None, None, None
    try:
        inputs = sketch_inputs(opts, binary, collected["genomes"], collected.get("dropped", ()), screen_state)
    except Exception as e:  # noqa: BLE001  the package is written without it
        say(f"WARNING: protal sketch failed ({type(e).__name__}: {e}): no protal sketch in the package")
        return None, None, None
    if job is not None:
        try:
            job.wait()
        except Exception as e:  # noqa: BLE001  cancelled, what it left undone made here
            with contextlib.suppress(OSError):
                subprocess.run(["scancel", job.job], capture_output=True, check=False)
            say(f"WARNING: protal sketch: job {job.job} not waited for ({type(e).__name__}: {e}): cancelled, made "
                "here")
        if job.inputs != inputs:  # the panel's genomes or the options otherwise than the job had them
            say("WARNING: protal sketch: the package's sketch genomes are not those the sketch job took: what differs "
                "is made here")
    path, about, screened = sketch_made(opts, inputs, stages, share=shared_pass(opts, "prokaryote_contigs_pass"),
                                        marker_share=shared_pass(opts, "prokaryote_markers_pass"))
    return (functools.partial(protal_sketch.into_package, path) if path else None), about, screened


SKETCH_JOB_FOLDER = "job"          # WORK/protal_sketch/job/: the final job's request to the sketch job, the job's id
SKETCH_REQUEST, SKETCH_END, SKETCH_ID = "request.json", "end.json", "job.json"  # and its end (SketchJob)
SKETCH_POLL = 60                   # seconds between the final job's looks at the sketch job
SKETCH_HELD = util.RUN_STALE + 2 * util.RUN_BEAT  # seconds the sketch job waits for another's lock (sketch_stage)
SKETCH_LIVE = ("RUNNING", "COMPLETING", "CONFIGURING", "SUSPENDED", "STAGE_OUT", "RESIZING", "UNKNOWN")  # under
# way (squeue's states; UNKNOWN: squeue failed, asked again); PENDING: not started; any other: ended


class SketchJob:
    """protal's sketch and its contig screen made by a SLURM job of its own (--protal_job; since 2026-12-09), started
    once the BUSCO checks and the panel's assemblies are read, so that both run beside the final job's rRNA,
    organelle and species steps rather than after them: the 2026-11-17 final job's 9.5 hours, then for all
    eukaryotes ~300 core-hours of contig screen and the sketch's ~10 hours (DB0.5: two rounds over 6.2 TB of
    genomes). The request (sketch_inputs, a token) in WORK/protal_sketch/job/request.json; the job (`eukore.sh
    sketch`: --stage sketch) writes end.json with the token at its end; the final job's protal_step waits for it
    there, then finds the job's contig screen and sketch kept. A job not started by then (pending) is cancelled and
    the sketch made here, as is one gone without its end. A rerun's final job takes over a job still under way on the
    same request; on another request it is cancelled and submitted anew."""

    def __init__(self, opts, inputs, job, token):
        self.opts, self.inputs, self.job, self.token = opts, inputs, job, token
        self.folder = sketch_job_folder(opts.work)

    @classmethod
    def start(cls, opts, inputs):
        """The job submitted by --protal_job's command (its stdout's last line the job's id) -> a SketchJob, or None
        where it was not (said: the sketch made in the final job)."""
        folder = sketch_job_folder(opts.work)
        os.makedirs(folder, exist_ok=True)
        old = str((json_of(os.path.join(folder, SKETCH_ID)) or {}).get("job") or "")
        request = os.path.join(folder, SKETCH_REQUEST)
        if old and slurm_state(old) in (*SKETCH_LIVE, "PENDING"):
            asked = json_of(request) or {}
            if asked.get("inputs") == inputs:  # a rerun's: the job still under way on this request taken over
                say(f"protal sketch: job {old} (an earlier final job's) still makes it, of these genomes: waited for")
                return cls(opts, inputs, old, asked.get("token"))
            subprocess.run(["scancel", old], capture_output=True, check=False)
            say(f"protal sketch: job {old} cancelled (an earlier final job's, of other genomes)")
        token = f"{socket.gethostname()}:{os.getpid()}:{time.time():.0f}"
        with contextlib.suppress(FileNotFoundError):
            os.remove(os.path.join(folder, SKETCH_END))
        json_into(request, dict(token=token, inputs=inputs, helpers=bool(getattr(opts, "qc_helpers", None))))
        env = {k: v for k, v in os.environ.items() if k != "TMPDIR"}  # the job's node takes its own (HelperPool)
        try:
            run = subprocess.run(shlex.split(opts.protal_job), capture_output=True, text=True, timeout=300,
                                 check=False, env=env)
            why = f"exit {run.returncode}: {submit_error(run.stderr)}" if run.returncode else None
        except (OSError, subprocess.SubprocessError) as e:
            run, why = None, f"{type(e).__name__}: {e}"
        job = "" if why else (run.stdout.strip().splitlines() or [""])[-1].strip()
        if not why and not (job.isdigit() and shutil.which("squeue")):
            why = f"no SLURM job's id (its last line: {job!r}) or no squeue"
        if why:
            say(f"WARNING: the sketch job was not submitted ({why}): protal's sketch made in this job, after its other "
                "steps")
            return None
        json_into(os.path.join(folder, SKETCH_ID), dict(job=job))
        say(f"protal sketch: job {job} screens the contigs of {len(inputs['rows']):,} genomes and makes the sketch "
            f"meanwhile ({opts.protal_job}; its request {request})")
        return cls(opts, inputs, job, token)

    def ended(self):
        """The job's end.json, where it is this request's."""
        got = json_of(os.path.join(self.folder, SKETCH_END)) or {}
        return got if got.get("token") == self.token else None

    def wait(self):
        """Until the job has ended: its end.json, else gone from squeue, else cancelled while still pending (the
        sketch then made by this job)."""
        started, said = time.time(), time.time()
        while True:
            end = self.ended()
            if end:
                say(f"protal sketch: job {self.job} ended ({end.get('state')}; waited "
                    f"{util.duration(time.time() - started)})")
                return end
            state = slurm_state(self.job)
            if state not in (*SKETCH_LIVE, "PENDING") and not self.ended():
                say(f"WARNING: protal sketch: job {self.job} ended without its end ({state or 'gone'}; its log: "
                    f"sketch.{self.job}.*): what it left undone is made here")
                return None
            if state == "PENDING":
                subprocess.run(["scancel", self.job], capture_output=True, check=False)
                say(f"protal sketch: job {self.job} still pending: cancelled, the sketch made here")
                return None
            if time.time() - said >= 60 * self.opts.report_minutes:
                said = time.time()
                say(f"protal sketch: waiting for job {self.job} ({state}; {util.duration(time.time() - started)} so "
                    "far)")
            time.sleep(SKETCH_POLL)


def sketch_job_folder(work):
    return os.path.join(work, protal_sketch.FOLDER, SKETCH_JOB_FOLDER)


def json_of(path):
    """A JSON file's value, or None where it is not there or not whole."""
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def json_into(path, value):
    """value written as path's JSON, whole (its partial name, then renamed)."""
    with open(util.part_of(path), "w", newline="\n") as fh:
        json.dump(value, fh, indent=1)
    os.replace(util.part_of(path), path)


def slurm_states(job):
    """A SLURM job's state as squeue says it (PENDING, RUNNING, COMPLETED, ...), of an array each of its tasks' -> a
    list, empty where squeue no longer lists it; UNKNOWN where squeue failed otherwise (the controller busy: asked
    again)."""
    if not (job and job.isdigit() and shutil.which("squeue")):
        return []
    try:
        run = subprocess.run(["squeue", "-h", "-j", job, "-o", "%T"], capture_output=True, text=True, check=False,
                             timeout=120)
    except (OSError, subprocess.SubprocessError):
        return ["UNKNOWN"]
    if run.returncode and "invalid job id" not in (run.stderr or "").lower():
        return ["UNKNOWN"]
    return [s.strip() for s in run.stdout.splitlines() if s.strip()] if run.returncode == 0 else []


def slurm_state(job):
    """The state of a SLURM job that is no array (slurm_states), None where squeue no longer lists it."""
    return next(iter(slurm_states(job)), None)


def sketch_stage(opts):
    """--stage sketch (since 2026-12-09; tools/eukore.sh sketch, which the final job's --protal_job submits): protal's
    sketch and its contig screen of the final job's request (WORK/protal_sketch/job/request.json), its end written
    as end.json with the request's token, however it ends."""
    folder = sketch_job_folder(opts.work)
    asked = json_of(os.path.join(folder, SKETCH_REQUEST))
    if not asked or "inputs" not in asked:
        sys.exit(f"--stage sketch: no request in {folder} (the final job writes it with --protal_job)")
    end = dict(token=asked.get("token"), state="failed", host=socket.gethostname(),
               job=os.environ.get("SLURM_JOB_ID"))
    try:
        with contextlib.ExitStack() as held:
            # a cancelled or requeued sketch job's lock (another node's) reads as held until util.RUN_STALE after its
            # last touch: waited for (since 2026-12-23: this job then ended at once, both screens and the sketch left
            # to the final job)
            until = time.time() + SKETCH_HELD
            while True:
                try:
                    held.enter_context(util.single_run(opts.work, "sketch"))
                    break
                except util.RunHeld as e:
                    if time.time() > until:
                        raise
                    say(f"--stage sketch: {e}: waited for, {util.duration(until - time.time())} at most")
                    time.sleep(SKETCH_POLL)
            stages = []
            # the genomes shared with the final job's helper array where it has one (they take a pass' tasks when no
            # search waits), none started here
            share = pass_only(opts.work, "prokaryote_contigs_pass") if asked.get("helpers") else None
            marker_share = pass_only(opts.work, "prokaryote_markers_pass") if asked.get("helpers") else None
            path, about, screened = sketch_made(opts, asked["inputs"], stages, share=share, marker_share=marker_share)
            end.update(state="made" if path else "none", about=about, sketch=path,
                       contig_rows=None if screened is None else len(screened.rows),
                       steps={name: round(seconds) for name, seconds in stages})
    except util.RunHeld as e:
        end.update(why=str(e))
        say(f"--stage sketch: {e}")
    finally:
        json_into(os.path.join(folder, SKETCH_END), end)
    say(f"protal sketch: {end['state']} ({os.path.join(folder, SKETCH_END)})")
    return 0 if end["state"] != "failed" else 1


def species_merge_step(opts, job_map, ncbi, stages):
    """The same-species merge (eukore/same_species.py; since 2026-11-20): within each genus, the species' genomes
    compared by their sourmash sketches, an isolate-named species whose genome is a named species' merged into it,
    named pairs and hybrids written to review -> same_species.Merges (False where nothing is merged). Nothing compared
    with --no_species_merge, nor without sketches (--no_sketches, or no sourmash: the genomes were not sketched, or not
    all of them): the package's species as NCBI files them, said so."""
    if getattr(opts, "no_species_merge", False):
        say("same-species merge: none (--no_species_merge): every NCBI species its own")
        return same_species.off("off (--no_species_merge)")
    if not sourmash_of(opts):
        say("same-species merge: none: no sourmash sketches of the genomes to compare them by (--no_sketches, or no "
            "sourmash); every NCBI species its own")
        return same_species.off("no sketches (--no_sketches, or no sourmash)")
    with timed(stages, "same-species merge", opts):
        return same_species.find(job_map, ncbi, opts.work, opts.threads, log=say)


def drop_superseded(opts, job_map):
    """The genome files another assembly took the place of, deleted once it is done (genomes.drop_superseded); kept
    without --keep_gb."""
    if opts.keep_gb is None:
        return
    gone = genomes.drop_superseded(opts.genomes, opts.work, job_map)
    if gone:
        say(f"{len(gone)} superseded genomes deleted, their replacements done (e.g. {gone[:3]})")


def run_one(item):
    """genomes.run in a worker, any error the genome's failure (until 2026-11-06 an error genomes.run did not expect,
    such as a FASTA header not UTF-8, stopped the pool and every other genome, on every rerun)."""
    try:
        return genomes.run(item)
    except Exception as e:  # noqa: BLE001
        return item[0]["accession"], None, f"{type(e).__name__}: {e}"


def genome_size(opts, job):
    """A genome's bases: its plan's size, else its file's (TOGA2's have none in the plan), else 0."""
    path = job.get("path") or genomes.genome_file(opts.genomes, job["accession"])
    return job.get("size") or (os.path.getsize(path) / placement.GZIP_BYTES_PER_BASE if os.path.isfile(path) else 0)


def genomes_to_run(opts, job_map, settings, share=None):
    """The jobs of job_map to run, each with its settings -> ([(job, settings)], how many again for gene models).
    share: the plan's name among a SLURM array's tasks, made by one of them for all (shared_plan)."""
    plan = shared_plan(opts, share, lambda: plan_of(opts, job_map, settings)) if share \
        else plan_of(opts, job_map, settings)
    return [(dict(job_map[a], done_stamp=stamp, **({"rerun": rerun} if rerun else {})), settings)
            for a, stamp, rerun in plan["rows"] if a in job_map], plan["again"]


def plan_of(opts, job_map, settings):
    """genomes_to_run's plan, as JSON can hold it -> {"rows": [[accession, its done_stamp, "annotation" or None]],
    "again": how many again for gene models}."""
    # a done genome of a BUSCO dataset species without its held-out calls (run before 2026-11-06) is run again where
    # its genome is still there: never fetched again for a benchmark, its OrthoDB benchmark then left without them
    # and a done genome with better gene models than its run took (genomes.better_annotation: an index naming its
    # assembly since, a VEuPathDB key given since, its annotation fetched since), its genome and that annotation here
    # (since 2026-11-07: until then it kept miniprot's models, the annotation compared alone)
    # and (since 2026-11-08) a done genome run without the rescue pass where this run makes it (genomes.rescue_missing)
    def here(a, j):
        return os.path.isfile(j.get("path") or genomes.genome_file(opts.genomes, a))
    # each genome's done.json read once for all these questions (genomes.cached_summaries; since 2026-11-10), by
    # threads at once (genomes.prefetch; since 2026-11-11)
    with genomes.cached_summaries():
        genomes.prefetch(opts.work, job_map)
        better = {a for a, j in job_map.items() if genomes.is_done(opts.work, a, settings["loci"])
                  and genomes.rerun_for_annotation(opts.work, j, opts.genomes, not settings["staged_only"])}
        # and (since 2026-11-09) a done genome of an older genome record (genomes.record_stale; --reversion stamps
        # them)
        # and (since 2026-11-14) a done genome of a group Eukore's own queries serve, run without these queries
        # (query_reruns: tiers.query_proteins' groups)
        reruns, digest = getattr(opts, "query_reruns", set()), settings.get("queries_digest")
        whole = {a for a, j in job_map.items() if not genomes.is_done(opts.work, a, settings["loci"])
                 or ((genomes.held_out_missing(opts.work, j, settings)
                      or genomes.rescue_missing(opts.work, a, settings)
                      or genomes.record_stale(opts.work, a)
                      # run without any of them (since 2026-11-15: run with another set of them too, so that each
                      # package's new set reran the served groups' genomes still on disk, whose calls changed the set
                      # again, the package depending on what was on disk: a genome takes them once)
                      or (a in reruns and digest
                          and (genomes.done_summary(opts.work, a) or {}).get("queries") in (None, "-"))) and here(a, j))}
        # each with its done.json as seen now: a genome another build on the WORK finishes meanwhile is left alone
        # (genomes.done_stamp; since 2026-11-08 it was run again whole)
        return {"rows": [[a, genomes.done_stamp(opts.work, a), None if a in whole else "annotation"]
                         for a in sorted(job_map) if a in whole or a in better],
                "again": len(better - whole)}


PLAN_POLL = 10  # seconds between a task's looks for the plan another task of its array makes (shared_plan)


def shared_plan(opts, name, make, poll=PLAN_POLL):
    """make() -> a plan (JSON), made by one task of a SLURM array for all its tasks (since 2026-11-11: each of 32 tasks
    made its own at once, every done genome read by each on the shared file system): the first task takes the lock
    WORK/plan/.<array job>.<name>.lock (util.single_run: touched every minute; a killed task's, untouched 5 minutes,
    taken over by a waiting task, which plans in its place) and writes WORK/plan/<array job>.<name>.json; the others
    wait for that file and read it. A run outside an array (SLURM_ARRAY_JOB_ID: the final job, a run by hand) makes
    its own, as does each task whose planner ended without writing one (a full WORK). A task begun later reads the
    plan made earlier: a genome done since is left alone by its run (done_stamp)."""
    array = os.environ.get("SLURM_ARRAY_JOB_ID")
    if not array:
        return make()
    folder, key = os.path.join(opts.work, "plan"), f"{array}.{name}"
    path, lock = os.path.join(folder, key + ".json"), util.run_lock(folder, key)

    def read():
        try:
            with open(path) as fh:
                return json.load(fh)
        except (OSError, ValueError):
            return None
    waited = 0
    while True:
        ended = not os.path.exists(lock)  # before the read: a planner that wrote it and ended is read
        got = read()
        if got is not None:
            if waited:
                say(f"plan ({name}): the one another task of array {array} made, after {util.duration(waited)}")
            return got
        if waited and ended:  # its lock removed without a plan (a killed planner's lock stays: taken over below)
            say(f"plan ({name}): the task that made it ended without writing it: made here")
            return make()
        mine = False
        try:
            with util.single_run(folder, key):
                mine = True
                got = read() or make()  # one written meanwhile, by a task that ended since
                part = util.part_of(path)
                try:
                    with open(part, "w", newline="\n") as fh:
                        json.dump(got, fh)
                    os.replace(part, path)
                except OSError as e:
                    with contextlib.suppress(OSError):
                        os.remove(part)
                    say(f"WARNING: plan ({name}) not written for the array's other tasks ({e}): each makes its own")
                return got
        except util.RunHeld as e:
            if not waited:
                say(f"plan ({name}): made by another task of array {array} ({e.host}, process {e.pid}): waiting for it")
        except OSError as e:
            if mine:  # make's own failure
                raise
            say(f"plan ({name}): no lock in {folder} ({e}): made here")
            return make()
        time.sleep(poll)
        waited += poll


def panel_settings(settings):
    """The intraspecific panel's further assemblies' settings: their BUSCOs and rRNA alone (no tiara, no held-out)."""
    return dict(settings, tiara=None, odb_own={})


NOTHING_LEFT = "process.nothing_left"  # in WORK: a --genomes_only task found no genome left (process_fingerprint)
# options that change no task's work: the threads, the node's disk, the reports, the helpers
VOLATILE = {"-t", "--threads", "-j", "--jobs", "--memory_gb", "--local_tmp", "--scratch", "--report_minutes",
            "--qc_helpers", "--qc_tasks", "--downloads"}


def process_fingerprint(opts, src_dir, argv):
    """What a --genomes_only task's work depends on, as a digest (since 2026-11-16): the steps' MAJORs
    (versions.digest; until 2026-11-19 the text of every module, so that any edit made the array's tasks plan again),
    the code's own tables (data/, since 2026-12-23: the model species, the panel, the markers), the options (VOLATILE's
    left out), the VEuPathDB key's presence, the sources' files (their names, sizes and times: a fetch that changes
    one, the taxdump, the tables, changes it), WORK's own queries and unavailable genomes, and the genomes folder's
    files (a genome fetched since)."""
    h = hashlib.sha1()
    h.update(f"steps\t{versions.digest()}\n".encode())
    for name in sorted(os.listdir(sources.DATA)):
        h.update(f"data\t{name}\t{util.md5(os.path.join(sources.DATA, name))}\n".encode())
    args, skip = [], False
    for a in argv:
        if skip:
            skip = False
            continue
        name = a.split("=", 1)[0]
        if name in VOLATILE:
            skip = "=" not in a
            continue
        args.append(a)
    h.update(repr(args).encode())
    h.update(str(bool(os.environ.get("VEUPATHDB_API_KEY"))).encode())

    def files(folder, deep=True):
        for root, dirs, names in os.walk(folder):
            dirs[:] = sorted(d for d in dirs if not d.startswith("."))
            for n in sorted(names):
                if n.startswith(".") or n.endswith((".part", ".lock", ".tmp")):
                    continue
                with contextlib.suppress(OSError):
                    st = os.stat(os.path.join(root, n))
                    yield f"{os.path.relpath(os.path.join(root, n), folder)}\t{st.st_size}\t{int(st.st_mtime)}\n"
            if not deep:
                break
    for line in files(src_dir):
        h.update(line.encode())
    for name in ("eukore_queries.json", "eukore_queries.faa.gz", "unavailable.tsv"):
        with contextlib.suppress(OSError):
            st = os.stat(os.path.join(opts.work, name))
            h.update(f"{name}\t{st.st_size}\t{int(st.st_mtime)}\n".encode())
    for line in files(opts.genomes, deep=False):
        h.update(line.encode())
    return h.hexdigest()


def nothing_left(work, fingerprint):
    """WORK/NOTHING_LEFT's note (its host and time) where it holds this fingerprint, else None."""
    try:
        with open(os.path.join(work, NOTHING_LEFT)) as fh:
            got, _tab, note = fh.read().strip().partition("\t")
    except OSError:
        return None
    return note or "-" if got == fingerprint else None


def write_nothing_left(work, fingerprint):
    path = os.path.join(work, NOTHING_LEFT)
    with open(util.part_of(path), "w", newline="\n") as fh:
        fh.write(f"{fingerprint}\twritten by {socket.gethostname()} (pid {os.getpid()}) at "
                 f"{datetime.datetime.now():%Y-%m-%d %H:%M}\n")
    os.replace(util.part_of(path), path)
    say(f"process stage: no genome left to run; the array's later tasks with the same inputs end at once "
        f"(WORK/{NOTHING_LEFT})")


def run_genomes(opts, job_map, settings, extras=None):
    """Every genome of job_map to run, and of extras (the intraspecific panel's further assemblies, panel_settings: in
    the same pool since 2026-11-08, until then a pool of their own after it, each pool's last genomes leaving the
    cores idle), run by schedule -> job_map's genomes (waiting: not fetched yet, failed: [(accession, why)]).
    A run that makes the passes after the genomes (no --genomes_only) waits for the genomes another build holds
    (others_end) and runs those that build left (since 2026-11-10: it went on without them, so that the last job
    after a SLURM array made its passes, and the package, without the genomes of a task still running or killed
    within genomes.CLAIM_STALE)."""
    extras = extras or {}
    # a SLURM array's tasks: one of them plans for all (shared_plan; since 2026-11-11)
    todo, again = genomes_to_run(opts, job_map, settings, share="genomes")
    panel = genomes_to_run(opts, extras, panel_settings(settings), share="panel")[0] if extras else []
    say(f"genomes to run: {len(todo)} of {len(job_map)}"
        + (f", {again} of them again for better gene models" if again else "")
        + (f", and {len(panel)} of the intraspecific panel's further assemblies" if panel else "")
        + ("" if settings["tiara"] else " (no tiara: windows not classified)"))
    waiting, failed, unnoted = [], [], 0
    # killed runs' partial folders and (a packed genome's half-written file; since 2026-11-10) files; not those of
    # another build's genomes going on (their claims live)
    for leftover in genomes.stale_partials(opts.work) + (genomes.stale_scratch(opts.work, opts.scratch)
                                                          if opts.scratch else []):
        if os.path.isdir(leftover):
            shutil.rmtree(leftover, ignore_errors=True)
        else:
            with contextlib.suppress(OSError):
                os.remove(leftover)
    todo += panel
    opts.genomes_left = len(todo)  # none: a --genomes_only task may tell the array's later ones (NOTHING_LEFT)
    while todo:
        # largest first (since 2026-11-08; until then by accession, a 30 Gb genome begun last kept the other workers
        # idle for hours at the end)
        sizes = {j["accession"]: genome_size(opts, j) for j, _s in todo}
        todo = sorted(todo, key=lambda it: (-sizes[it[0]["accession"]], it[0]["accession"]))
        # every --report_minutes, whether a genome finished or not: genomes left and the time left, by their sizes (a
        # genome not fetched yet is no work), and the cores, memory and disk used (progress_of)
        progress = progress_of(opts, "genomes run", [sizes[j["accession"]] for j, _s in todo])
        held, elsewhere = [], 0

        def note():
            return (f", {len(waiting):,} not fetched yet" if waiting else "") \
                + (f", {elsewhere:,} run by another build" if elsewhere else "")
        for acc, _summary, why in schedule(opts, todo, sizes, progress, note):
            skipped = why in ("not fetched yet", genomes.RUNNING_ELSEWHERE, genomes.DONE_ELSEWHERE)
            if why in (genomes.RUNNING_ELSEWHERE, genomes.DONE_ELSEWHERE):
                elsewhere += 1
                if why == genomes.RUNNING_ELSEWHERE:
                    held.append(acc)
            elif why and acc in job_map:  # the panel's: a later run tries again, the package goes on without
                (waiting if why == "not fetched yet" else failed).append((acc, why))
            if not skipped:  # each failed genome's why in WORK/failed (the panel's too), its note gone once done
                unnoted += not genomes.note_failed(opts.work, acc, why)
            progress.step(sizes[acc], failed=bool(why) and not skipped, skipped=skipped, note=note())
        if opts.genomes_only or not held:  # --genomes_only: those genomes are the other builds', as are the passes
            break
        others_end(opts, held)
        # what the other builds left of them (a task killed at its time limit, a genome that failed there): run here
        todo = genomes_to_run(opts, {a: job_map[a] for a in held if a in job_map}, settings)[0] \
            + genomes_to_run(opts, {a: extras[a] for a in held if a in extras}, panel_settings(settings))[0]
        say(f"  the other builds' {len(held):,} genomes ended: {len(todo):,} of them left to run here")
    if unnoted:
        say(f"WARNING: {unnoted:,} genomes' failures or ends could not be noted in "
            f"{os.path.join(opts.work, genomes.FAILED)} (the WORK full?): the log's reasons alone tell them")
    return waiting, failed


def failure_kinds(failed, top=6):
    """[(accession, why)] -> the most common reasons as text ("12x OSError: [Errno 28] No space left on device: ..."),
    each reason without its paths and quoted names (one genome's from another's)."""
    kinds = collections.Counter(
        re.sub(r"'[^']*'|\"[^\"]*\"|/\S+", "...", " ".join(why.split()))[:120] for _acc, why in failed)
    shown = "; ".join(f"{n:,}x {why}" for why, n in kinds.most_common(top))
    return shown + (f"; {len(kinds) - top:,} other reasons" if len(kinds) > top else "")


def others_end(opts, held, poll=60):
    """Waits until no other build holds a genome of held (accessions whose run met another build's claim): its claim
    gone (the genome done, or failed there), or no longer live (genomes.claim_live: a killed job's, its heartbeat
    stopped, after genomes.CLAIM_STALE)."""
    say(f"{len(held):,} genomes are run by another build (e.g. {sorted(held)[:3]}): waiting for them before the "
        "passes after the genomes")
    began = said = time.time()
    while True:
        live = [a for a in held if genomes.claim_live(genomes.claim_path(opts.work, a))]
        if not live:
            return
        if time.time() - said >= opts.report_minutes * 60:
            said = time.time()
            say(f"  {len(live):,} genomes still run by another build after {util.duration(said - began)} (e.g. "
                f"{sorted(live)[:3]})")
        time.sleep(poll)


MINIPROT_BYTES_PER_BASE = 7.5  # miniprot's index: ~22 GB for a 3 Gb genome (in placement.CHUNK_BASES pieces at most)
RUN_MEMORY = 3e9               # a genome run's other memory: its worker, tiara's model, the rRNA and metadata scans
MAX_GENOME_THREADS = 32        # a genome's threads at most (miniprot's index is made on one)
MEMORY_SHARE = 0.85            # of the memory found (SLURM's, the cgroup's, the node's): the estimates' room


def run_memory(bases):
    """A genome run's memory (bytes), estimated from its bases."""
    return MINIPROT_BYTES_PER_BASE * min(bases, placement.CHUNK_BASES) + RUN_MEMORY


def genome_threads(opts, memory):
    """A genome's threads: -t / -j, more for a genome whose memory takes a larger share of --memory_gb than -t / -j
    of -t (so that the cores the memory leaves are its: a node of 120 cores and 200 GB runs ~6 genomes of 3 Gb at
    once, ~20 threads each, not 30 at 4 each, ~700 GB)."""
    base = opts.threads_per_genome
    if not opts.memory:
        return base
    return max(base, min(MAX_GENOME_THREADS, opts.threads, round(opts.threads * memory / opts.memory)))


def schedule(opts, todo, sizes, progress, note, poll=60, task=None):
    """genomes.run (run_one; or task, a pool's function of (job, settings) that gives such a triple: backfill_one)
    of each (job, settings) in todo (largest first), at most -j at once, each begun when its memory
    (run_memory) fits in what --memory_gb leaves and -t / -j threads are free (since 2026-11-08: -j at once whatever
    their sizes, a node's memory over-run by its largest genomes) -> (accession, summary, why) as they finish. A
    genome whose memory does not fit lets a smaller one that does go first; one larger than --memory_gb runs alone.
    Its threads: genome_threads, at most those free. Progress is said on time between them (progress.tick, note()).
    A worker that dies (the OOM killer) stops the build (util.process_pool; until 2026-11-08 it waited forever)."""
    budget, cores, base = opts.memory, opts.threads, min(opts.threads_per_genome, opts.threads)
    # the genomes to begin, largest first, and their memory as negatives (ascending: bisect finds the first that fits
    # in what is free, not a scan of some 30,000 at each genome's end)
    pending = sorted(todo, key=lambda it: -run_memory(sizes[it[0]["accession"]]))
    negative = [-run_memory(sizes[it[0]["accession"]]) for it in pending]
    running, said, futures = {}, set(), {}

    def begin(item, memory, threads):
        job, settings = item
        settings = dict(settings, threads=threads,
                        rrna=functools.partial(settings["rrna"], threads=threads) if settings.get("rrna") else None)
        running[job["accession"]] = (memory, threads)
        futures[pool.submit(task or run_one, (job, settings))] = job["accession"]

    with util.process_pool(opts.jobs) as pool:
        while pending or running:
            free_threads = cores - sum(t for _m, t in running.values())
            free_memory = budget - sum(m for m, _t in running.values()) if budget else None
            while pending and (not running or (len(running) < opts.jobs and free_threads >= base)):
                # the largest that fits (the first, where nothing runs or no memory is known)
                i = bisect.bisect_left(negative, -free_memory) if running and budget else 0
                if i == len(pending):
                    break
                item, memory = pending.pop(i), -negative.pop(i)
                threads = max(1, min(genome_threads(opts, memory), free_threads if running else cores))
                if budget and memory > budget and "over" not in said:
                    said.add("over")
                    say(f"WARNING: {item[0]['accession']}'s run takes ~{util.size_text(memory)}, more than "
                        f"--memory_gb {budget / 1e9:,.0f}: run alone")
                begin(item, memory, threads)
                free_threads -= threads
                free_memory = free_memory - memory if budget else None
            done, _left = concurrent.futures.wait(futures, timeout=poll,
                                                  return_when=concurrent.futures.FIRST_COMPLETED)
            if not done:
                busy = sum(t for _m, t in running.values())
                progress.tick(note() + f", {len(running)} running on {busy} threads"
                              + (f", ~{util.size_text(sum(m for m, _t in running.values()))} of "
                                 f"{util.size_text(budget)} memory estimated" if budget else ""))
                continue
            for future in done:
                acc = futures.pop(future)
                running.pop(acc, None)
                try:
                    got = future.result()
                except concurrent.futures.BrokenExecutor:
                    raise
                except Exception as e:  # noqa: BLE001  the task not run (e.g. not pickled): the genome's failure
                    got = (acc, None, f"{type(e).__name__}: {e}")
                yield got


def progress_of(opts, what, weights, unit="Gb", scale=1e9):
    """A pass's progress (util.Progress): said every minute of its first 10, then every --report_minutes, each
    report with the cores, memory and disk the build uses (opts.usage; since 2026-11-08)."""
    every = getattr(opts, "report_minutes", util.REPORT_EVERY / 60) * 60
    usage = getattr(opts, "usage", None)
    return util.Progress(what, weights, say, every, unit, scale, early=util.early_reports(every),
                         usage=usage.line if usage else None)


HELPER_STATES = ("PENDING", "RUNNING", "CONFIGURING", "REQUEUED", "RESIZING", "SUSPENDED")
SUBMIT_ERROR = re.compile(r"error|refused|invalid|denied|not available|limit", re.IGNORECASE)


def submit_error(stderr):
    """A helper command's stderr told in a line: sbatch's own words first (its `sbatch: error: ...` lines, tools/
    eukore.sh's `sbatch refused`), not the stderr's tail (since 2026-11-16: the 2026-11-16 build said only the end of
    eukore.sh's advice, "...ame / call with --test-only, ...", not why sbatch refused the helpers)."""
    lines = [x.strip() for x in stderr.splitlines() if x.strip()]
    told = [x for x in lines if SUBMIT_ERROR.search(x) and not x.startswith(("SLURM gives", "call with", "The limits"))]
    return " | ".join(told[:3])[:500] if told else " | ".join(lines)[-300:]


class HelperPool:
    """The helper nodes of the package stage's searches (--qc_helpers), one array for them all (since 2026-11-15).

    Until then each search (BUSCO's, the rRNA checks' six, the SSU models', cmalign's, the organelle genes', ...)
    submitted an array of its own and cancelled it at its end, each waiting in the queue again (at least 9 in the
    2026-11 build). Now the first search submits the array, the later ones (several at once, from the package stage's
    concurrent steps) find it pending or running (squeue) and leave their searches to it, its helpers waiting
    QC_IDLE seconds for the next search (qc.help_search's idle_for); an array gone (its helpers idle too long, or
    killed) is submitted again; close() (the package stage's end) writes WORK/qc/helpers.stop and cancels it. A
    command whose job squeue cannot tell (not SLURM's) is started for each search and stopped at its end, as
    before."""

    def __init__(self, opts):
        self.opts, self.lock, self.job, self.started = opts, threading.Lock(), None, False
        self.root = os.path.join(opts.work, "qc")
        with contextlib.suppress(FileNotFoundError):
            os.remove(os.path.join(self.root, qc_mod.STOP))  # a stop of an earlier final job

    def tracked(self, job):
        return bool(job) and job.isdigit() and bool(shutil.which("squeue"))

    def running(self):
        # (UNKNOWN, the controller busy: taken as running since 2026-12-23, else a second array was submitted beside
        # the first, which nothing cancelled)
        return self.tracked(self.job) and any(s in (*HELPER_STATES, "UNKNOWN") for s in slurm_states(self.job))

    def __call__(self, n, folder, what="loci to search"):
        """The helpers of n searches (or a pass' tasks: what) whose inputs are in folder -> the function the search
        calls at its end."""
        with self.lock:
            if self.running():
                say(f"  {n:,} {what}: their inputs in {folder}; the helpers of job {self.job} take them")
                return lambda: None
            say(f"  {n:,} {what}: their inputs in {folder}; helpers started by: {self.opts.qc_helpers}")
            try:
                # not this node's TMPDIR (--local_tmp's folder, which sbatch --export=ALL would hand to the helpers'
                # nodes, where it is not; since 2026-11-17): a helper takes its own node's (tools/eukore.sh _qc)
                env = {k: v for k, v in os.environ.items() if k != "TMPDIR"}
                run = subprocess.run(shlex.split(self.opts.qc_helpers), capture_output=True, text=True, timeout=300,
                                     check=False, env=env)
            except (OSError, subprocess.SubprocessError) as e:
                run = None
                why = f"{type(e).__name__}: {e}"
            else:
                why = f"exit {run.returncode}: {submit_error(run.stderr)}"
            if run is None or run.returncode:
                say(f"WARNING: the helpers were not started ({why}): this node searches every locus; another node "
                    f"can help all the same: python3 -m eukore.qc helper {os.path.dirname(folder)} -t <threads>")
                return None
            job = (run.stdout.strip().splitlines() or [""])[-1].strip()
            self.started = True
            say(f"  helpers: job {job or '?'}")
            if self.tracked(job):  # kept for the stage's next searches, cancelled by close()
                self.job = job
                return lambda: None

            def stop():
                if job.isdigit() and shutil.which("scancel"):  # the helpers still pending or idle: not needed now
                    subprocess.run(["scancel", job], capture_output=True, check=False)
            return stop

    def close(self):
        """The package stage's end: its helpers waiting for work stop (WORK/qc/helpers.stop), the array cancelled."""
        with self.lock:
            if not self.started:  # none started by this build (closed at its exit since 2026-11-19): none to stop
                return
            with contextlib.suppress(OSError):
                os.makedirs(self.root, exist_ok=True)
                with open(os.path.join(self.root, qc_mod.STOP), "w") as fh:
                    fh.write(f"{socket.gethostname()}\t{os.getpid()}\t{time.time():.0f}\n")
            if self.job and shutil.which("scancel"):
                subprocess.run(["scancel", self.job], capture_output=True, check=False)
            self.job = None


def helper_pool(opts):
    """The build's HelperPool (made once), or None without --qc_helpers."""
    if not getattr(opts, "qc_helpers", None):
        return None
    with _POOL_LOCK:
        if getattr(opts, "_helper_pool", None) is None:
            opts._helper_pool = HelperPool(opts)
            # the helpers stopped however the build ends (since 2026-11-19 the process stage's passes submit them
            # too, not the package stage alone)
            atexit.register(opts._helper_pool.close)
    return opts._helper_pool


_POOL_LOCK = threading.Lock()


def shared_pass(opts, kind):
    """A pass over the genomes shared with the helper nodes (qc.write_pass, WORK/qc/<kind>/; since 2026-11-19), or
    None without --qc_helpers -> a function (run, args, items, at_once=None: qc.write_pass') -> a function that takes
    the tasks back."""
    pool = helper_pool(opts)
    if pool is None:
        return None
    folder = os.path.join(opts.work, "qc", kind)

    def share(run, args, items, at_once=None):
        qc_mod.write_pass(folder, run, args, items, at_once)
        stop = pool(len(items), folder, what="tasks of a pass")

        def end():
            qc_mod.end_pass(folder)
            if stop:
                stop()
        return end
    return share


def pass_only(work, kind):
    """shared_pass' share for a job whose helpers another job started (the sketch job's, since 2026-12-09: the final
    job's helper array takes a pass' tasks when no search waits): the pass written, no helpers started here."""
    folder = os.path.join(work, "qc", kind)

    def share(run, args, items, at_once=None):
        qc_mod.write_pass(folder, run, args, items, at_once)
        return functools.partial(qc_mod.end_pass, folder)
    return share


def pass_files(opts, share):
    """Where a pass' files written for its tasks go: the WORK's file system where helper nodes share them (share),
    else this node's temporary folder (--local_tmp)."""
    if not share:
        return tempfile.TemporaryDirectory()
    root = os.path.join(opts.work, "qc")
    os.makedirs(root, exist_ok=True)
    return tempfile.TemporaryDirectory(dir=root, prefix="files.")


def qc_searches(opts, kind, prune=True):
    """qc.check's searches (since 2026-11-11): each locus' vsearch search kept in WORK/qc/<kind>/ and, with
    --qc_helpers, shared with the helper nodes (HelperPool: one array for the package stage's every search, since
    2026-11-15). prune: the folder's other searches removed at a search's end (qc.searched_loci); not the
    benchmarks', several searches one after another in one folder."""
    folder = os.path.join(opts.work, "qc", kind)
    pool = helper_pool(opts)
    # the inputs of searches no helper shares on the node's disk (--local_tmp; since 2026-11-13), the hits in WORK;
    # nodes: this one and its helpers (--qc_tasks), the searches' parts sized by them (screen.search_parts,
    # qc.split_todo)
    return {"folder": folder, "helpers": (lambda n: pool(n, folder)) if pool else None,
            "scratch": getattr(opts, "scratch", None),
            "nodes": 1 + ((getattr(opts, "qc_tasks", 0) or QC_TASKS_GUESS) if pool else 0), "prune": prune,
            "log": say}  # each search's times, a straggler searched here too (qc.searched_loci; since 2026-11-14)


def running(opts, progress, workers=None):
    """', 4 running': a pool's items under way (at most its workers, default -j)."""
    return f", {min(max(1, workers or opts.jobs), progress.n - progress.done):,} running"


def backfill_pass(opts, job_map, settings):
    """The done genomes' steps a tool missing at their run left out (genomes.backfill: tiara's classes, the rRNA,
    a dataset species' clade hold-out), made now the tool is here (since 2026-11-08: never). Run by schedule (since
    2026-11-10: a pool of -j whatever the genomes' sizes): a clade hold-out is a call of the whole genome, with a
    genome run's memory, the other steps take a worker's alone. A genome another build holds is left out by it: the
    last run (not --genomes_only) waits for its claim to end and looks again (since 2026-12-23: the claims of tasks
    killed at their time limit read as live for minutes, and those genomes went without these steps)."""
    with genomes.cached_summaries():
        genomes.prefetch(opts.work, job_map)
        needs = {a: genomes.backfill_needs(j, settings) for a, j in sorted(job_map.items())
                 if genomes.is_done(opts.work, a)}
    todo = [(job_map[a], settings) for a, steps in needs.items() if steps]
    if not todo:
        return
    say(f"backfill: {len(todo)} done genomes lack tiara's classes, their rRNA or their clade hold-out, made now")
    made, failed = collections.Counter(), []
    # schedule's sizes: the genome's bases where it is called again, 0 (a run's other memory alone) where not
    sizes = {j["accession"]: genome_size(opts, j) if "held_out" in needs[j["accession"]] else 0 for j, _s in todo}
    progress = progress_of(opts, "genomes backfilled", [1] * len(todo), "", 1)
    for acc, steps, why in schedule(opts, todo, sizes, progress, lambda: "", task=backfill_one):
        made.update(steps or [])
        if why:
            failed.append((acc, why))
        progress.step(1, failed=bool(why))
    say(f"  backfill: {dict(made)} made, {len(failed)} failed{' (e.g. ' + str(failed[:2]) + ')' if failed else ''}")
    held = {} if opts.genomes_only else {j["accession"]: j for j, _s in todo if genomes.claim_live(
        genomes.claim_path(opts.work, j["accession"]))}
    if held:
        others_end(opts, held)
        backfill_pass(opts, held, settings)


def backfill_one(item):
    try:
        return genomes.backfill(item)
    except Exception as e:  # noqa: BLE001
        return item[0]["accession"], [], f"{type(e).__name__}: {e}"


def published(opts, src_dir, ncbi):
    """The published reads (EUKARYOME's long reads and SSU set, ROD's operons) with their regions and NCBI labels ->
    (records [(name, sequence, row)], their audits {name: audit.audit_reads' result}), their regions and (since
    2026-11-14) their ends' and flanks' audits kept in WORK/published/PUBLISHED_REGIONS (a rerun reads them). The reads
    not annotated yet, or audited by another AUDIT_RECORD's rules, are done here, shared with the other runs on the
    WORK (annotate_published), whose last batches this run awaits; one without regions at the end is left out. A read
    is on its rRNA's strand; one whose audit could not be made again is audited by the package stage (audit.clean)."""
    reads = published_reads(opts, src_dir, ncbi)
    known, unread = annotate_published(opts, reads, ncbi, wait=True)
    out, audits = [], {}
    for name, seq, taxid, source, how, accession, extra in reads:
        if name in unread:
            continue
        regions, complete, strand, _digest, audited = known[name]
        # a 5S beyond its 28S no region (since 2026-11-20: rrna.without_5s; the audit cuts it off as another gene)
        regions_list = rrna.without_5s(rrna.parse_regions(regions))
        seq = rrna.revcomp(seq) if strand == "-" else seq  # the record on its unit's strand, as its regions
        result = audit_mod.parse_audit(audited)
        if result is not None:
            audits[name] = result
        # an operon read with its 28S (rDNA), else an 18S (since 2026-11-14: an 18S read's own 18S its region)
        kind = "rDNA" if any(n == "28S" for n, _a, _b in regions_list or ()) else "18S"
        out.append((name, seq, dict(kind=kind, accession=accession, source=source, taxid=taxid,
                                    species_taxid=ncbi.species_of(taxid), regions_list=regions_list,
                                    lsu_complete=complete == "t", label_from=how, **extra)))
    return out, audits


def published_pass(opts, src_dir, ncbi):
    """The published reads' annotation by a run of the process stage with --genomes_only (an array's task; since
    2026-11-12), once its genomes and passes are through: the batches no other run holds, none awaited. The reads
    need no genome: until then the final job annotated all 229,618 alone, one node for 8 hours and more. Since
    2026-11-14 each batch's reads are audited too (their ends and flanks: audit.audit_reads), across the array's
    nodes."""
    if shutil.which("barrnap"):
        annotate_published(opts, published_reads(opts, src_dir, ncbi), ncbi, wait=False)


# EUKARYOME's tags (its kingdom `k___<tag>`) of a record of no nucleus: an organelle's SSU, taken as an organelle gene;
# a prokaryote's SSU and a pseudogene are left out (EUKARYOME 2.1's SSU set: 2,054 mitochondrion, 396 nucleomorph,
# 248 plastid, 5 apicoplast, 1 chromatophore, 669 Bacteria, 188 Archaea, 7 pseudogene; its long reads mostly the same
# ids)
ORGANELLE_TAGS = {"k___mitochondrion": "mitochondrion", "k___plastid": "plastid", "k___nucleomorph": "nucleomorph",
                  "k___Apicoplast": "plastid", "k___apicoplast": "plastid", "k___chromatophore": "plastid"}


def eukaryome_kind(label):
    """A EUKARYOME label's compartment: `nuclear`, an organelle (ORGANELLE_TAGS), or None (a prokaryote's SSU, a
    pseudogene: left out)."""
    k = label.split(";", 1)[0]
    if not k.startswith("k___"):
        return "nuclear"
    return ORGANELLE_TAGS.get(k)


def eukaryome_reads(src_dir):
    """EUKARYOME's records Eukore takes (since 2026-11-14, format 7: its SSU set beside its long reads) -> (nuclear
    [(id, label, sequence, which: long or SSU)], organelle [(id, label, sequence, organelle)]): every long read but
    those EUKARYOME marks of compromised quality, and every record of its SSU set but those and the 18S of a long read
    taken (386,813 of its 407,694 EUK ids: the read is taken whole). A record of no nucleus (eukaryome_kind) is never a
    nuclear one (until 2026-11-14 EUKARYOME 2.1's mitochondrial, plastid and nucleomorph long reads named by a genus or
    species NCBI holds were taken as nuclear operon reads): its SSU set's SSU is taken as an organelle gene, a
    prokaryote's SSU or a pseudogene not at all."""
    nuclear, organelle = [], []
    long_ = sources.ready(src_dir, "EUKARYOME")
    bad = sources.eukaryome_compromised(long_) if long_ else set()
    taken = set()
    if long_:
        for acc, label, seq in sources.eukaryome_long(long_):
            if acc not in bad and eukaryome_kind(label) == "nuclear":
                nuclear.append((acc, label, seq, "long"))
                taken.add(acc)
    ssu = sources.ready(src_dir, "EUKARYOME_SSU")
    if ssu:
        for acc, label, seq in sources.eukaryome_ssu(ssu):
            if acc in taken or acc in bad:
                continue
            kind = eukaryome_kind(label)
            if kind == "nuclear":
                nuclear.append((acc, label, seq, "SSU"))
            elif kind:
                organelle.append((acc, label, seq, kind))
    return nuclear, organelle


def published_reads(opts, src_dir, ncbi):
    """The published reads [(name, sequence, taxid, source, how labelled, accession, extra)] of the sources, inside
    the build's clades; extra: the row's further fields (source_label: its label as published, via: the EUKARYOME
    file it came from). A EUKARYOME record labelled above its genus is taken (since 2026-11-14, format 7), labelled by
    the deepest of its ranks NCBI names (rrna.label_taxon: until then by its species or genus alone, and 240,041 of
    EUKARYOME 2.1's 400,217 reads were left out); its name EUK_<EUKARYOME's id or accession>. Since 2026-11-14 the
    18S of EUKARYOME's SSU set are taken too (sources.EUKARYOME_SSU: GenBank's, genomes', UNITE's), and PR2's and
    KSGP's records are not (taxonomy/links.tsv links them)."""
    index = rrna.name_index(ncbi)
    to_ncbi = eukaryome_mod.to_ncbi()
    reads = []
    rod = sources.ready(src_dir, "ROD")
    if rod:
        for r in sources.rod_operons(rod):
            if r.get("taxid", "").isdigit() and r.get("sequence") and opts.inside(r["taxid"]):
                t = int(r["taxid"])
                reads.append((f"ROD_{r['seqid']}", r["sequence"].upper(), t, "ROD", "rod_taxid",
                              r.get("assembly_id") or "-", {}))
    nuclear, _organelle = eukaryome_reads(src_dir)
    for acc, label, seq, which in nuclear:
        t, how, _rank = rrna.label_taxon(label, index, ncbi, "eukaryome", to_ncbi)
        if t and opts.inside(t):
            reads.append((f"EUK_{acc}", seq, t, "EUKARYOME", how, acc if not acc.startswith("EUK") else "-",
                          dict(source_label=label, via=f"EUKARYOME_{which}")))
    return reads


def organelle_published(opts, src_dir, ncbi, chosen):
    """EUKARYOME's organelle SSU (its SSU set's mitochondrial, plastid and nucleomorph records, labelled by genus and
    species; since 2026-11-14) as organelle genes [(name, sequence, row)], inside the build's clades, as EUKARYOME
    gives them (5' to 3'); a record of a RefSeq organelle genome whose genes the package holds (chosen's) not again."""
    _nuclear, records = eukaryome_reads(src_dir)
    if not records:
        return []
    index, to_ncbi = rrna.name_index(ncbi), eukaryome_mod.to_ncbi()
    held = {r["seqid"].split(".")[0] for rows in chosen.values() for r in rows}
    out, counts = [], collections.Counter()
    for acc, label, seq, kind in records:
        if acc.split(".")[0] in held:
            continue
        t, how, _rank = rrna.label_taxon("k__unclassified;" + label.split(";", 1)[1], index, ncbi, "eukaryome",
                                         to_ncbi)
        if t and opts.inside(t):
            r = dict(name=f"EUK_{acc}", sequence=seq.upper(), kind=kind, source="EUKARYOME", id=acc)
            out.append(organelle_mod.published_record(r, t, ncbi.species_of(t), how, label, ncbi, "EUKARYOME_SSU"))
            counts[kind] += 1
    say("EUKARYOME: organelle SSU taken: " + ", ".join(f"{k} {n:,}" for k, n in sorted(counts.items())))
    return out


def midori2_published(opts, ncbi, chosen, calls=None, choice=None):
    """MIDORI2's mitochondrial genes as organelle genes [(name, sequence, row)] (organelle.midori2_records; since
    2026-11-14 its SSU, since 2026-11-15 also its COX1 and CYTB, the barcodes, by protal's rules): of each named species
    inside the build's clades whose mitochondrial genes no RefSeq genome gives (chosen's), one record a gene, the
    longest the reference screen keeps (calls: refscreen's; without the screen, --no_reference_screen, every record
    counts as kept) whose length is the gene's, whose bases are ACGT nearly all and, of COX1 and CYTB, that has a
    reading frame (a NUMT or a pseudogene has none)."""
    if not opts.midori2:
        return []
    refseq = {sp for sp, o in chosen if o == "mitochondrion"}
    # choice: the records the screen screened (since 2026-11-16: each species' longest realistic one of a gene)
    out, _counts = organelle_mod.midori2_records(opts.midori2, ncbi, refseq, opts.inside, calls, log=say,
                                                 choice=choice)
    return out


def published_file():
    """The regions cache's name (a process' own file: its name before .tsv, .<host>-<pid>.tsv): PUBLISHED_REGIONS, or
    one of its own without ITSx (since 2026-12-23: the borders barrnap's alone, once kept taken by a run with ITSx)."""
    return PUBLISHED_REGIONS if shutil.which("ITSx") else PUBLISHED_REGIONS[:-len(".tsv")] + "_no_itsx.tsv"


def published_current(line):
    """Whether a read's line of the regions cache (published_known's; None: none) holds an audit by today's rules."""
    return line is not None and audit_mod.parse_audit(line[4]) is not None


def published_known(cache_dir, reads):
    """The regions cache's reads of every process that annotated (one file each; since 2026-11-08: one file all runs
    appended to, the lines of two package stages on one WORK interleaved): {name: (regions, lsu_complete, strand,
    digest, audit)} of the reads its line names with (a line since 2026-11-08) their sequence's digest: a source's new
    release with a read changed under its name has it annotated again. Of a read's lines in several files one with
    today's audit (published_current) is taken, whichever file is read last."""
    stem = os.path.join(cache_dir, published_file()[:-len(".tsv")])
    digests = {n: read_digest(s) for n, s, *_ in reads}
    known = {}
    for path in [stem + ".tsv"] + sorted(glob.glob(glob.escape(stem) + ".*.tsv")):
        # a changed read's line of before left out here (since 2026-12-23: after the files were merged, so that an old
        # line of a file read later hid the read's own)
        known.update((n, got) for n, got in read_regions(path).items() if n in digests and got[3] in (None, digests[n])
                     and (published_current(got) or not published_current(known.get(n))))
    return known


def published_batches(reads, ncbi):
    """Every published read in batches of PUBLISHED_BATCH, by ITSx's profile sets (an ITSx run per distinct set) and
    name, each named by its reads' names, digests and sets -> [(batch name, [(name, sequence, sets)])]: the same for
    every run on the WORK (since 2026-11-12: the reads not annotated yet alone, each run's batches its own)."""
    every = sorted(((n, s, rrna.itsx_groups(ncbi, t)) for n, s, t, *_ in reads), key=lambda r: (r[2], r[0]))
    out = []
    for i in range(0, len(every), PUBLISHED_BATCH):
        batch = every[i:i + PUBLISHED_BATCH]
        key = hashlib.md5((published_file() + "\n" + "".join(f"{n}\t{read_digest(s)}\t{t}\n" for n, s, t in batch))
                          .encode()).hexdigest()[:16]
        out.append((key, batch))
    return out


PUBLISHED_POLL = 30  # seconds between looks at the batches other runs annotate


def published_done(cache_dir):
    """The batches every run marked done, and how often each: the lines of WORK/published/done.*.txt (one file a
    process, a batch a line; few files on a shared file system: a file a batch would be ~1,000)."""
    done = collections.Counter()
    for path in glob.glob(os.path.join(cache_dir, "done.*.txt")):
        with contextlib.suppress(OSError), open(path) as fh:
            done.update(line.strip() for line in fh if line.endswith("\n"))
    return done


def annotate_published(opts, reads, ncbi, wait=True):
    """The published reads not annotated yet, in batches (published_batches) shared with every other run on the WORK
    (since 2026-11-12): a batch is claimed (WORK/published/.<batch>.claim, removed once done; a dead run's taken
    over), annotated by a pool of processes, its lines added to this process' regions cache, then marked done (a line
    in this process' done.<host>-<pid>.txt). A batch is left while one of its reads has no line with today's audit
    (published_current), marked done or not (since 2026-12-23: a line lost made its read an 18S record of its whole
    length, and reads audited by older rules were audited by each package stage, alone, their audits not kept); a read
    whose regions are known is audited again alone. wait: a run that needs them all (the package stage) waits for the
    batches other runs hold, else (an array's task) it leaves them -> (known: published_known's of all runs, unread:
    the reads without a line then, or whose batch failed here)."""
    cache_dir = os.path.join(opts.work, "published")
    os.makedirs(cache_dir, exist_ok=True)
    before = published_done(cache_dir)  # read before the lines: a batch marked meanwhile is not taken for one left
    known = published_known(cache_dir, reads)
    marked = [collections.Counter(before), time.time()]  # the marks, read again at most every few seconds

    def done(key, fresh=False):  # a batch left: marked since this run looked
        if marked[0][key] <= before[key] and (fresh or time.time() - marked[1] > 5):
            marked[:] = [published_done(cache_dir), time.time()]
        return marked[0][key] > before[key]
    left = [(k, b) for k, b in ((k, [r for r in b if not published_current(known.get(r[0]))])
                                for k, b in published_batches(reads, ncbi)) if b]
    barrnap, failed = shutil.which("barrnap"), {}
    if left and barrnap:
        old = sum(n in known for _k, b in left for n, _s, _t in b)
        say(f"published reads: {sum(len(b) for _k, b in left) - old:,} to annotate (barrnap, ITSx)"
            + (f", {old:,} to audit again" if old else "") + f", {len(left):,} batches "
            "shared with the other runs on the WORK" + ("" if wait else ", those they hold left to them"))
        # each array task starts at its own place among them: fewer claims met
        task, tasks = os.environ.get("SLURM_ARRAY_TASK_ID", ""), os.environ.get("SLURM_ARRAY_TASK_COUNT", "")
        at = (int(task) - 1) * len(left) // int(tasks) % len(left) if task.isdigit() and tasks.isdigit() \
            and int(tasks) else 0
        order = left[at:] + left[:at]
        size = dict((k, len(b)) for k, b in order)
        progress = progress_of(opts, "published reads annotated", [size[k] for k, _b in order], "", 1)
        tried, counted, held = set(), set(), {}
        stop = threading.Event()

        def beat():  # the held claims touched (genomes.claimed_file's, for many at once)
            while not stop.wait(genomes.CLAIM_BEAT):
                for path in list(held.values()):
                    if genomes.claim_own(path):
                        with contextlib.suppress(OSError):
                            os.utime(path)

        def release(path):
            if genomes.claim_own(path):
                with contextlib.suppress(OSError):
                    os.remove(path)

        def claimable():
            for key, batch in order:
                if key in tried or done(key):
                    continue
                path = genomes.claim_file(os.path.join(cache_dir, f".{key}.claim"))
                if path is None:  # another run's
                    continue
                if done(key, fresh=True):  # done by another between the look and the claim
                    release(path)
                    continue
                tried.add(key)
                held[key] = path
                yield key, batch, {n: known[n][:3] for n, _s, _t in batch if n in known}

        def others():  # the batches other runs finished, counted once
            for key, _b in order:
                if key not in counted and key not in tried and done(key):
                    counted.add(key)
                    progress.step(size[key], skipped=True)
            return [k for k, _b in order if k not in tried and not done(k)]
        heart = threading.Thread(target=beat, daemon=True)
        heart.start()
        me = f"{socket.gethostname()}-{os.getpid()}"
        cache = os.path.join(cache_dir, f"{published_file()[:-len('.tsv')]}.{me}.tsv")
        digest = {n: read_digest(s) for _k, b in left for n, s, _t in b}
        # each batch's reads audited too (their ends and flanks; since 2026-11-14), one thread a process
        univec, primers, nhmmer, hmm = audit_mod.tools(getattr(opts, "sources", None), sources)
        work = functools.partial(_annotate_claimed, barrnap=barrnap, itsx=shutil.which("ITSx"),
                                 audit=(univec, primers, nhmmer, hmm))
        try:
            with util.process_pool(opts.threads) as pool, open(cache, "a", newline="\n") as fh, \
                    open(os.path.join(cache_dir, f"done.{me}.txt"), "a", newline="\n") as marks:
                if fh.tell() and not util.ends_in_newline(cache):  # a killed run's last line cut: a field more, so
                    fh.write("\tcut\n")  # that it is never read as a whole one; the next starts anew
                while True:
                    ran = False
                    for key, got, why in util.unordered(pool, work, claimable(), progress,
                                                        lambda: f", {len(held):,} batches under way"):
                        ran = True
                        fh.writelines(f"{name}\t{regions}\t{complete}\t{strand}\t{digest[name]}\t{audited}\n"
                                      for name, (regions, complete, strand, audited) in got.items())
                        fh.flush()
                        os.fsync(fh.fileno())  # on the storage before the mark: another node may see that first
                        if why:
                            failed[key] = why
                        else:  # marked done once its lines are written
                            marks.write(key + "\n")
                            marks.flush()
                            marked[0][key] += 1
                        release(held.pop(key))
                        counted.add(key)
                        progress.step(size[key], failed=bool(why))
                    pending = others()
                    if not wait or not pending:
                        break
                    if not ran:  # each held by another run: their marks awaited (a dead run's claim taken over)
                        progress.tick(f", {len(pending):,} batches annotated by other runs")
                        time.sleep(PUBLISHED_POLL)
        finally:
            stop.set()
            heart.join()
            for path in held.values():
                release(path)
        if not wait and others():
            say(f"  published reads: {len(others()):,} batches left to the other runs")
    known = published_known(cache_dir, reads) if left else known
    of_failed = {n for k, b in left if k in failed for n, _s, _t in b}
    unread = {n for n, *_ in reads if n not in known and (wait or n in of_failed)}
    if failed or unread:
        # left out (since 2026-11-10: each went into the package as an 18S record of its whole length, a 4-6 kb
        # operon read among the 18S, on the strand it came in, until a rerun annotated it)
        why = f"{len(failed)} batches of {PUBLISHED_BATCH} failed (e.g. {next(iter(failed.values()))})" if failed \
            else "their lines not found" if barrnap else "no barrnap"
        say(f"WARNING: published reads: {why}: {len(unread):,} reads left out of this package, annotated again by a "
            "rerun")
    return known, unread


def _annotate_claimed(item, barrnap=None, itsx=None, audit=None):
    """(batch name, batch, its reads' known regions) -> (batch name, _annotate_batch's result, its failure or None)."""
    key, batch, known = item
    got, why = _annotate_batch(batch, barrnap, itsx, audit, known)
    return key, got, why


def _annotate_batch(batch, barrnap=None, itsx=None, audit=None, known=None):
    """[(name, sequence, ITSx's sets)] -> ({name: (regions text, lsu_complete t/f, strand, audit text)}, None), or ({},
    why) where barrnap, ITSx or the audit failed on it (since 2026-11-08: the error stopped the package stage).
    audit: (UniVec's folder, the rDNA primers, nhmmer, barrnap's HMM) (audit.tools'; since 2026-11-14): each read's
    ends and flanks audited on its rRNA's strand (audit.audit_reads; audit_text), "-" without. known: {name: (regions
    text, lsu_complete, strand)} of the reads to audit alone (since 2026-12-23: ITSx is most of the time)."""
    try:
        known = known or {}
        found = rrna.published_regions([(n, s) for n, s, _t in batch if n not in known], barrnap, itsx,
                                       sets={n: t for n, _s, t in batch})
        got = {name: known[name] if name in known else
               (rrna.regions_text(found[name][0]), "t" if found[name][1] else "f", found[name][3])
               if name in found else ("-", "f", "+") for name, _s, _t in batch}
        audited = {}
        if audit is not None:
            univec, primers, nhmmer, hmm = audit
            items = [(n, rrna.revcomp(s) if got[n][2] == "-" else s, rrna.without_5s(rrna.parse_regions(got[n][0])))
                     for n, s, _t in batch]
            audited = {n: audit_mod.audit_text(r) for n, r in audit_mod.audit_reads(
                items, audit_mod.vectors_of(univec), primers, nhmmer, hmm).items()}
    except Exception as e:  # noqa: BLE001  a batch's failure, never the stage's
        return {}, f"{type(e).__name__}: {e}"[:200]
    return {n: got[n] + (audited.get(n, "-"),) for n in got}, None


def read_digest(seq):
    """A published read's digest in the regions cache: its sequence's MD5, 12 hex digits."""
    return hashlib.md5(seq.encode()).hexdigest()[:12]


def read_regions(path):
    """The published reads' regions cache -> {name: (regions text, lsu_complete t/f, strand, its read's digest (None in
    a line before 2026-11-08), its audit (audit.audit_text; None in a line before 2026-11-14))}; a line a killed run
    cut (not 4 to 6 fields, or no line end) left out, so that its read is annotated again (until 2026-11-06 it
    stopped every later run)."""
    known = {}
    if os.path.isfile(path):
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if line.endswith("\n") and len(f) in (4, 5, 6) and f[3] in ("+", "-"):
                    known[f[0]] = (f[1], f[2], f[3], f[4] if len(f) >= 5 else None, f[5] if len(f) == 6 else None)
    return known


def genome_rrna_records(opts, job_map, ncbi, collected=None):
    """Every done genome's rRNA as records, labelled by its assembly's taxid. collected: package.collect's, whose
    rrna_rows (taken from it) its pool read (since 2026-11-11: each genome read again here, one after another)."""
    saved = collected.pop("rrna_rows", None) if collected is not None else None
    rows_of = {acc: saved.get(acc) if saved is not None else rrna.load(genomes.done_dir(opts.work, acc))
               for acc in sorted(job_map)}
    # the 18S records of joined pieces extracted again with joined's limits (since 2026-11-13: a run of 18S-like hits
    # was one "18S" of up to 847 kb), from their saved sequence: no genome needed, each kept in WORK/rrna/
    rows_of = rrna.resplit({a: r for a, r in rows_of.items() if r}, {a: j.get("itsx", "all") for a, j in job_map.items()},
                           shutil.which("barrnap"), shutil.which("ITSx"), getattr(opts, "threads", 1), opts.work, say)
    out = []
    for acc, job in sorted(job_map.items()):
        rows = rows_of.get(acc)
        if rows:
            out += rrna.genome_records(acc, rows, job.get("taxid") or job["species_taxid"],
                                       ncbi.species_of(int(job["species_taxid"])))
    # the rRNA donors' (since 2026-11-14): the species' next assembly's, where its genome holds no 18S; a species whose
    # genome has rRNA since (a newer assembly) takes none
    held = {int(job_map[a]["species_taxid"]) for a in rows_of if rows_of.get(a)}
    for acc, job in sorted((getattr(opts, "donors", None) or {}).items()):
        sp = int(job["species_taxid"])
        if sp in held or not genomes.donor_done(opts.work, acc):
            continue
        rows = rrna.load(genomes.donor_dir(opts.work, acc))
        if rows:
            out += rrna.genome_records(acc, rows, job.get("taxid") or sp, ncbi.species_of(sp))
    return out


def genomes_to_fetch(opts, job_map, extras, donors, loci):
    """The fetch stage's genomes to download -> (jobs, {done genomes fetched again for better gene models}, {done
    genomes of an older genome record fetched again}, counts): each genome (the plan's and the panel's) with a URL and
    not here, unless done for loci (and of this genome record, its gene models the best there are); the rRNA donors not
    here and not extracted. Each done genome's done.json read once, READ_THREADS at once (genomes.prefetch), and the
    genomes folder listed once (util.listed): since 2026-11-17, until then each genome's done.json read up to five
    times and its files looked for, one genome after another (a fetch with every genome there sat silent for long
    on the shared file system)."""
    everyone = {**job_map, **extras}
    with genomes.cached_summaries(), util.listed(opts.genomes):
        genomes.prefetch(opts.work, everyone)
        missing = {a for a, j in everyone.items() if j["url"] and not j.get("path")
                   and not util.exists(genomes.genome_file(opts.genomes, a))}
        # and those here of another assembly than the plan takes now (its RefSeq copy listed since), for a run again
        other = {a for a, j in everyone.items() if a not in missing and j["url"] and not j.get("path")
                 and genomes.other_file(opts.work, j, opts.genomes)}
        done = {a for a in missing | other if genomes.is_done(opts.work, a, loci)}
        # a done genome no longer here is fetched again where better gene models than its run took are there
        # (genomes.better_annotation): the process stage runs it again with them
        again = {a for a in done if a in job_map and genomes.better_annotation(opts.work, job_map[a])}
        # and a done genome of an older genome record (since 2026-11-09): run again by this one, unless --reversion
        stale = {a for a in done if genomes.record_stale(opts.work, a)} - again
        todo = [everyone[a] for a in sorted(missing | other) if a not in done or a in again or a in stale]
        todo += [j for a, j in sorted(donors.items()) if a not in everyone and j["url"]
                 and not util.exists(genomes.genome_file(opts.genomes, a)) and not genomes.donor_done(opts.work, a)]
    counts = dict(genomes=len(everyone), here=len(everyone) - len(missing), pruned=len(done - again - stale - other))
    return todo, again, stale, counts


def annotations_to_fetch(work, genomes_folder, job_map, loci, veupathdb_key=None):
    """The fetch stage's genomes to fetch the annotation of -> jobs: those with a source still to ask
    (annotation.untried: none kept beside them, or a better one not asked yet) that the process stage runs (not done
    for loci, or of an older genome record), or done without its comparison (annotation.tsv), or done with gene models
    worse than one now there (genomes.better_annotation). Since 2026-11-16 a genome to be run has its own whatever
    its done folder holds: a done genome of an older genome record kept its annotation.tsv until its rerun, so none
    was fetched, and it was run again without its gene models (8,361 genomes of the 2026-11-15 build)."""
    def runs(a):
        return not genomes.is_done(work, a, loci) or genomes.record_stale(work, a)
    return [j for a, j in sorted(job_map.items()) if annotation.wanted(j)
            and annotation.untried(genomes_folder, j, veupathdb_key)
            and (runs(a) or not genomes.has(work, a, annotation.TABLE)
                 or genomes.better_annotation(work, j))]


def annotate_one(work, genomes_folder, may_fetch, veupathdb_key, job):
    """annotation.annotate_genome in a worker, under the genome's claim (since 2026-11-11: a SLURM array's tasks run the
    pass too) -> (accession, copies compared or None, why it failed or None); compared organelle_mod.ELSEWHERE where
    another build holds the genome or compared it meanwhile."""
    try:
        with genomes.claimed(work, job["accession"]) as held:
            if not held or not annotation.missing(work, job):
                return job["accession"], organelle_mod.ELSEWHERE, None
            return (job["accession"], annotation.annotate_genome(work, job, genomes_folder, may_fetch, veupathdb_key),
                    None)
    except OSError as e:
        return job["accession"], None, str(e)[:100]
    except Exception as e:  # noqa: BLE001  one genome's failure, never the pass' (until 2026-11-08: OSError alone)
        return job["accession"], None, f"{type(e).__name__}: {e}"[:100]


def annotate_pass(opts, job_map, may_fetch):
    """The done genomes with an annotation (NCBI's, Ensembl's or TOGA2's) compared with it (annotation.py: its GFF
    beside the genome, from the fetch stage, or fetched here where may_fetch), the GFF kept for its runs again."""
    # the done genomes read READ_THREADS at once (genomes.prefetch; since 2026-11-11: one after another)
    with genomes.cached_summaries():
        genomes.prefetch(opts.work, [a for a, j in job_map.items() if annotation.wanted(j)])
        todo = [j for _a, j in sorted(job_map.items()) if annotation.missing(opts.work, j)]
    if not todo:
        return
    say(f"gene models: {len(todo)} genomes' calls to compare with their annotation")
    compared, left, elsewhere, failed = 0, 0, 0, []
    progress = progress_of(opts, "genomes compared", [1] * len(todo), "", 1)
    # -j at once, a GFF read on one core each (until 2026-11-08 one at a time, in this process); since 2026-11-19 with
    # --qc_helpers shared with the helper nodes where nothing is fetched (a fetch is the download node's, and no
    # VEuPathDB key goes into the WORK), the genomes another node holds awaited
    args = (opts.work, opts.genomes, may_fetch, opts.veupathdb_key)
    share = None if may_fetch else shared_pass(opts, "annotation_pass")
    end = share("eukore_build:annotate_one", (opts.work, opts.genomes, False, None), todo) if share else None
    try:
        with util.process_pool(opts.jobs) as pool:
            for acc, n, why in qc_mod.shared_results(pool, functools.partial(annotate_one, *args), todo,
                                                     lambda j: j["accession"],
                                                     lambda j: not annotation.missing(opts.work, j),
                                                     wait=end is not None, progress=progress,
                                                     note=lambda: running(opts, progress)):
                if why:
                    failed.append((acc, why))
                    progress.step(1, failed=True)
                    continue
                if n == organelle_mod.ELSEWHERE:
                    elsewhere += 1
                else:
                    compared, left = compared + (n is not None), left + (n is None)
                progress.step(1)
    finally:
        if end:
            end()
    say(f"  {compared} genomes compared, {left} without their annotation beside them (fetched by the next "
        "--stage fetch; a genome run without it is run again with it, genomes.better_annotation), "
        + (f"{elsewhere} by another build, " if elsewhere else "")
        + f"{len(failed)} failed{' (e.g. ' + str(failed[:2]) + ')' if failed else ''}")


def saved_molecules(opts, tmp, accession):
    """The organelle molecules a done genome's metadata scan kept (metadata.ORGANELLE, written with its stats.json),
    or None: the organelle pass reads them, not the genome again (since 2026-11-08). A packed genome's (store.py)
    written into tmp for the pass. Asked by threads (organelle.assembly_pass): read by store.members, outside store's
    lock (since 2026-11-11)."""
    folder = genomes.done_dir(opts.work, accession)
    path = os.path.join(tmp, f"{accession}.{metadata_mod.ORGANELLE}")
    if os.path.isfile(path):
        return path
    got = store.members(folder, (metadata_mod.STATS, metadata_mod.ORGANELLE)) if store.is_packed(folder) else None
    if got is None:  # a folder (or none): its file where it is
        here = os.path.join(folder, metadata_mod.ORGANELLE)
        return here if os.path.isfile(os.path.join(folder, metadata_mod.STATS)) and os.path.isfile(here) else None
    if got[metadata_mod.STATS] is None or got[metadata_mod.ORGANELLE] is None:
        return None
    with open(util.part_of(path), "wb") as fh:
        fh.write(got[metadata_mod.ORGANELLE])
    os.replace(util.part_of(path), path)
    return path


def organelle_genes(opts, src_dir, job_map, ncbi):
    """The organelle genes' sources (eukore/organelle.py): RefSeq's organelle genomes, parsed once, and each species'
    own assembly where RefSeq has neither of its organelles' records (barrnap, nhmmer) -> RefSeq's records chosen,
    {(species taxid, organelle): rows}."""
    folder = os.path.join(opts.work, "organelle")
    chosen = organelle_mod.choose(organelle_mod.refseq_genes(src_dir, folder, ncbi, say), ncbi)
    if not chosen:
        say("WARNING: no RefSeq organelle release (--stage fetch fetches it): organelle genes of the assemblies "
            "alone, and no COX1 among them")
    barrnap, nhmmer = shutil.which("barrnap"), shutil.which("nhmmer")
    if barrnap and nhmmer:
        # an assembly a task, -t at once, each of up to organelle.TASK_THREADS threads (since 2026-11-16; until then
        # one: the 2026-11-16 build's final job waited an hour on one assembly's candidate contigs, at 1 core of 60),
        # the largest first (assembly_pass); with --qc_helpers shared with the helper nodes (since 2026-11-19)
        share = shared_pass(opts, "organelle_pass")
        with pass_files(opts, share) as tmp:  # the packed genomes' molecules, as files for the tools
            organelle_mod.assembly_pass(folder, job_map, lambda a: genomes.genome_file(opts.genomes, a), chosen, ncbi,
                                        barrnap, nhmmer, opts.threads, organelle_mod.task_threads(opts.threads), say,
                                        shutil.which(opts.miniprot) if opts.organelle_models == "miniprot" else None,
                                        saved_of=functools.partial(saved_molecules, opts, tmp),
                                        progress=functools.partial(progress_of, opts, unit="", scale=1),
                                        claim=functools.partial(genomes.claimed, opts.work), share=share)
    else:
        say("WARNING: no barrnap or nhmmer: the assemblies' organelle molecules not searched")
    return chosen


def extras_of(opts, src_dir, ncbi, job_map, assemblies):
    """The intraspecific panel's further assemblies (genomes.intraspecific_jobs; since 2026-11-07) -> {accession: job},
    {} with --intraspecific 0."""
    if not opts.intraspecific:
        return {}
    refseq_rows = sources.read_assemblies(tables(src_dir, "refseq", opts.groups))
    extras = genomes.intraspecific_jobs(ncbi, assemblies, refseq_rows, job_map, genomes.read_panel(),
                                        opts.intraspecific, opts.inside, genomes.read_unavailable(opts.work))
    if extras:
        say(f"intraspecific panel: {len(extras)} further assemblies of "
            f"{len({j['species_taxid'] for j in extras.values()})} species (--intraspecific {opts.intraspecific})")
    return extras


def donors_of(opts, src_dir, ncbi, job_map, assemblies):
    """The rRNA donors (genomes.rrna_donor_jobs; since 2026-11-14) -> {accession: job}, {} with --no_rrna_donors."""
    if getattr(opts, "no_rrna_donors", False):
        return {}
    refseq_rows = sources.read_assemblies(tables(src_dir, "refseq", opts.groups))
    with genomes.cached_summaries():
        genomes.prefetch(opts.work, job_map)
        donors = genomes.rrna_donor_jobs(ncbi, assemblies, refseq_rows, job_map, opts.work, opts.inside,
                                         genomes.read_unavailable(opts.work))
    if donors:
        done = sum(genomes.donor_done(opts.work, a) for a in donors)
        say(f"rRNA donors: {len(donors):,} species' genomes hold no 18S; their next assemblies give it ({done:,} "
            f"extracted, {sum((j.get('size') or 0) for a, j in donors.items() if not genomes.donor_done(opts.work, a)) / 1e9:,.0f} "
            "Gb still to fetch and extract)")
    return donors


def donor_one(args):
    """A pool's task: (job, genome path, WORK, barrnap, ITSx, threads) -> (accession, why it failed or None): the
    donor's rRNA (rrna_hook) into WORK/rrna_donors/<accession>/."""
    job, path, work, barrnap, itsx, threads = args
    acc = job["accession"]
    try:
        with tempfile.TemporaryDirectory() as tmp:
            rrna_hook(path, job, tmp, barrnap, itsx, threads)
            folder = genomes.donor_dir(work, acc)
            os.makedirs(folder, exist_ok=True)
            shutil.copyfile(os.path.join(tmp, "rrna.tsv"), util.part_of(os.path.join(folder, "rrna.tsv")))
            os.replace(util.part_of(os.path.join(folder, "rrna.tsv")), os.path.join(folder, "rrna.tsv"))
        return acc, None
    except Exception as e:  # noqa: BLE001  a donor's failure, never the pool's
        return acc, f"{type(e).__name__}: {e}"


def donor_pass(opts, donors):
    """The rRNA donors fetched and not extracted yet: barrnap and ITSx on each (donor_one), -j at once; their genome
    files kept within --keep_gb, like the plan's genomes (genomes.prune; since 2026-11-16: with --keep_gb deleted
    here, whatever the room)."""
    barrnap, itsx = shutil.which("barrnap"), shutil.which("ITSx")
    todo = [(j, genomes.genome_file(opts.genomes, a), opts.work, barrnap, itsx, opts.threads_per_genome)
            for a, j in sorted(donors.items()) if not genomes.donor_done(opts.work, a)
            and os.path.isfile(genomes.genome_file(opts.genomes, a))]
    if not todo or not barrnap:
        return
    say(f"rRNA donors: {len(todo):,} assemblies' rRNA to extract")
    failed = []
    progress = progress_of(opts, "donors extracted", [t[0].get("size") or 0 for t in todo])
    with util.process_pool(opts.jobs) as pool:
        for acc, why in util.unordered(pool, donor_one, todo, progress, lambda: running(opts, progress)):
            if why:
                failed.append((acc, why))
            progress.step(donors[acc].get("size") or 0, failed=bool(why))
    if failed:
        say(f"  {len(failed)} donors failed (e.g. {failed[:2]})")


def intraspecific_pass(opts, src_dir, ncbi, extras):
    """The panel's further assemblies, run (their BUSCOs and rRNA; no tiara, no held-out calls: panel_settings) with
    the plan's genomes by run_genomes: their organelle molecules searched for every organelle gene; their genome files
    kept within --keep_gb, like the plan's genomes (genomes.prune)."""
    if not extras:
        return
    folder = os.path.join(opts.work, "organelle")
    chosen = organelle_mod.choose(organelle_mod.refseq_genes(src_dir, folder, ncbi, say), ncbi)
    barrnap, nhmmer = shutil.which("barrnap"), shutil.which("nhmmer")
    if barrnap and nhmmer:
        # the packed genomes' molecules written into a folder of the pass' (since 2026-11-11: none was given, and a
        # packed extra still to search stopped the build with a TypeError); since 2026-11-19 each under its genome's
        # claim, with --qc_helpers shared with the helper nodes
        share = shared_pass(opts, "organelle_extras_pass")
        with pass_files(opts, share) as tmp:
            organelle_mod.assembly_pass(folder, extras, lambda a: genomes.genome_file(opts.genomes, a), chosen, ncbi,
                                        barrnap, nhmmer, opts.threads, organelle_mod.task_threads(opts.threads), say,
                                        shutil.which(opts.miniprot) if opts.organelle_models == "miniprot" else None,
                                        every=True, saved_of=functools.partial(saved_molecules, opts, tmp),
                                        progress=functools.partial(progress_of, opts, unit="", scale=1),
                                        claim=functools.partial(genomes.claimed, opts.work), share=share)
    # their genome files kept for a run again, within --keep_gb (genomes.prune; since 2026-11-16: with --keep_gb
    # deleted here, whatever the room, and fetched again by each rerun)


def panel_read(opts, extras):
    """The intraspecific panel's further assemblies' results (intraspecific.collect, their reads at once)."""
    return intraspecific_mod.collect(opts.work, extras, os.path.join(opts.work, "organelle"))


def panel_genomes(genomes_, extras, whole, rows):
    """genomes_ (package.collect's {accession: row}) given the panel's further assemblies with copies (whole) as
    genomes.tsv lists them: source intraspecific, representative f (a row there updated in place) -> genomes_. rows:
    their copies' (intraspecific.collect's), whose contigs tell which assembly was called (genomes.assembly_of)."""
    contig = {r["accession"]: r["contig"] for r in rows}
    for acc, job in extras.items():
        if acc in whole:
            genomes_.setdefault(acc, dict(accession=acc, species_taxid=job["species_taxid"], taxid=job["taxid"],
                                          organism=job.get("organism", "")))
            genomes_[acc].update(source="intraspecific", representative="f", loci=len(whole[acc]),
                                 fetched=genomes.assembly_of(acc, contig.get(acc, ""), job.get("fetch", acc)),
                                 gencode=job.get("gencode", 1))
    return genomes_


def intraspecific_writer(opts, ncbi, extras, collected, records, organelle, vsearch, read=None):
    """The barcode gap (intraspecific.py) -> a package writer of intraspecific/, the extras' genomes.tsv rows set.
    read: panel_read's of the extras, made before (since 2026-12-09: beside the rRNA and organelle steps)."""
    rows, markers, whole, rrna_out, org_out = read if read is not None else panel_read(opts, extras)
    reps = {a: int(g["species_taxid"]) for a, g in collected["genomes"].items() if g["representative"] == "t"}
    panel = {sp: a for a, sp in reps.items() if any(int(j["species_taxid"]) == sp for j in extras.values())}
    rep_markers = collections.defaultdict(dict)
    for (acc, locus), seq in collected.get("cds", {}).items():
        if acc in panel.values():
            rep_markers[acc][locus] = seq
    by_acc = collections.defaultdict(list)
    for _name, seq, row in records:
        by_acc[row.get("accession")].append(dict(kind=row["kind"], sequence=seq, regions=row.get("regions_list"),
                                                 lsu_complete=row.get("lsu_complete") in (True, "t")))
    for acc in panel.values():
        rep_markers[acc].update(intraspecific_mod.first_rrna(by_acc.get(acc, [])))
    org_by_sp = collections.defaultdict(list)
    for _name, seq, row in organelle:
        org_by_sp[int(row["species_taxid"])].append(dict(row, sequence=seq))
    for sp, acc in panel.items():
        rep_markers[acc].update(intraspecific_mod.organelle_seqs(org_by_sp.get(sp, [])))
    # the other species' copies the representatives' nearest is measured against (the BUSCOs': qc.check's already)
    others = collections.defaultdict(dict)
    for acc, sp in reps.items():
        for marker, seq in intraspecific_mod.first_rrna(by_acc.get(acc, [])).items():
            others[marker][f"{sp}|{acc}"] = seq
    for sp, rows_ in org_by_sp.items():
        for marker, seq in intraspecific_mod.organelle_seqs(rows_).items():
            others[marker][f"{sp}|org"] = seq
    # its nearest other species' identity and shared rank (qc.check's; the rank since 2026-11-09: resolved against a
    # congener alone)
    inter = {(reps[r["accession"]], r["locus"]): None if r.get("nearest_id") is None else
             (r["nearest_id"], r.get("nearest_depth")) for r in collected["copy_rows"]
             if r["accession"] in panel.values()}
    species_of = dict(reps, **{a: int(j["species_taxid"]) for a, j in extras.items()})
    gap = intraspecific_mod.barcode_gap(panel, rep_markers, markers, species_of, inter, others, ncbi, vsearch,
                                        opts.threads, {sp: groups_mod.group_of(ncbi, sp) for sp in panel})
    panel_genomes(collected["genomes"], extras, whole, rows)
    say(f"intraspecific: {len(whole)} further assemblies of {len(panel)} species, {len(gap)} barcode gaps")
    return functools.partial(intraspecific_mod.write, rows=rows, whole=whole, rrna_out=rrna_out, org_out=org_out,
                             gap_rows=gap)


@contextlib.contextmanager
def timed(stages, step, opts=None):
    """A step of the package stage, its seconds added to stages ([(step, seconds)]: benchmarks' stages.tsv). Since
    2026-11-11 said when it begins and ends, and with opts every --report_minutes while it runs (with opts.usage's
    cores, memory and disk): until then a step of hours (the copies' vsearch checks) said nothing at all."""
    started = time.time()
    usage = getattr(opts, "usage", None)
    say(f"package: {step} ..")
    stop = threading.Event()

    def beat(every):
        while not stop.wait(every):
            say(f"  {step}: {util.duration(time.time() - started)} so far" + (usage.line() if usage else ""))
    heart = None
    if opts is not None:
        heart = threading.Thread(target=beat, args=(max(1.0, opts.report_minutes * 60),), daemon=True)
        heart.start()
    try:
        yield
    finally:
        stop.set()
        if heart is not None:
            heart.join()
    seconds = time.time() - started
    stages.append((step, seconds))
    say(f"package: {step}: took {util.duration(seconds)}" + (usage.line() if usage else ""))


def reference_screen(opts, src_dir, ncbi):
    """The reference screen of the user's MIDORI2 files (eukore/refscreen.py; since 2026-11-10): their records that
    are another organism's gene, a chimera of two organisms' or another gene, told by their windows against RefSeq's
    organelle genes and the other species' records -> (calls, counts), or None where it is not run (no --midori2,
    --no_reference_screen, no minimap2 or vsearch). Kept in WORK/reference_screen/<key>/ (calls.tsv, KSGP's lists
    drop.tsv, trim.tsv and review.tsv, counts.json), the key the files', RefSeq's release's, the taxdump's and the
    screen's version: a rerun reads it."""
    if not opts.midori2 or opts.no_reference_screen:
        return None
    minimap2, vsearch = shutil.which(opts.minimap2), shutil.which("vsearch")
    if not minimap2 or not vsearch:
        say(f"WARNING: no {opts.minimap2 if not minimap2 else 'vsearch'}: MIDORI2's records not screened "
            "(eukore/refscreen.py), every one names its species")
        return None
    # RefSeq's release as organelle.refseq_genes keys its genes: its files' sizes and the parser's rules and version
    # (since 2026-12-23; its list of names alone until then, the same in every release)
    release = organelle_mod.release_files(src_dir)
    # since 2026-11-16 each species' longest realistic record of each gene alone (organelle.midori2_choice)
    stamp = [refscreen.VERSION, util.md5(os.path.join(src_dir, "taxdump.tar.gz")),
             f"{organelle_mod.release_sizes(release)}{organelle_mod.rules_text()}{organelle_mod.CACHE_VERSION}"
             if release else "-"] + [util.md5(p) for p in opts.midori2] + \
        [f"choice{organelle_mod.CHOICE_RECORD}:{sorted(organelle_mod.MIDORI2_LENGTHS.items())}"]
    folder = os.path.join(opts.work, "reference_screen", hashlib.md5(",".join(stamp).encode()).hexdigest()[:10])
    kept, chosen_file = os.path.join(folder, "counts.json"), os.path.join(folder, "chosen.tsv")
    if os.path.isfile(kept) and os.path.isfile(chosen_file):
        with open(kept) as fh:
            counts = json.load(fh)
        calls = refscreen.read_calls(os.path.join(folder, "calls.tsv"))
        say(f"reference screen: {folder} is there ({counts.get('action_drop', 0):,} records dropped)")
        return calls, counts, read_choice(chosen_file)
    rows = organelle_mod.refseq_genes(src_dir, os.path.join(opts.work, "organelle"), ncbi, say)
    if not rows:
        say("WARNING: no RefSeq organelle release (--stage fetch fetches it): MIDORI2's records are screened against "
            "one another alone")
    os.makedirs(folder, exist_ok=True)
    choice, choice_counts = organelle_mod.midori2_choice(opts.midori2, ncbi, log=say)
    keep = collections.defaultdict(set)
    for (gene, _sp), accession in choice.items():
        keep[gene].add(accession)
    calls, counts = refscreen.screen([refscreen.midori2_source(p, keep[labels.midori2_gene(p)])
                                      for p in opts.midori2],
                                     list(refscreen.trusted_records(rows)), ncbi, minimap2, vsearch, opts.threads,
                                     tmp=folder, log=say)
    counts.update({f"choice {k}": v for k, v in choice_counts.items()})
    refscreen.write_lists(folder, calls)
    for line in refscreen.summary(calls, counts, opts.midori2).splitlines():
        say(line)
    with open(util.part_of(chosen_file), "w", newline="\n") as fh:
        fh.write("gene\tspecies_taxid\taccession\n")
        fh.writelines(f"{g}\t{sp}\t{a}\n" for (g, sp), a in sorted(choice.items()))
    os.replace(util.part_of(chosen_file), chosen_file)
    with open(util.part_of(kept), "w", newline="\n") as fh:  # last: what tells a later run the screen is there
        json.dump(dict(counts), fh, indent=1)
    os.replace(util.part_of(kept), kept)
    return calls, dict(counts), choice


def read_choice(path):
    """The reference screen's chosen.tsv -> {(gene, species taxid): accession} (organelle.midori2_choice's)."""
    with open(path) as fh:
        next(fh)
        return {(g, int(sp)): a for g, sp, a in (line.rstrip("\n").split("\t") for line in fh if line.strip())}


SCREEN_OPTS = ("midori2", "no_reference_screen", "minimap2", "work", "threads")


def screen_alone(fields, src_dir):
    """reference_screen in a process of its own (a spawned one's task; since 2026-11-16): its result kept in WORK, for
    the package stage to read (reference_screen again). The screen's own Python (4 million MIDORI2 records' windows
    written and their hits read) ran as a thread of the package stage's process beside the copies' collection, and
    each slowed the other (the 2026-11-16 build's collection: 27 minutes, 6 in the 2026-11-14 one). fields: the
    options it reads (SCREEN_OPTS)."""
    opts = types.SimpleNamespace(**fields)
    ncbi = ncbi_mod.Ncbi(os.path.join(src_dir, "taxdump.tar.gz"))
    return reference_screen(opts, src_dir, ncbi) is not None


def reference_screen_apart(opts, src_dir, ncbi):
    """reference_screen made in a spawned process (screen_alone), then read here from WORK -> its (calls, counts), or
    None; where the process fails, made here as before."""
    fields = {k: getattr(opts, k, None) for k in SCREEN_OPTS}
    try:
        with concurrent.futures.ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as apart:
            apart.submit(screen_alone, fields, src_dir).result()
    except Exception as e:  # noqa: BLE001  made here instead: the screen is the same
        say(f"WARNING: the reference screen's own process failed ({type(e).__name__}: {e}): made in this one")
    return reference_screen(opts, src_dir, ncbi)


def databases_of(src_dir, ncbi, references, inside=None):
    """{name: NCBI species} of the other references the build read, for overlap.tsv: PR2, EUKARYOME's long reads and
    KSGP (labels.references, by their species names) and ROD (by its taxids); benchmarks.paper adds the species of
    EUKARYOME's SSU set."""
    out = benchmarks.reference_species(references, ncbi, inside)
    rod = sources.ready(src_dir, "ROD")
    if rod:
        taxa = {ncbi.species_of(int(r["taxid"])) for r in sources.rod_operons(rod) if r.get("taxid", "").isdigit()}
        out["ROD"] = {sp for sp in taxa if sp and ncbi.rank.get(sp) == "species" and (inside is None or inside(sp))}
    return out


EVALUATION_TABLES = ("manifest.json", "species.tsv", "genomes.tsv", "busco/loci.tsv", "intraspecific/barcode_gap.tsv")
EVALUATION_WORK = ("failed.tsv", genomes.GENOME_SET, genomes.SUPERSEDED)
EVALUATION_LOG_BYTES = 20_000_000  # of each log, its last bytes


def evaluation_bundle(opts, package_dir):
    """OUT/Eukore_<version>_evaluation.tar.gz (since 2026-11-12): what it takes to judge a run away from the cluster,
    tens of MB: the run report (eukore/run_report.py: the plan's genomes done, failed and why, the package's weak
    points), the package's manifest, species.tsv, genomes.tsv, busco/loci.tsv and its benchmarks/ tables, WORK's
    failed.tsv, genome_set.tsv and superseded.tsv, and the logs EUKORE_LOGS names (colon-separated; tools/eukore.sh's
    final job gives its own), each's last EVALUATION_LOG_BYTES. A failure is said, never the build's end -> its path or
    None."""
    import io  # noqa: PLC0415
    import tarfile  # noqa: PLC0415
    from eukore import run_report  # noqa: PLC0415
    base = os.path.basename(os.path.normpath(package_dir))
    path = os.path.join(opts.out, f"{base}_evaluation.tar.gz")
    started = time.time()
    try:
        text = run_report.report(opts.work, package_dir, opts.genomes, opts.threads)
    except Exception as e:  # noqa: BLE001
        text = f"# Eukore run report\n\nThe report failed: {type(e).__name__}: {e}\n"
    try:
        with tarfile.open(util.part_of(path), "w:gz") as tar:
            def add_bytes(name, data):
                info = tarfile.TarInfo(f"{base}_evaluation/{name}")
                info.size, info.mtime = len(data), int(time.time())
                tar.addfile(info, io.BytesIO(data))
            add_bytes("run_report.md", text.encode())
            for name in EVALUATION_TABLES:
                if os.path.isfile(os.path.join(package_dir, name)):
                    tar.add(os.path.join(package_dir, name), f"{base}_evaluation/package/{name}")
            bench = os.path.join(package_dir, benchmarks.FOLDER)
            for name in sorted(os.listdir(bench)) if os.path.isdir(bench) else ():
                if os.path.isfile(os.path.join(bench, name)):
                    tar.add(os.path.join(bench, name), f"{base}_evaluation/package/{benchmarks.FOLDER}/{name}")
            for name in EVALUATION_WORK:
                if os.path.isfile(os.path.join(opts.work, name)):
                    tar.add(os.path.join(opts.work, name), f"{base}_evaluation/work/{name}")
            for log in filter(None, os.environ.get("EUKORE_LOGS", "").split(":")):
                if os.path.isfile(log):
                    with open(log, "rb") as fh:
                        fh.seek(max(0, os.path.getsize(log) - EVALUATION_LOG_BYTES))
                        add_bytes(f"logs/{os.path.basename(log)}", fh.read())
        os.replace(util.part_of(path), path)
    except OSError as e:
        say(f"WARNING: no evaluation bundle ({e})")
        with contextlib.suppress(OSError):
            os.remove(util.part_of(path))
        return None
    say(f"evaluation bundle: {path} ({os.path.getsize(path) / 1e6:.1f} MB, {time.time() - started:.0f} s): the run "
        "report, the package's tables and benchmarks, WORK's failures; copy it into local/ of the checkout to have it "
        "looked at")
    return path


def measure(part, opts, src_dir, ncbi, collected, vsearch, stages, fates=None, references=()):
    """The package's own benchmarks (eukore/benchmarks.py) into its unfinished folder -> summary.json's figures, or
    None where they failed: a benchmark never stops the package. fates: genomes.fates (selection.tsv); references:
    labels.references (overlap.tsv). Since 2026-11-12 the comparisons with other references, the read benchmark and
    the figures are benchmarks/'s, run on the finished package (benchmarks/README.md)."""
    nearest = {(r["accession"], r["locus"]): (r.get("nearest_id"), r.get("nearest_depth"))
               for r in collected["copy_rows"]} if vsearch else None
    inside = opts.inside if opts.wanted is not None else None
    try:
        return benchmarks.run(part, ncbi, odb_mod.folder_of(src_dir), vsearch, opts.threads, opts.work, nearest,
                              stages, log=say, fates=fates, inside=inside,
                              databases=databases_of(src_dir, ncbi, references, inside),
                              marker_folder=markers_of(opts, src_dir),
                              clades=len(opts.wanted) if opts.wanted is not None else None,
                              # the 18S resolution's search reported, kept and shared (since 2026-11-14)
                              progress=functools.partial(progress_of, opts, unit=""),
                              searches=qc_searches(opts, "benchmarks", prune=False) if vsearch else None)
    except (Exception, util.WorkerDied) as e:  # noqa: BLE001
        say(f"WARNING: the benchmarks failed ({type(e).__name__}: {e}): the package is written without them")
        shutil.rmtree(os.path.join(part, benchmarks.FOLDER), ignore_errors=True)
        return None


def clades(spec):
    """--species: NCBI taxids, comma-separated or a file of one per line (# comments) -> a set, or None (all)."""
    if not spec:
        return None
    if os.path.isfile(spec):
        with open(spec) as fh:
            spec = ",".join(line.split("#")[0].split("\t")[0].strip() for line in fh)
    return {int(t) for t in spec.split(",") if t.strip()}


def inside_of(ncbi, wanted):
    """A test of a taxid: inside one of the clades `wanted` (None: every taxid is)."""
    if wanted is None:
        return lambda t: True

    def inside(t):
        if t in (None, "", "-"):
            return False
        t = int(t)
        return any(a in wanted for a in ncbi.ancestors(ncbi.merged.get(t, t)))
    return inside


def at_a_time(work, items, n):
    """work(item) of each item, n at a time in threads (downloads: urllib and zlib let go of the GIL) -> their futures as
    they finish. A stop (Ctrl-C) drops those not started instead of waiting for them all."""
    pool = concurrent.futures.ThreadPoolExecutor(max(1, n))
    util.STOP.clear()
    try:
        yield from concurrent.futures.as_completed([pool.submit(work, item) for item in items])
    except BaseException:
        util.STOP.set()  # the running downloads end at their next try, not begun again
        raise
    finally:
        pool.shutdown(wait=True, cancel_futures=True)


def scratch_problem(path):
    """Why --local_tmp's folder can't be used (made where not there, then written in), or None. A SLURM job's
    $SLURM_LOCAL_SCRATCH may be named where the job asked for no local disk, its folder then not made."""
    try:
        os.makedirs(path, exist_ok=True)
    except OSError as e:
        return f"{path}: {e.strerror} (a job's local scratch is there only where the job asks for it: --localscratch)"
    if not os.access(path, os.W_OK | os.X_OK):
        return f"{path}: not writable"
    return None


def command_of(argv):
    """The command line as a shell takes it, a VEuPathDB key on it hidden (a log is read by others)."""
    words, hide = [os.path.abspath(__file__)], False
    for w in argv:
        flag, eq, _key = w.partition("=")
        if hide:
            words.append("HIDDEN")
            hide = False
            continue
        if len(flag) > 4 and "--veupathdb_key".startswith(flag):  # argparse takes a flag's unique prefix too
            if eq:
                words.append(flag + "=HIDDEN")
                continue
            hide = True
        words.append(shlex.quote(w))
    return " ".join(words)


def separate_genomes(opts):
    """Whether --genomes puts the genomes elsewhere than OUT/genomes."""
    return os.path.abspath(opts.genomes) != os.path.abspath(os.path.join(opts.out, "genomes"))


def separate_sources(opts):
    """Whether --sources puts the sources elsewhere than WORK/sources."""
    return os.path.abspath(opts.sources) != os.path.abspath(os.path.join(opts.work, "sources"))


def banner(opts, argv, whence):
    """The run's opening lines on STDOUT (since 2026-11-08): Eukore's version, where and when, the command, what each
    stage of the run will do and with what (the folders, the genome set, the cores, memory and downloads)."""
    stages = opts.stages
    package_dir = f"Eukore_{opts.version}"
    does = {
        "fetch": "the sources" + (" (their tables fetched again: --refresh)" if opts.refresh else "")
                 + ", then each species' genome and gene models into "
                 + ("--genomes" if separate_genomes(opts) else "OUT/genomes"),
        "process": "each genome's loci called and its rRNA extracted"
                   + (", then the organelle genes and gene models under each genome's claim (--genomes_only: the "
                      "passes over all genomes left to a run without it)" if opts.genomes_only
                      else ", then the organelle genes"),
        "package": "the checks across species" + (", FCS-GX's screen" if opts.fcs_gx_db else "")
                   + ("" if opts.no_prokaryote_screen else ", the copies' prokaryote screen")
                   + ("" if opts.no_species_pairs else ", the species pairs")
                   + (", protal's genome sketch (--protal" + (", a job of its own: --protal_job)"
                                                                 if opts.protal_job else ")") if opts.protal else "")
                   + ("" if opts.no_benchmarks else ", the benchmarks") + f", then OUT/{package_dir}/"
                   + ("" if opts.no_release else " and OUT/release/ (the website's data, the release's bundles)"),
        "release": f"OUT/release/ of OUT/{package_dir}/: the website's data and the release's bundles, BGZF",
        "sketch": "protal's genome sketch and its contig screen of the package stage's request "
                  "(WORK/protal_sketch/job/; --protal_job)",
        "amend": (f"only the genomes of OUT/{package_dir}/'s protal sketch the prune deleted fetched again "
                  "(--amend_fetch)" if opts.amend_fetch else
                  f"OUT/{package_dir}/ given "
                  + ", ".join(w for w, on in (("protal's genome sketch", opts.protal),
                                              ("the copies' prokaryote screen", not opts.no_prokaryote_screen),
                                              ("the species pairs", not opts.no_species_pairs)) if on)
                  + ", its manifest written anew" + ("" if opts.no_release else ", then OUT/release/"))}
    if opts.wanted is None:
        species = "every species of the groups"
    else:
        taxids = sorted(opts.wanted)
        species = (f"a trial: the clades of {len(taxids)} taxids ({', '.join(map(str, taxids[:5]))}"
                   + (", ..." if len(taxids) > 5 else "") + ")")
    rows = [("stage", opts.stage + (": " + " -> ".join(stages) if len(stages) > 1 else ""))]
    rows += [(f"  {s}", does[s]) for s in stages]
    rows += [("groups", ", ".join(opts.groups)), ("species", species),
             ("loci", (f"the BUSCOs of --loci {opts.loci}" if opts.loci else f"every BUSCO of {odb_mod.LINEAGE}")
              + ("" if opts.no_markers else ", and Eukore's markers")),
             ("build_dir", os.path.abspath(opts.work) + (f"; the sources in {os.path.abspath(opts.sources)} (--sources)"
                                                         if separate_sources(opts) else "")),
             ("out", os.path.abspath(opts.out) + (f"; the genomes in {os.path.abspath(opts.genomes)} (--genomes)"
                                                  if separate_genomes(opts) else ""))]
    if opts.scratch:
        rows.append(("local_tmp", os.path.abspath(opts.scratch)))
    cores = f"{opts.threads}"
    if "process" in stages:
        cores += f"; {opts.jobs} genomes at a time, {opts.threads_per_genome} threads each"
    if "fetch" in stages:
        cores += f"; {max(1, opts.downloads)} downloads at a time ({'curl' if util.CURL else 'urllib'})"
    rows.append(("threads", cores))
    if "process" in stages:
        rows.append(("memory", f"{util.size_text(opts.memory)} for the genomes' runs ("
                     + (whence if opts.memory_gb else f"{MEMORY_SHARE:.0%} of {whence}") + ")" if opts.memory else
                     "not known (--memory_gb): -j genomes at once whatever their sizes"))
    if "package" in stages:
        rows.append(("genomes", "every one kept (no --keep_gb)" if opts.keep_gb is None else
                     f"cut back to {opts.keep_gb:g} GB (--keep_gb)"))
    off = [what for what, flag in (("rescue pass", opts.no_rescue), ("transcriptomes", opts.no_tsa),
                                   ("tiara", opts.no_tiara), ("sketches", opts.no_sketches),
                                   ("same-species merge", getattr(opts, "no_species_merge", False)),
                                   ("isolate twins' drop", getattr(opts, "keep_isolate_twins", False)),
                                   ("benchmarks", opts.no_benchmarks),
                                   ("intraspecific panel", not opts.intraspecific)) if flag]
    if off:
        rows.append(("off", ", ".join(off)))
    rows.append(("record", f"genome record {genomes.GENOME_RECORD}: "
                 + ("every done genome stamped with it, its calls kept (--reversion)" if opts.reversion else
                    "a done genome of an older one is run again")))
    # the steps' versions (since 2026-11-19): a kept result of another MAJOR is made again
    rows.append(("steps", versions.text()))
    rule = "=" * 100
    return "\n".join([rule, f" Eukore {__version__}: the standalone eukaryote reference's build",
                      f" {datetime.datetime.now():%Y-%m-%d %H:%M:%S} on {socket.gethostname()} (pid {os.getpid()}), "
                      f"Python {sys.version.split()[0]}",
                      " " + command_of(sys.argv[1:] if argv is None else argv), "-" * 100]
                     + [f" {k:<10}{v}" for k, v in rows] + [rule])


# the folders' flags before 2026-11-09, still taken as they were: --work is --build_dir, --scratch --local_tmp (so that
# a script's --scratch $SLURM_LOCAL_SCRATCH stays the runs' temporary files)
RENAMED = {"--work": "--build_dir", "--scratch": "--local_tmp"}


STAGES = ("fetch", "process", "package")  # in the build's order


def python_problem(version=None, filtered=None):
    """Why this Python can not run the build, or None (since 2026-11-10: said hours in, by the first use). The
    sources' archives are unpacked with tarfile's extraction filter (odb.py: filter="data"), which Python has from
    3.12, and from 3.11.4, 3.10.12 and 3.9.17 of the older lines."""
    import tarfile  # noqa: PLC0415
    version = sys.version_info if version is None else version
    filtered = hasattr(tarfile, "data_filter") if filtered is None else filtered
    if tuple(version[:2]) < (3, 9) or not filtered:
        return (f"Python {'.'.join(str(v) for v in version[:3])}: the build needs tarfile's extraction filter "
                "(Python 3.12, or the security releases 3.11.4, 3.10.12 and 3.9.17 on)")
    return None


def stages_of(text):
    """--stage's stages, in the build's order: `all` (every one), one stage, or stages that follow one another
    (`process,package`, `fetch,process`; since 2026-11-10), or `release` alone -> a tuple; None where it is none of
    these (`fetch,package`, `package,process`, a name unknown)."""
    names = tuple(s.strip() for s in text.split(","))
    if names == ("all",):
        return STAGES
    if names in (("release",), ("amend",), ("sketch",)):
        return names
    if names[0] in STAGES:
        first = STAGES.index(names[0])
        if names == STAGES[first:first + len(names)]:
            return names
    return None


def renamed(argv):
    """argv with the flags' old names (RENAMED) as their new ones, `--work=DIR` too."""
    out = []
    for a in argv:
        flag, eq, value = a.partition("=")
        out.append(RENAMED[flag] + eq + value if flag in RENAMED else a)
    return out


def main(argv=None):
    with contextlib.ExitStack() as held:  # the fetch stage's lock (util.single_run), let go however the run ends
        return _main(argv, held)


def _main(argv, held):
    p = argparse.ArgumentParser(description=f"Eukore {__version__}. " + __doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-V", action="version", version=f"Eukore {__version__}", help="Eukore's own version, and exit")
    p.add_argument("--build_dir", dest="work", metavar="WORK", required=True,
                   help="the build's own folder, kept for the whole build and every rerun: the sources the fetch stage "
                        "gets (sources/, unless --sources), each genome's results (done/<accession>/: a full build's weeks of runs), "
                        "the package stage's caches. Not a scratch folder: a file system that keeps its files "
                        "(--work before 2026-11-09)")
    p.add_argument("--out", required=True,
                   help="what the build makes: Eukore_<version>/ (the package), release/ (the website's data and the "
                        "downloads) and genomes/ (unless --genomes)")
    p.add_argument("--genomes", metavar="DIR",
                   help="the genomes' folder: the fetch stage downloads each species' genome, its gene models and "
                        "NCBI's assembly report into it, the process stage reads them from it, the package stage cuts "
                        "it back to --keep_gb (default OUT/genomes). Give every stage the same")
    p.add_argument("--sources", metavar="DIR",
                   help="the sources' folder: the fetch stage downloads into it what every other stage reads (NCBI's "
                        "taxonomy and assembly tables, BUSCO's dataset, the marker set, the references' files; "
                        "default WORK/sources). A folder of its own keeps them on a file system that keeps its files "
                        "while WORK is elsewhere; builds may share it, one fetch at a time (since 2026-11-11). Give "
                        "every stage the same")
    p.add_argument("--stage", default="all", metavar="STAGE[,STAGE]",
                   help="fetch, process or package; all (the default): the three in turn; stages that follow one "
                        "another, comma-separated, in one run (process,package: a cluster's last job, one plan for "
                        "both; since 2026-11-10); release: OUT/release/ (the website's data and the downloads) of a "
                        "finished OUT/Eukore_<version>/ again, which the package stage writes last; amend (since "
                        "2026-11-28): a finished OUT/Eukore_<version>/ given what a package of format 8 holds, in "
                        "place: protal's genome sketch (--protal; the genomes the prune deleted fetched first by "
                        "--stage amend --amend_fetch), the copies' prokaryote screen and the species pairs "
                        "(eukore/amend.py), then OUT/release/ again unless --no_release; sketch (since 2026-12-09): "
                        "protal's sketch and its contig screen of the request a package stage's --protal_job wrote "
                        "in WORK/protal_sketch/job/ (tools/eukore.sh sketch's job)")
    p.add_argument("--genomes_only", action="store_true",
                   help="with --stage process: run the genomes, then the passes that take one genome at a time under "
                        "its claim (since 2026-11-10: the backfill with its clade hold-outs, the assembly metadata, "
                        "the done folders' packing; since 2026-11-11 the organelle genes and the gene models' "
                        "comparison, without fetching), and stop: the passes over all genomes (intraspecific panel, "
                        "gene models to fetch) left to a process run without it. For several runs on one "
                        "WORK (a SLURM array: the genome claims share the genomes and those passes out); one run "
                        "without it after them all (--stage process,package: it waits for the genomes the others "
                        "still run, runs what they left, then makes the passes and the package; tools/eukore.sh "
                        "submits both)")
    p.add_argument("--done_folders", action="store_true",
                   help="keep each genome's results as a folder of 8-14 small files (WORK/done/<accession>/, as every "
                        "build before 2026-11-10) rather than one file (WORK/done/<accession>.zip, the default: far "
                        "fewer files on a shared file system; a WORK of folders is read as it is and packed by the "
                        "process stage)")
    p.add_argument("--no_release", action="store_true",
                   help="the package stage writes no OUT/release/ (the website's data and the downloads: a second "
                        "copy of the package, compressed)")
    p.add_argument("--version", default=datetime.date.today().strftime("%Y.%m"), help="the package's version (YYYY.MM)")
    p.add_argument("--groups", default=",".join(sources.ASSEMBLY_GROUPS),
                   help=f"NCBI's assembly groups whose species the package holds (default all: "
                        f"{','.join(sources.ASSEMBLY_GROUPS)}; e.g. fungi,protozoa first)")
    p.add_argument("--keep_gb", type=float,
                   help="the genomes kept in OUT/genomes (--genomes) by the package stage, GB, cut back to it before "
                        "the package is written (so that genomes.tsv says which are kept; the build may hold more "
                        "while it works), the rRNA donors' and the intraspecific panel's with the rest; with it, a "
                        "superseded assembly's genome file is deleted once the new one is done too (default: no genome "
                        "file deleted; until 2026-11-08 1000)")
    p.add_argument("--loci", help="call only these BUSCOs (a file, one per line or a loci table's first column; "
                                  "default: every BUSCO of the dataset)")
    p.add_argument("--species", help="a partial build (a trial run): only the species inside these NCBI taxids' clades, "
                                     "comma-separated or a file of one per line; the manifest records them")
    p.add_argument("--miniprot", default="miniprot")
    p.add_argument("--minimap2", default="minimap2", help="minimap2, the reference screen's aligner (--midori2)")
    p.add_argument("--hmmsearch", default="hmmsearch")
    p.add_argument("--fcs_gx_db", help="NCBI FCS-GX's database (the gxdb folder's prefix, ~470 GB, best copied to "
                                       "/dev/shm; a node of ~512 GB): the package stage screens each genome's windows "
                                       "around its copies (copies.tsv's fcs)")
    p.add_argument("--run_gx", default="run_gx", help="FCS-GX's runner (bioconda's ncbi-fcs-gx)")
    p.add_argument("--tiara", default="tiara", help="tiara, which classifies the windows around the copies (default: "
                                                    "tiara on the PATH, else none; envs/tiara.yaml's, as it needs a "
                                                    "Python of 3.9 or older)")
    p.add_argument("--no_tiara", action="store_true", help="do not classify the windows around the copies")
    p.add_argument("--sourmash", default="sourmash", help="sourmash, which sketches each genome before the prune "
                                                          "(metadata/sketches.zip; default: sourmash on the PATH, else "
                                                          "none)")
    p.add_argument("--no_sketches", action="store_true", help="no sourmash sketches of the genomes (and so no "
                                                              "same-species merge)")
    p.add_argument("--no_species_merge", action="store_true",
                   help="no same-species merge (default since 2026-11-20: within each genus the species' genomes are "
                        "compared by their sourmash sketches, and an isolate-named species, '<Genus> sp. <isolate>', "
                        "whose genome is 95%% ANI or more to a named species', 70%% of it or more held there, is "
                        "merged into it: its genome that species' further genome; named pairs and hybrids written to "
                        "review; metadata/species_merges.tsv, eukore/same_species.py)")
    p.add_argument("--no_prokaryote_screen", action="store_true",
                   help="no prokaryote screen of the copies (default since 2026-11-28: each copy's window against "
                        "GTDB's species representatives' sourmash sketches, which the fetch stage downloads, ~4 GB; a "
                        "copy whose window a GTDB genome holds is low, flagged prokaryote; prokaryote_screen.tsv, "
                        "eukore/prokaryote_screen.py)")
    p.add_argument("--no_marker_screen", action="store_true",
                   help="no marker screen of protal's sketch genomes' contigs (default since 2026-12-20, with --protal "
                        "and the prokaryote screen: each contig of 1 kb to 10 Mb searched by DIAMOND blastx against "
                        "GTDB's marker proteins, one genome a genus, ~10 GB the fetch stage downloads; a contig whose "
                        "marker genes cluster in one GTDB order is a prokaryote's, left out of the sketch: "
                        "metadata/prokaryote_contigs.tsv, eukore/prokaryote_markers.py); also no such download")
    p.add_argument("--no_species_pairs", action="store_true",
                   help="no species pairs table (default since 2026-11-28: the species whose copies are 98%% alike "
                        "or more, across genera, with the genomes' ANI and what NCBI's, Open Tree's and EUKARYOME's "
                        "taxonomies say of them; metadata/species_pairs.tsv, eukore/species_pairs.py)")
    p.add_argument("--keep_isolate_twins", action="store_true",
                   help="keep the isolate twins (default since 2026-12-09: an isolate-named species whose copies are "
                        "98%% alike or more at the median over 64 shared loci or more to a named species' and that "
                        "the same-species merge did not merge is left out, and of isolates twinned only with each "
                        "other the best genome's kept; metadata/species_dropped.tsv, eukore/dropped.py; needs the "
                        "species pairs)")
    p.add_argument("--amend_fetch", action="store_true",
                   help="with --stage amend: only fetch the package's genomes protal's sketch takes that are not in "
                        "--genomes (the prune deleted them), --downloads at a time, on a node with internet; then "
                        "--stage amend --protal BIN makes the sketch on a compute node")
    p.add_argument("--protal", metavar="BIN",
                   help="protal, which makes its genome sketch of the package's species before the prune (BIN sketch, "
                        "on -t threads; metadata/protal_sketch.bin, which protal's database builds merge into their "
                        "own; kept in WORK/protal_sketch/ for a rerun; since 2026-11-19; protal 2.3.10 or later since "
                        "2026-11-20). For all eukaryotes ~490 M entries, ~5.9 GB in the package (a release download of "
                        "its own). Since 2026-11-29, with protal 2.5.59 or later, BIN sketch --memory_gb: the build's "
                        "memory (--memory_gb) less its own, every round's candidates as many as that holds (the same "
                        "sketch in far fewer rounds, each of which reads every genome again); an older protal takes 4 "
                        "x a species' entries a round (~37 GB). Default: none made (protal is not looked for on the "
                        "PATH)")
    p.add_argument("--protal_sketch_kmers", type=int, default=protal_sketch.KMERS, metavar="N",
                   help="the protal sketch's entries for a species whose genome is --protal_sketch_mb Mb, growing with "
                        "its genome's size to the power --protal_sketch_exponent, at least N, no upper bound (protal "
                        "sketch --kmers, --kmers_min; default %(default)s: 6,600 for a genome of 12 Mb, 16,700 for 500 "
                        "Mb, 26,200 for 3 Gb; protal's database build takes them all)")
    p.add_argument("--protal_sketch_mb", type=int, default=protal_sketch.MB, metavar="MB",
                   help="the genome size, Mb, that has --protal_sketch_kmers entries (protal sketch --kmers_mb; "
                        "default %(default)s: a prokaryote's)")
    p.add_argument("--protal_sketch_exponent", type=float, default=protal_sketch.EXPONENT, metavar="A",
                   help="the power of the genome's size over --protal_sketch_mb that scales its entries (protal sketch "
                        "--kmers_exponent; since 2026-11-20; default %(default)s: a genome 10,000 times the size has 10 "
                        "times the entries; 1: in proportion)")
    p.add_argument("--protal_job", metavar="CMD",
                   help="with --protal: protal's sketch and its contig screen made by a job of its own, which CMD "
                        "submits (its stdout's last line the SLURM job's id; tools/eukore.sh's `bash eukore.sh "
                        "sketch`, which runs --stage sketch), once the BUSCO checks and the intraspecific panel are "
                        "read, beside the package stage's rRNA, organelle and species steps; the package stage waits "
                        "for it before the prune, a job still pending then cancelled and the sketch made in the "
                        "package stage, as before (since 2026-12-09). Default: made in the package stage, after its "
                        "other steps")
    p.add_argument("--refresh", action="store_true",
                   help="fetch again what chooses the genomes and their gene models (NCBI's assembly tables, its "
                        "FCS-GX and ANI reports, Ensembl's, VEuPathDB's and TOGA2's indexes): a species' newer or "
                        "better genome is fetched and its old file deleted once the new one is done; a done genome "
                        "with better gene models than its run took is run again")
    p.add_argument("--veupathdb_key", default=os.environ.get(annotation.VEUPATHDB_KEY),
                   help="a VEuPathDB user's API key (its profile's Web Service Access), for VEuPathDB's gene models "
                        f"(default the environment's {annotation.VEUPATHDB_KEY}, the safer way: a key on the command "
                        "line is seen by every user of the node; without, none of its); sent to VEuPathDB's sites "
                        "alone, over https")
    p.add_argument("--no_rescue", action="store_true", help="no rescue pass of the BUSCOs miniprot missed (loci.py: "
                                                            "their HMMs in the genome's six-frame ORFs place them)")
    p.add_argument("--held_out_ranks", default=",".join(genomes.HELD_OUT_RANKS),
                   help="the clade hold-out of the OrthoDB benchmark: a BUSCO dataset species' genome called again "
                        "without its genus', family's, order's dataset species in turn, a call each (comma-separated; "
                        "`none`: the species' hold-out alone; default %(default)s)")
    p.add_argument("--reversion", action="store_true",
                   help="stamp every done genome of an older genome record (genomes.GENOME_RECORD: what made its "
                        "calls) with this Eukore's, its calls kept as they were made, so that it is not run again; "
                        "its done.json notes the record it had (`reversioned`). Without, such a genome is run again")
    p.add_argument("--no_markers", action="store_true",
                   help="no Eukore marker loci (RPB1, RPB2, EF-2, EF-1a, ...: data/markers.tsv), the BUSCOs alone")
    p.add_argument("--no_tsa", action="store_true",
                   help="no transcriptomes (ENA's TSA sets) for the species without a genome (default: their BUSCOs "
                        "called in them, source tsa)")
    p.add_argument("--no_eukore_queries", action="store_true",
                   help="no Eukore's own query proteins (default since 2026-11-14: the package stage writes the clean "
                        "copies' proteins of the groups BUSCO's dataset serves poorly into WORK/eukore_queries.faa.gz; "
                        "the next build's genomes of those groups take them where nearer than the dataset's, never "
                        "their own species', and a done one is run again with them)")
    p.add_argument("--no_rrna_donors", action="store_true",
                   help="no rRNA donors (default since 2026-11-14: a species whose genome holds no 18S takes it from "
                        "its next assembly, fetched and run by barrnap and ITSx alone)")
    p.add_argument("--no_tsa_rrna", action="store_true",
                   help="no rRNA extracted from the transcriptomes (default since 2026-11-14: barrnap and ITSx run on "
                        "them as on a genome; most TSA sets are poly-A selected, but many keep some rRNA, the only "
                        "record of thousands of species without a genome; a done transcriptome without them is "
                        "backfilled where its file is still there)")
    p.add_argument("--intraspecific", type=int, default=3,
                   help="further assemblies of each species of data/intraspecific_panel.tsv run for the barcode gap "
                        "(intraspecific/; default 3; 0: none)")
    p.add_argument("--organelle_models", choices=organelle_mod.MODELS, default="miniprot",
                   help="the assemblies' organelle protein-coding genes: nhmmer's hits alone, or (default) miniprot's "
                        "exons by the organelle's code where nhmmer joined several hits (a gene with introns; "
                        "docs/methods.md)")
    p.add_argument("--ksgp_tax", help="a KSGP release's KSGP_v<V>_plus2.tax whose lineages species.tsv gives and whose "
                                      "records taxonomy/links.tsv links to Eukore's (protal's KSGP, e.g. 4.4 or 5.2; "
                                      f"default KSGP's served {labels.KSGP_VERSION}, fetched)")
    p.add_argument("--midori2", action="append",
                   help="a MIDORI2 RAW FASTA (its COI, e.g. MIDORI2_UNIQ_NUC_GB<release>_CO1_RAW.fasta.gz, from "
                        "reference-midori.info) whose lineages species.tsv gives, by NCBI taxid; given again for its "
                        "other genes' files (since 2026-11-10). Its records are screened (eukore/refscreen.py, with "
                        "minimap2 and vsearch): one that is another organism's gene or another gene names no species "
                        "(reference_screen.tsv). Default (since 2026-11-14): the newest release's UNIQ gene files, "
                        "which the fetch stage takes from Zenodo (WORK/sources/labels/midori2). Since 2026-11-14 "
                        "(format 7) its srRNA, CO1 and Cytb files' records are organelle genes too: one SSU, COX1 and "
                        "CYTB a species without a RefSeq mitochondrial genome, the screen's drops left out "
                        "(organelle/genes.tsv, source MIDORI2)")
    p.add_argument("--no_midori2", action="store_true",
                   help="no MIDORI2: neither fetched nor its lineages in species.tsv, nor its records screened, nor "
                        "its mitochondrial SSU taken")
    p.add_argument("--no_reference_screen", action="store_true",
                   help="--midori2's records not screened: every one names its species (until 2026-11-10)")
    p.add_argument("--bold_tsv", help="a BOLD data package's TSV (its bin_uri and species columns): its BINs in "
                                      "crossrefs.tsv")
    p.add_argument("--keep_poor_genomes", action="store_true",
                   help="keep the copies of the genomes of tier poor or partial (eukore/tiers.py: under half their "
                        "clade's expected BUSCOs whole, or a part of a genome), each flagged poor_genome, confidence "
                        "low (default since 2026-11-14: left out, the genome's rRNA and organelle records kept)")
    p.add_argument("--no_benchmarks", action="store_true", help="write the package without its benchmarks/ "
                                                                  "(eukore/benchmarks.py; docs/benchmarks.md)")
    p.add_argument("-t", "--threads", type=int, default=8)
    p.add_argument("-j", "--jobs", type=int, default=None,
                   help="genomes at a time at most (default threads / 4; fewer where --memory_gb holds fewer, each "
                        "then with more threads)")
    p.add_argument("--memory_gb", type=float,
                   help="the process stage's memory, GB: a genome is begun where its run's estimate (~7.5 bytes a "
                        "base of up to 4 Gb, and 3 GB) fits in what the running ones leave (default: SLURM's "
                        f"allocation, else the cgroup's limit, else the node's memory available; {MEMORY_SHARE:.0%}% "
                        "of it); what the build's process does not hold of it is protal sketch's --memory_gb (--protal)")
    p.add_argument("--downloads", type=int, default=8,
                   help="the fetch stage's genomes and annotations downloaded at a time (default 8), by curl where on "
                        "the PATH (one NCBI connection: ~30-40 MB/s by curl, ~10 by Python's urllib)")
    p.add_argument("--local_tmp", dest="scratch", metavar="DIR",
                   help="a node's local disk (or a scratch file system without backups) for temporary files: the fetch "
                        "stage's unfinished downloads (.part files) and their gzip checks, each file copied into "
                        "OUT/genomes (--genomes) once whole; the process stage's (each genome run's copy of its "
                        "genome, miniprot's pieces of a large one, the rescue's ORFs, up to ~3 times a genome's size "
                        "each; and TMPDIR's, barrnap's and ITSx's), only the results written to --build_dir (default: "
                        "beside them, and TMPDIR; --scratch before 2026-11-09)")
    p.add_argument("--qc_helpers", metavar="COMMAND",
                   help="the package stage's vsearch checks across species shared with other nodes (since "
                        "2026-11-11): the loci's inputs written to WORK/qc/, then this command run (e.g. 'bash "
                        "tools/eukore.sh qc': a SLURM array of helpers, each running python3 -m eukore.qc helper "
                        "WORK/qc); its last line of output, a job ID, is cancelled at the package stage's end. "
                        "Without it, this node searches them all (each search kept in WORK/qc/ all the same)")
    p.add_argument("--qc_tasks", type=int, default=0, metavar="N",
                   help="the helpers --qc_helpers starts (tools/eukore.sh: QC_TASKS; since 2026-11-13): the rRNA "
                        f"checks' large searches split into 3 parts for each node searching, this one and the "
                        f"helpers (default: {QC_TASKS_GUESS} helpers where --qc_helpers is given). A rerun with "
                        "another number searches them again")
    p.add_argument("--report_minutes", type=float, default=util.REPORT_EVERY / 60,
                   help="minutes between progress reports of the genomes' downloads and the process stage's passes: "
                        "items left, time left and, in the process stage, the cores, memory and disk used (default "
                        "10; a report every minute of a pass's first 10)")
    opts = p.parse_args(renamed(sys.argv[1:] if argv is None else argv))
    opts.groups = [g for g in opts.groups.split(",") if g]
    for path in opts.midori2 or ():
        if not os.path.isfile(path):
            p.error(f"--midori2 {path}: no such file")
    unknown = set(opts.groups) - set(sources.ASSEMBLY_GROUPS)
    if unknown:
        p.error(f"--groups: {sorted(unknown)} (known: {', '.join(sources.ASSEMBLY_GROUPS)})")
    why = python_problem()
    if why:
        p.error(why)
    opts.stages = stages_of(opts.stage)
    if opts.stages is None:
        p.error(f"--stage {opts.stage}: all, release, amend, sketch, one of {', '.join(STAGES)}, or stages that follow one another "
                "(fetch,process or process,package)")
    if opts.genomes_only and opts.stages != ("process",):  # `all` would package without the passes
        p.error("--genomes_only: with --stage process alone")
    if opts.protal_sketch_kmers < 1 or opts.protal_sketch_mb < 1:
        p.error(f"--protal_sketch_kmers {opts.protal_sketch_kmers}, --protal_sketch_mb {opts.protal_sketch_mb}: "
                "1 or more each")
    if not opts.protal_sketch_exponent > 0:
        p.error(f"--protal_sketch_exponent {opts.protal_sketch_exponent}: above 0")
    warning = None  # said after the banner
    if opts.scratch:  # checked now, not after the minutes of planning (since 2026-11-08)
        why = scratch_problem(opts.scratch)
        # a download job (the fetch stage; since 2026-12-09 --stage amend --amend_fetch too, the job before a final
        # job with --protal, which died here on a download node SLURM names a local scratch for that the job did not
        # ask for): its .part files beside the genomes then, as without --local_tmp
        if why and (opts.stages == ("fetch",) or (opts.stages == ("amend",) and opts.amend_fetch)):
            warning = f"WARNING: --local_tmp {why}: the .part files beside the genomes instead"
            opts.scratch = None
        elif why:  # the process stage's temporary files would load WORK's file system: stop
            p.error(f"--local_tmp {why}")
    opts.held_out_ranks = [] if opts.held_out_ranks in ("", "none") else opts.held_out_ranks.split(",")
    if set(opts.held_out_ranks) - set(genomes.HELD_OUT_RANKS):
        p.error(f"--held_out_ranks: {opts.held_out_ranks} (known: {','.join(genomes.HELD_OUT_RANKS)})")
    opts.held_out_ranks = [r for r in genomes.HELD_OUT_RANKS if r in opts.held_out_ranks]  # genus, family, order
    opts.jobs = opts.jobs or max(1, opts.threads // 4)
    opts.threads_per_genome = max(1, opts.threads // opts.jobs)
    opts.genomes = opts.genomes or os.path.join(opts.out, "genomes")  # --genomes since 2026-11-09
    opts.sources = opts.sources or os.path.join(opts.work, "sources")  # --sources since 2026-11-11
    wanted = opts.wanted = clades(opts.species)
    # the process stage's memory (since 2026-11-08): genomes begun while their estimates fit (schedule)
    memory, whence = (opts.memory_gb * 1e9, "--memory_gb") if opts.memory_gb else util.memory_budget()
    opts.memory = memory * (1 if opts.memory_gb else MEMORY_SHARE) if memory else None
    print(banner(opts, argv, whence), flush=True)  # the version and what the run will do (since 2026-11-08)
    if warning:
        say(warning)
    # every compressed file BGZF, its blocks compressed on the run's threads (since 2026-11-09)
    util.compression_threads(opts.threads)
    # the tools' and Python's temporary files in --local_tmp too (the workers inherit it), in every stage (since
    # 2026-12-23; the process and package stages' alone until then: the sketch job's DIAMOND wrote to /tmp)
    if opts.scratch:
        os.makedirs(opts.scratch, exist_ok=True)
        os.environ["TMPDIR"] = tempfile.tempdir = os.path.abspath(opts.scratch)
    if opts.stages == ("release",):  # the website's data and the downloads of a finished package (since 2026-11-09)
        release_mod.write(os.path.join(opts.out, f"Eukore_{opts.version}"), os.path.join(opts.out, "release"), say,
                          threads=opts.threads)  # the downloads made at once (since 2026-11-10: one after another)
        return 0
    if opts.stages == ("amend",):  # a finished package given format 8's files in place (since 2026-11-28)
        return amend_stage(opts)
    if opts.stages == ("sketch",):  # protal's sketch, the final job's request, in a job of its own (since 2026-12-09)
        return sketch_stage(opts)
    if opts.amend_fetch:
        p.error("--amend_fetch: with --stage amend")
    os.makedirs(opts.work, exist_ok=True)
    os.makedirs(opts.genomes, exist_ok=True)
    # the resources the build uses, said with the process stage's progress (since 2026-11-08)
    opts.usage = util.Usage([("WORK", opts.work), ("GENOMES" if separate_genomes(opts) else "OUT", opts.genomes)],
                            opts.threads)
    src_dir = opts.sources
    if "fetch" in opts.stages:
        # one fetch at a time on a WORK (since 2026-11-10: nothing stopped a second one, e.g. a job submitted twice;
        # the downloads have no claims of their own, and both wrote the same sources and genomes)
        try:
            held.enter_context(util.single_run(opts.work, "fetch"))
            if separate_sources(opts):  # builds may share --sources (since 2026-11-11): one fetch at a time on it too
                held.enter_context(util.single_run(src_dir, "fetch"))
        except util.RunHeld as e:
            sys.exit(f"--stage fetch: {e}")
        fetch_sources(src_dir, opts.groups, opts.ksgp_tax, opts.refresh,
                      midori2=not (opts.midori2 or opts.no_midori2), gtdb=not opts.no_prokaryote_screen,
                      gtdb_markers=not opts.no_marker_screen)
    if not opts.midori2 and not opts.no_midori2:  # the fetched release's gene files (since 2026-11-14)
        opts.midori2 = labels.midori2_files(src_dir) or None
        if not opts.midori2 and "package" in opts.stages:
            say("WARNING: no MIDORI2 files (--stage fetch fetches them; or --midori2): species.tsv without MIDORI2's "
                "lineages, no reference screen")
    # an array's task (--genomes_only) after one that found nothing left, with the same inputs: ends at once (since
    # 2026-11-16: each of ~32 tasks of 40 cores read the taxonomy, made the plan and looked at every done genome for
    # several minutes to do nothing)
    fingerprint = None
    if opts.stages == ("process",) and opts.genomes_only:
        fingerprint = process_fingerprint(opts, src_dir, sys.argv[1:] if argv is None else argv)
        stamp = nothing_left(opts.work, fingerprint)
        if stamp:
            say(f"process stage: nothing left to run (WORK/{NOTHING_LEFT}: {stamp}), the same steps' versions, "
                "options, sources and genomes: this task ends")
            return 0
    try:
        ncbi = ncbi_mod.Ncbi(os.path.join(src_dir, "taxdump.tar.gz"))
    except FileNotFoundError:  # said so since 2026-11-11 (a new WORK's array crashed with a traceback in every task)
        sys.exit(f"--stage {opts.stage}: no sources in {src_dir} (its taxdump.tar.gz missing): --stage fetch first, "
                 "or --sources where a fetch put them")
    opts.inside = inside_of(ncbi, wanted)
    job_map, assemblies = plan(opts, src_dir, ncbi)
    extras = extras_of(opts, src_dir, ncbi, job_map, assemblies)  # the barcode gap's panel (since 2026-11-07)
    donors = donors_of(opts, src_dir, ncbi, job_map, assemblies)  # the 18S of genomes without (since 2026-11-14)
    opts.donors = donors
    opts.query_reruns = query_reruns(opts, ncbi, job_map)
    if opts.reversion:  # done genomes of an older genome record stamped with this one, kept (since 2026-11-09)
        olds = (genomes.reversion(opts.work, a) for a in sorted({**job_map, **extras}))
        stamped = collections.Counter(old for old in olds if old is not None)
        say(f"--reversion: {sum(stamped.values()):,} done genomes stamped with genome record {genomes.GENOME_RECORD}"
            + (f" (from {', '.join(f'{n:,} of record {r}' for r, n in sorted(stamped.items()))}), their calls kept"
               if stamped else ": none was of an older one"))
    # the genomes and their annotations fetched (--downloads at a time, through --local_tmp), by `all` too (until
    # 2026-11-06 `all` left them to the process stage's workers, --local_tmp and --downloads unused)
    if "fetch" in opts.stages:
        # the BUSCOs and the markers: a genome not searched for one is fetched again
        loci = called_loci(opts, src_dir, unbuilt=True)
        started = time.time()
        todo, again, stale, counts = genomes_to_fetch(opts, job_map, extras, donors, loci)
        say(f"genomes to fetch chosen: of {counts['genomes']:,}, {counts['here']:,} here (or not downloaded), "
            f"{counts['pruned']:,} done and pruned (not fetched again); took {util.duration(time.time() - started)}")
        if again:
            say(f"{len(again):,} done genomes no longer here fetched again for better gene models (e.g. "
                f"{sorted(again)[:3]})")
        if stale:
            say(f"{len(stale):,} done genomes of an older genome record than {genomes.GENOME_RECORD} no longer here "
                f"fetched again to be run again (e.g. {sorted(stale)[:3]}; --reversion keeps their calls instead)")
        downloads = max(1, opts.downloads)
        say(f"fetching {len(todo):,} genomes ({sum(j.get('size') or 0 for j in todo) / 1e9:,.1f} Gb) into "
            f"{opts.genomes}, {downloads} at a time by {util.CURL or 'urllib'}, checked by "
            f"{util.GZIP_TEST or 'Python (no igzip or pigz)'}, .part files in {opts.scratch or 'there'}; "
            f"progress every {opts.report_minutes:g} minutes")
        # every --report_minutes: genomes left and the time left, by their sizes (a plant's genome is a thousand
        # yeasts'), and the download rate, all kept by this thread (the downloads' are at_a_time's)
        progress = util.Progress("genomes fetched", [j.get("size") or 0 for j in todo], say, opts.report_minutes * 60,
                                 early=util.early_reports(opts.report_minutes * 60))
        fetched = 0
        # each download's gzip check in a process of its own (a core apart from the downloads' threads; spawned, as
        # a process with threads is not forked), its .part file in --local_tmp
        checker = concurrent.futures.ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn"))
        how = {"scratch": opts.scratch, "checker": checker}
        # killed runs' downloads (and TOGA2 .2bit files a killed conversion left), untouched for a day: not those of
        # another run downloading now (since 2026-11-08: every .part was deleted, a running download's too)
        for leftover in [p for folder in (opts.genomes, opts.scratch) if folder
                         for p in glob.glob(os.path.join(folder, "*.part")) + glob.glob(os.path.join(folder, "*.2bit"))]:
            with contextlib.suppress(OSError):
                if time.time() - os.path.getmtime(leftover) > LEFTOVER_AGE:
                    os.remove(leftover)

        def fetch_genome(j):
            # its annotation first (since 2026-11-08), so that the process stage never runs a genome whose gene
            # models are still to come (it ran them without, then again whole once they came)
            fetch_annotation(j)
            path, times = genomes.genome_file(opts.genomes, j["accession"]), collections.Counter()
            why = genomes.fetch_genome(j, path, times=times, **how)
            return j, why, 0 if why else os.path.getsize(path), times

        def fetch_annotation(j):
            """A job's annotation beside its genome (annotation.fetch) -> (path, source); where none has one, a note
            (annotation.note_none) and, for a done genome, the sources in its done.json. Raises OSError where one
            did not arrive (a later run asks again)."""
            acc = j["accession"]
            if not annotation.wanted(j) or not annotation.untried(opts.genomes, j, opts.veupathdb_key):
                return annotation.found(opts.genomes, acc)
            try:
                path, source = annotation.fetch(j, opts.genomes, opts.veupathdb_key, **how)
            except OSError:
                return None, None
            # the sources asked before the one found (all where none had one): a done genome's not asked again
            genomes.note_annotation_none(opts.work, j, annotation.none_before(j, source))
            return path, source

        spent = collections.Counter()  # the downloads' seconds of transfer, check and copy (fetch_file's times)
        outcomes = {}  # {fetched accession: why it failed, "" where it arrived}: WORK/unavailable.tsv's
        for done in at_a_time(fetch_genome, todo, downloads):
            j, why, size, times = done.result()
            outcomes[j.get("fetch", j["accession"])] = why
            fetched += size
            spent += times
            rate = fetched / max(1e-9, time.time() - progress.started) / 1e6
            busy = sum(spent[k] for k in ("transfer", "check", "copy")) or 1e-9
            each = spent["bytes"] / max(1e-9, spent["transfer"]) / 1e6  # one transfer's rate
            progress.step(j.get("size") or 0, failed=bool(why),
                          note=f"; {fetched / 1e9:,.1f} GB at {rate:,.1f} MB/s (a download's time: transfer "
                               f"{spent['transfer'] / busy:.0%} at {each:,.1f} MB/s, "
                               f"check {spent['check'] / busy:.0%}, copy {spent['copy'] / busy:.0%})")
        # a genome NCBI serves no FASTA of (a 404: its folder holds the reports alone) noted, so that the next plan
        # takes its species' next assembly (since 2026-11-14: it was fetched, and failed, by every run)
        gone = [a for a, why in outcomes.items() if why == genomes.NOT_SERVED]
        if outcomes:
            genomes.note_unavailable(opts.work, outcomes)
        if gone:
            say(f"{len(gone)} genomes NCBI serves no FASTA of (e.g. {gone[:3]}): noted in WORK/{genomes.UNAVAILABLE}; "
                "the next run's plan takes their species' next assembly")
        # the genomes' own gene models beside them, for the process stage's copies' models and their comparison
        # (annotation.py): NCBI's (RefSeq's, a GenBank submitter's; not where the assembly summary gives no
        # protein-coding genes), else Ensembl's, else TOGA2's
        started = time.time()
        # read and listed once, as the genomes' choice above (the downloads through: the folder listed anew)
        with genomes.cached_summaries(), util.listed(opts.genomes):
            genomes.prefetch(opts.work, [a for a, j in job_map.items() if annotation.wanted(j)])
            todo = annotations_to_fetch(opts.work, opts.genomes, job_map, loci, opts.veupathdb_key)
        say(f"annotations to fetch chosen: took {util.duration(time.time() - started)}")
        say(f"fetching {len(todo):,} genomes' annotations (the first of {', '.join(annotation.SOURCES)} that has one) "
            f"into {opts.genomes}")
        progress = util.Progress("annotations fetched", [1] * len(todo), say, opts.report_minutes * 60, "", 1,
                                 early=util.early_reports(opts.report_minutes * 60))
        def get(j):
            return j, annotation.fetch(j, opts.genomes, opts.veupathdb_key, **how)
        for done in at_a_time(get, todo, downloads):
            try:
                j, (_path, source) = done.result()  # those with none noted beside the genome by annotation.fetch
                # the sources asked before the one found (all where none had one): a done genome's not asked again
                genomes.note_annotation_none(opts.work, j, annotation.none_before(j, source))
                progress.step(1)
            except OSError as e:
                progress.step(1, failed=True, note=f" ({e})")
        checker.shutdown()
        held.close()  # the fetch is through: its lock let go before the stages after it
        if opts.stages == ("fetch",):
            return 0
    if shutil.which("barrnap") and shutil.which("ITSx"):
        why = rrna.check_itsx(shutil.which("ITSx"))
        if why:  # a damaged ITSx_db gives silently wrong borders: stop before any work
            sys.exit(f"{why}\n{shutil.which('ITSx')}: reinstall ITSx (bioconda's itsx) or give it its whole "
                     "ITSx_db/HMMs folder")
        empty = rrna.empty_sets(shutil.which("ITSx"))
        if empty:  # since 2026-11-11: a microsporidian's -t F,N failed every run on bioconda's empty N.hmm
            names = {v: k for k, v in rrna.ITSX_SETS.items()}
            say(f"ITSx has no profiles of its sets {', '.join(sorted(empty))} (taxa "
                f"{', '.join(str(names[s]) for s in sorted(empty) if s in names)}; an empty or missing <set>.hmm): "
                "their taxa searched with their other sets, or all")
    elif not shutil.which("barrnap"):
        say("WARNING: no barrnap: no rRNA records (install barrnap with nhmmer)")
    else:
        say("WARNING: no ITSx: the ITS1/5.8S/ITS2/28S borders are barrnap's alone")
    for tool in (opts.miniprot, opts.hmmsearch):
        if not shutil.which(tool):
            sys.exit(f"{tool}: not found (bioconda's miniprot and hmmer)")
    if not opts.no_rescue and not shutil.which("esl-translate"):
        say("WARNING: no esl-translate (hmmer's easel tools): no rescue pass of the BUSCOs miniprot missed")
    if "process" in opts.stages:
        # the marker set built of the inputs the fetch stage fetched, before the genomes it is called in (since
        # 2026-11-11: the fetch stage built it, on the download node); one process run at a time, the others wait
        # and each BUSCO dataset protein's own HMM coverage, once (odb.query_coverage; since 2026-11-15): a call is
        # complete against what its query covers of the profile
        if os.path.isfile(os.path.join(odb_mod.folder_of(src_dir), "refseq_db.faa.gz")):
            try:
                odb_mod.query_coverage(odb_mod.folder_of(src_dir), opts.hmmsearch, opts.threads, say)
            except (OSError, RuntimeError) as e:
                say(f"WARNING: {e}: the BUSCO proteins' own HMM coverage not measured: a call complete against "
                    "the profile (loci.COMPLETE), its lineage's whole genes perhaps Fragmented")
        if not getattr(opts, "no_markers", False):
            try:
                markers_mod.prepare(src_dir, opts.hmmsearch, opts.threads, say)
            except OSError as e:
                old = markers_of(opts, src_dir)
                say(f"WARNING: {e}: the genomes are called " + (f"with the set of before ({old})" if old else
                                                                "without Eukore's markers"))
        # a run without the fetch stage fetches nothing: a genome not here waits for a later run
        settings = settings_of(opts, src_dir, ncbi, staged_only="fetch" not in opts.stages)
        began = time.time()
        say(f"process stage: {opts.jobs} genomes at a time, {opts.threads_per_genome} threads each, progress every "
            f"{opts.report_minutes:g} minutes" + opts.usage.line())
        waiting, failed = run_genomes(opts, job_map, settings, extras)
        # --genomes_only (since 2026-11-09): one of several runs on the WORK (a SLURM array), the passes over all
        # genomes left to one run after them all (until then each run made them over the genomes done so far, the
        # others still running). The passes that take a genome at a time under its claim are made by every run (since
        # 2026-11-10: by the last run alone, on one node: the backfill's clade hold-outs are whole genome calls):
        # the array's tasks share them out as they share the genomes, the last run makes what they left
        pack_pass(opts)
        backfill_pass(opts, job_map, settings)
        if opts.genomes_only:
            describe_pass(opts, job_map)
            # the organelle genes of the assemblies and the gene models' comparison too (since 2026-11-11: the last
            # run's alone, on one node), each under its genome's claim; no fetch here (one fetch at a time: a GFF not
            # beside its genome waits for a run that fetches)
            organelle_genes(opts, src_dir, job_map, ncbi)
            annotate_pass(opts, job_map, may_fetch=False)
            # the published reads' annotation (since 2026-11-12: the final job's alone), which needs no genome
            published_pass(opts, src_dir, ncbi)
        else:
            intraspecific_pass(opts, src_dir, ncbi, extras)
            donor_pass(opts, donors)
            describe_pass(opts, job_map)
            drop_superseded(opts, job_map)
            organelle_genes(opts, src_dir, job_map, ncbi)
            annotate_pass(opts, job_map, may_fetch="fetch" in opts.stages)
        say(f"process stage: took {util.duration(time.time() - began)}"
            + (" (--genomes_only: the passes over all genomes left to a process run without it)"
               if opts.genomes_only else "") + opts.usage.line())
        if fingerprint and getattr(opts, "genomes_left", None) == 0 and not waiting and not failed:
            # no genome left to run here and this task's passes made: the array's later tasks end at once
            write_nothing_left(opts.work, fingerprint)
        # a rerun mends a genome not fetched yet or a download that may come; not one NCBI no longer serves, nor a
        # call that failed (it fails again): `all` packages without those (until 2026-11-06 it waited for them forever)
        retry = waiting + [(a, w) for a, w in failed if w.startswith("fetch failed: ") and not placement.given_up(
            {"status": "failed: " + w[len("fetch failed: "):]})]
        # every genome failed and not done since, of every build on the WORK (since 2026-11-11: this run's three
        # alone, as examples, in its log)
        noted = genomes.failed_table(opts.work)
        if failed:
            say(f"{len(failed)} genomes failed (e.g. {failed[:3]}), by reason: {failure_kinds(failed)}")
        if noted:
            say(f"{len(noted):,} genomes failed and not done, of every build on the WORK, with their reasons: "
                f"{os.path.join(opts.work, genomes.FAILED_TABLE)}")
        if retry:
            # a run that fetches (`all`) stops here, its rerun fetches them; one that does not (a cluster's
            # process,package, since 2026-11-10) can not mend them and packages without them, as --stage package does
            onward = "package" in opts.stages and "fetch" not in opts.stages
            say(f"{len(waiting)} genomes not fetched yet, {len(retry) - len(waiting)} downloads to try again (e.g. "
                f"{retry[:3]}): " + ("the package is written without them (--stage fetch, then this run again, "
                                     "adds them)" if onward else
                                     "run again (--stage fetch first on a cluster), or --stage package to write the "
                                     "package without them"))
            if not onward:
                return 0 if opts.stages == ("process",) else 1
    stages = []  # the package stage's steps and their seconds (benchmarks' stages.tsv)
    if opts.stages == ("package",):  # a tool missing at a genome's run, here now (else the process stage's pass)
        pack_pass(opts)
        backfill_pass(opts, job_map, settings_of(opts, src_dir, ncbi, staged_only=True))
    if "package" in opts.stages and opts.fcs_gx_db:
        with genomes.cached_summaries():  # read READ_THREADS at once (since 2026-11-11: one after another)
            genomes.prefetch(opts.work, job_map)
            todo = [a for a in sorted(job_map) if genomes.is_done(opts.work, a)
                    and not genomes.has(opts.work, a, "fcs.tsv")]
        # several genomes at once, FCS_THREADS cores each (since 2026-11-08: one at a time on every thread, each
        # run's ~13 Mb of windows mostly its start-up); the database in /dev/shm is mapped once for them all
        at_once = max(1, min(len(todo), opts.threads // FCS_THREADS))
        say(f"FCS-GX: {len(todo)} genomes' windows to screen ({opts.fcs_gx_db}), {at_once} at a time")
        failed = 0
        with timed(stages, "FCS-GX", opts):
            def screen(acc):
                return genomes.fcs_screen(opts.work, acc, job_map[acc]["taxid"], opts.fcs_gx_db, opts.run_gx,
                                          max(1, opts.threads // at_once), opts.scratch)
            for i, done in enumerate(at_a_time(screen, todo, at_once), 1):
                failed += done.result() is None
                if i % max(1, len(todo) // 20) == 0 or i == len(todo):
                    say(f"  {i}/{len(todo)} screened ({failed} failed)")
    if "package" in opts.stages:
        vsearch = shutil.which("vsearch")
        if not vsearch:
            say("WARNING: no vsearch: no checks across species (own_species, same_as, the rRNA part screen), every "
                "record's own_species undecided")
        # killed runs' unfinished packages and read benchmark folders; not those of a package stage going on (since
        # 2026-11-08: every one was deleted)
        for leftover in (util.dead_partials(opts.out, f"Eukore_{opts.version}")
                         + util.dead_partials(opts.work, "read_benchmark")
                         + (util.dead_partials(opts.scratch, "read_benchmark") if opts.scratch else [])):
            shutil.rmtree(leftover, ignore_errors=True)
        loci = called_loci(opts, src_dir)
        # each done genome's done.json read once, READ_THREADS at once (genomes.prefetch; since 2026-11-11: the three
        # checks read each five times, one genome after another)
        with genomes.cached_summaries():
            genomes.prefetch(opts.work, job_map)
            short = [a for a in job_map if genomes.is_done(opts.work, a) and not genomes.is_done(opts.work, a, loci)]
            stale = sorted(a for a in job_map if genomes.is_done(opts.work, a) and genomes.record_stale(opts.work, a))
            undone = sorted(a for a in job_map if not genomes.is_done(opts.work, a))
        if short:
            say(f"WARNING: {len(short)} genomes were not searched for all {len(loci)} loci called (run before a locus "
                f"was, e.g. {short[:3]}): their call rates count them out; run --stage process again for them all")
        if stale:  # since 2026-11-09: their calls go into the package as they are, genomes.tsv's genome_record says so
            say(f"WARNING: {len(stale):,} genomes' calls are of an older genome record than {genomes.GENOME_RECORD} "
                f"(e.g. {stale[:3]}): run --stage process again for them (their genomes fetched again where pruned), "
                "or --reversion to keep them; genomes.tsv's genome_record names each one's")
        if undone:
            say(f"WARNING: {len(undone)} genomes of the plan are not done (e.g. {undone[:3]}): the package is written "
                "without them (manifest: inputs.genomes_not_done)")
        marker_folder = markers_of(opts, src_dir)
        if marker_folder and not markers_mod.current(src_dir):
            # since 2026-11-10 also a set built by other rules or from other input files (markers.ready's recipe and
            # inputs), not only one of before the decoys
            say("WARNING: the marker set was not built by this code's rules, tables and input files (a set of "
                "before data/marker_decoys.tsv's decoys, EFL for EF-1a, among them): run --stage fetch, then --stage "
                "process, to build it again; until then the old set serves, a genome holding EFL alone may have it as "
                "its TEF1")
        # The package stage's steps that need none of each other's results run at once (since 2026-11-15; until then
        # one after another, the final job of the 2026-11 build 11 h 39 m, its node mostly waiting on one search or
        # one core): the reference screen beside the copies' collection; then, beside each other, the copies'
        # genetics, the rRNA records (their audit, then their checks beside the 18S regions and amplicons) and the
        # organelle genes (once the records' species are known). Each step's searches go to the helpers as before, in
        # folders of their own (qc.searched_loci removes other searches' files from its folder). A step that fails
        # fails the stage once the others have ended, their searches kept for the next run.
        pool = helper_pool(opts)  # the helpers stopped however the build ends (helper_pool's atexit)
        steps = concurrent.futures.ThreadPoolExecutor(6, thread_name_prefix="package")
        screen_step = None
        if opts.midori2 and not opts.no_reference_screen:  # since 2026-11-10: MIDORI2's misnamed, chimeric records
            def screen_references():
                with timed(stages, "reference screen", opts):
                    return reference_screen_apart(opts, src_dir, ncbi)  # its own process (since 2026-11-16)
            screen_step = steps.submit(screen_references)
        # the copies' prokaryote screen (since 2026-11-28): GTDB's sketches indexed once in SOURCES, each copy's window
        # screened as its genome is read (package.collect's genome_part); the index made beside the metadata and the
        # merge below, which read none of it (since 2026-12-09; after them until then)
        indexing = steps.submit(screen_of, opts, src_dir, stages)
        # each done genome still on disk that lacks its metadata described (its sourmash sketch too), before the prune
        # and (since 2026-11-20; after the steps below until then) before the same-species merge reads the sketches
        with timed(stages, "assembly metadata", opts):
            describe_pass(opts, job_map)
        # the isolate-named species whose genome is a named species' (since 2026-11-20): filed under that species from
        # the copies' checks on, their rRNA and organelle records with them (merges.relabel)
        merges = species_merge_step(opts, job_map, ncbi, stages)
        screen_state = indexing.result()
        with timed(stages, "BUSCO copies and their checks", opts):
            # the marker copies checked again by the set's profiles, decoys too (since 2026-11-09: markers.recheck)
            collected = package.collect(ncbi, job_map, assemblies, opts.work, vsearch, opts.threads,
                                        markers_mod.kinds(marker_folder),
                                        markers_mod.recheck(marker_folder, opts.hmmsearch, opts.threads),
                                        progress=functools.partial(progress_of, opts, unit=""),
                                        searches=qc_searches(opts, "busco"),
                                        drop_poor=not opts.keep_poor_genomes, merges=merges,
                                        screen=src_dir if screen_state else None,
                                        pairs=not opts.no_species_pairs,
                                        twins=not getattr(opts, "keep_isolate_twins", False))
            # the species left out (since 2026-12-09; dropped.py): the crossed ones of the plan's sources, the isolate
            # twins of the checks; their rRNA records and organelle genes are left out below
            dropped = dropped_mod.Dropped(ncbi, getattr(opts, "crossed", None))
            dropped.add_twins(collected.get("twins") or [])
            if collected.get("twins"):
                twin_counts = collections.Counter(r["reason"] for r in collected["twins"])
                say(f"isolate twins: {sum(twin_counts.values()):,} isolate-named species dropped "
                    f"({dict(twin_counts)}; e.g. "
                    + "; ".join(f"{r['name']} ({r['median_identity']}% to {r['twin_name']})"
                                for r in collected["twins"][:3]) + f"; {dropped_mod.TABLE})")
            unmerged = [r for r in merges.rows if r["rule"] == same_species.UNDONE]
            if unmerged:  # (`undone` is the plan's genomes not done)
                say(f"same-species merge: {len(unmerged):,} merges undone, the named species' genome not done or its "
                    f"copies left out (e.g. {unmerged[0]['from_name']}: {unmerged[0]['note']}): those isolates stay "
                    "species")
            if not getattr(opts, "no_eukore_queries", False):
                write_queries(opts, ncbi, collected, markers_mod.kinds(marker_folder))
            reps = {a: g for a, g in collected["genomes"].items() if g["representative"] == "t"}
            say(f"genome tiers (tiers.py): {tiers_mod.summary(reps)}; "
                + (f"{len(collected['dropped']):,} poor or partial genomes' copies left out (e.g. "
                   f"{collected['dropped'][:3]}; --keep_poor_genomes keeps them, flagged)" if collected["dropped"]
                   else "no genome's copies left out"))
        records_species = {}  # the rRNA step's records' species, which the organelle step waits for
        records_known = threading.Event()

        def genetics_step():
            with timed(stages, "introns and genetic codes", opts):
                hmmalign = shutil.which("hmmalign")
                if not hmmalign:
                    say("WARNING: no hmmalign: introns without their places in the genes, no genetic code check")
                hmm_of = odb_of(opts, src_dir).hmm
                # hmmalign's files on the node's disk (--local_tmp; since 2026-11-13: in WORK), its cache in WORK
                package.genetics(collected, ncbi, hmm_of, hmmalign, opts.work, say, opts.threads, tmp=opts.scratch)

        def rrna_step():
            # EUKARYOME's taxonomy (since 2026-11-14): the chimera screens' clades, every species', record's and
            # organelle gene's lineage in it; this step alone uses it until package.write
            tables = []
            try:
                tree = eukaryome_mod.load(sources.ready(src_dir, "EUKARYOME"),
                                          sources.SOURCES["EUKARYOME"]["version"], log=say)
                with timed(stages, "rRNA records' audit", opts):
                    # KSGP 4.1-4.5's checks of the published 18S (since 2026-11-14, format 7: eukore/audit.py,
                    # chimeras.py): their ends and flanks (audited by the published batches, across the array's
                    # nodes; a read of an older batch here), then the chimera screens, their searches shared with the
                    # helpers
                    published_records, audited = published(opts, src_dir, ncbi)
                    # a merged species' records the named species' (since 2026-11-20), before their checks and types
                    records = merges.relabel(genome_rrna_records(opts, job_map, ncbi, collected) + published_records)
                    # a dropped or crossed species' records left out (since 2026-12-09; dropped.py)
                    records = dropped.records(records, "rrna_records")
                    # every record stays a record through the audit and the checks: the organelle step may begin
                    records_species["species"] = {int(r["species_taxid"]) for _n, _s, r in records}
                    records_known.set()
                    univec, primers, nhmmer, hmm = audit_mod.tools(src_dir, sources)
                    records, trims, audit_counts = audit_mod.clean(records, audit_mod.vectors_of(univec), primers,
                                                                   nhmmer, hmm, opts.threads, opts.scratch, say,
                                                                   audited)
                    if tree is not None:
                        # each NCBI clade's EUKARYOME taxon learned before the screens place the records (since
                        # 2026-11-15: learned after them, in package.write, the clades their placements had named
                        # were learned as nothing); package.write learns again with every taxon, the organelle
                        # genes' too
                        tree.learn(ncbi, {int(r["taxid"]) for _n, _s, r in records
                                          if str(r.get("taxid", "")).isdigit()}
                                   | {int(g["species_taxid"]) for g in collected["genomes"].values()})
                        searcher = screen_mod.Searcher(vsearch, opts.threads, opts.scratch,
                                                       **{k: v for k, v in qc_searches(opts, "audit").items()
                                                          if k in ("folder", "helpers", "nodes")},
                                                       progress=functools.partial(progress_of, opts, unit=""),
                                                       log=say)
                        records, audit_rows, screen_counts = audit_mod.screen(records, tree, ncbi,
                                                                              shutil.which("minimap2"), vsearch,
                                                                              searcher, opts.threads, opts.scratch,
                                                                              say)
                    else:
                        say("WARNING: no EUKARYOME taxonomy: the 18S not screened for chimeras")
                        audit_rows, screen_counts = [], {}
                    audit_rows = audit_mod.trim_rows(trims) + audit_rows
                    tables.append(("rrna/audit.tsv", chimeras.AUDIT_COLUMNS, audit_rows))
                    stamp = audit_mod.stamp(univec, primers, nhmmer, hmm, audit_counts, screen_counts)
            finally:
                records_known.set()  # the organelle step waits no longer (it fails where the records are not known)
            audited_records = records

            def regions_step():  # the audited records' 18S and kinds alone: beside their checks (since 2026-11-15)
                out = []
                with timed(stages, "18S variable regions and amplicons", opts):
                    cm, cmalign = regions_mod.cm_path(src_dir), shutil.which("cmalign")
                    if cmalign and os.path.isfile(cm):
                        out.append(("rrna/regions.tsv", regions_mod.REGION_COLUMNS,
                                    regions_mod.run(audited_records, cm, cmalign, opts.threads, opts.work, say,
                                                    tmp=opts.scratch, searches=qc_searches(opts, "cmalign"),
                                                    progress=functools.partial(progress_of, opts, unit=""))))
                    else:
                        say("WARNING: no cmalign (infernal) or no Rfam SSU model (--stage fetch fetches it): no 18S "
                            "variable regions")
                    out.append(("rrna/amplicons.tsv", primers_mod.AMPLICON_COLUMNS,
                                primers_mod.run(audited_records, "rrna", threads=opts.threads)))
                return out
            with concurrent.futures.ThreadPoolExecutor(1, thread_name_prefix="regions") as beside:
                regions_done = beside.submit(regions_step)
                try:
                    with timed(stages, "rRNA records and their checks", opts):
                        # each 18S's SSU model (since 2026-11-09): a bacterium's or an organelle's SSU is no 18S
                        models, cmsearch = regions_mod.models_path(src_dir), shutil.which("cmsearch")
                        # its new 18S searched in parts kept in WORK/qc/ssu_models/ and shared with the helpers (since
                        # 2026-11-13)
                        ssu = functools.partial(regions_mod.ssu_models, cm=models, cmsearch=cmsearch,
                                                threads=opts.threads, tmp=opts.scratch, work=opts.work,
                                                searches=qc_searches(opts, "ssu_models"),
                                                progress=functools.partial(progress_of, opts, unit=""),
                                                log=say) if cmsearch and regions_mod.is_cm(models) else None
                        if ssu is None:
                            say("WARNING: no cmsearch (infernal) or no Rfam SSU models (--stage fetch fetches them): "
                                "the 18S not told from a bacterium's or an organelle's SSU (records.tsv's ssu_model "
                                "-)")
                        # its large vsearch searches kept in WORK/qc/rrna_<phase>/ and shared with the helpers (since
                        # 2026-11-13)
                        records = rrna.finish(records, ncbi, vsearch, opts.threads, log=say, ssu_models=ssu,
                                              searches=qc_searches(opts, "rrna"),
                                              progress=functools.partial(progress_of, opts, unit=""),
                                              tmp=opts.scratch)
                finally:
                    concurrent.futures.wait([regions_done])
                tables += regions_done.result()
            # a prokaryote's SSU among the 18S (ssu_model bacteria or archaea) set apart (since 2026-11-19): written to
            # rrna/prokaryote_ssu.*, its regions and amplicons (made beside the checks, of every record) left out
            records, apart = rrna.split_prokaryote(records)
            if apart:
                gone = {name for name, _s, _r in apart}
                tables = [(rel, columns, [r for r in rows if r.get("record") not in gone]
                           if rel in ("rrna/regions.tsv", "rrna/amplicons.tsv") else rows)
                          for rel, columns, rows in tables]
                say(f"rRNA: {len(apart):,} records a prokaryote SSU model scores best (a bacterium's or an organelle's "
                    f"SSU, ssu_prokaryote) set apart: rrna/{rrna.APART}.tsv, not among the records")
            return records, tables, stamp, tree, apart

        def organelle_step():
            tables, screened = [], screen_step.result() if screen_step else None
            if screened:
                tables.append(("reference_screen.tsv", refscreen.TABLE_COLUMNS,
                               refscreen.table_rows("MIDORI2", screened[0])))
            # (since 2026-11-14 after the reference screen: MIDORI2's mitochondrial SSU the screen keeps are taken)
            with timed(stages, "organelle genes", opts):
                chosen = organelle_genes(opts, src_dir, job_map, ncbi)  # before the prune: searched while there
                held = {int(g["species_taxid"]) for g in collected["genomes"].values() if g["representative"] == "t"}
                records_known.wait()
                if "species" not in records_species:
                    raise RuntimeError("the organelle genes: the rRNA records' species are not known (the rRNA step "
                                       "failed)")
                # every species of RefSeq's organelle genomes (since 2026-11-14, format 7: until then those of the
                # package's genomes and rRNA records alone), EUKARYOME's organelle SSU and MIDORI2's mitochondrial SSU
                refseq_species = {sp for sp, _o in chosen if opts.inside(sp)}
                # a merged species' own (its assembly's organelle genes) too, then the named species' (since
                # 2026-11-20), before their checks
                organelle = organelle_mod.collect(ncbi, job_map, held | records_species["species"] | refseq_species
                                                  | set(merges.species), chosen, os.path.join(opts.work, "organelle"))
                organelle += organelle_published(opts, src_dir, ncbi, chosen)
                organelle += midori2_published(opts, ncbi, chosen, screened[0] if screened else None,
                                               screened[2] if screened and len(screened) > 2 else None)
                organelle = dropped.records(merges.relabel(organelle), "organelle_genes")  # (dropped: since 2026-12-09)
                organelle = organelle_mod.check(organelle, ncbi, vsearch, opts.threads,
                                                progress=functools.partial(progress_of, opts, unit=""),
                                                searches=qc_searches(opts, "organelle"))
                tables.append(("organelle/amplicons.tsv", primers_mod.AMPLICON_COLUMNS,
                               primers_mod.run(organelle, "organelle", threads=opts.threads)))
            return organelle, screened, tables

        # a merged species' panel assemblies the named species' (since 2026-11-20)
        panel_jobs = dropped.jobs(merges.jobs(extras)) if extras else {}

        def panel_step():
            # the panel's assemblies read beside the steps above (since 2026-12-09: after them), then protal's sketch
            # job started (--protal_job; since 2026-12-09), its genomes the package's with the panel's (panel_genomes
            # on a copy: the steps above read collected's genomes meanwhile)
            read = None
            if panel_jobs:
                with timed(stages, "intraspecific panel read", opts):
                    read = panel_read(opts, panel_jobs)
            binary = shutil.which(opts.protal) if getattr(opts, "protal_job", None) and opts.protal else None
            if not binary:
                return read, None
            whole = read[2] if read else {}
            view = {a: dict(g) if a in whole else g for a, g in collected["genomes"].items()}
            try:
                listed = panel_genomes(view, panel_jobs, whole, read[0] if read else ())
                return read, SketchJob.start(opts, sketch_inputs(opts, binary, listed, collected.get("dropped", ()),
                                                                 screen_state))
            except Exception as e:  # noqa: BLE001  the sketch made in this job, as without --protal_job
                say(f"WARNING: the sketch job was not submitted ({type(e).__name__}: {e}): protal's sketch made in "
                    "this job, after its other steps")
                return read, None

        running_steps = [steps.submit(step) for step in (genetics_step, rrna_step, organelle_step, panel_step)]
        concurrent.futures.wait(running_steps)  # every step ended: one's failure raised below, the others' work kept
        steps.shutdown()
        _, (records, rrna_tables, audit_stamp, tree, rrna_apart), (organelle, screened, organelle_tables), \
            (panel, sketch_job) = [s.result() for s in running_steps]
        extra_tables = rrna_tables + organelle_tables  # in the order the steps ran in until 2026-11-15
        writers = []
        if extras:
            with timed(stages, "intraspecific barcode gap", opts):
                writers.append(intraspecific_writer(opts, ncbi, panel_jobs, collected, records, organelle, vsearch,
                                                    panel))
        inputs = {"odb": odb_mod.state_of(src_dir), "taxdump_md5": util.md5(os.path.join(src_dir, "taxdump.tar.gz")),
                  "sources": {n: sources.state_of(src_dir, n).get("version")
                              for n in ("EUKARYOME", "EUKARYOME_SSU", "ROD", "UniVec")},
                  "assembly_tables": {os.path.basename(p): util.md5(p) for p in sorted(
                      tables(src_dir, "genbank", opts.groups) + tables(src_dir, "refseq", opts.groups))},
                  "genomes_not_done": len(undone),
                  "groups": opts.groups, "no_assembly": util.md5(NO_ASSEMBLY) if os.path.isfile(NO_ASSEMBLY) else None,
                  "ncbi_quality": {os.path.basename(p): util.md5(p) for p in quality.paths(src_dir)},
                  "refseq_organelle": {os.path.basename(p): util.md5(p)
                                       for p in organelle_mod.release_files(src_dir) if os.path.isfile(p)},
                  "markers": markers_mod.state_of(markers_of(opts, src_dir)),
                  "tsa": genomes.tsa_state(src_dir) if not getattr(opts, "no_tsa", False) else None,
                  # the published 18S's audit (since 2026-11-14): its inputs and counts
                  "audit": audit_stamp,
                  # Eukore's own query proteins (since 2026-11-15): the set of WORK now, and how many genomes took which
                  # set ("-": none), so that a reader sees what a package's calls were made with
                  "queries": {"digest": queries_of(opts)[1] if queries_of(opts)[0] else None,
                              "genomes": dict(collections.Counter(
                                  g.get("_queries", "-") for g in collected["genomes"].values()
                                  if g.get("representative") == "t"))},
                  # since 2026-12-23: the tools this stage finds, each its version (null: none, its steps skipped), and
                  # whether the poor genomes' copies are in
                  "tools": package.tool_versions(dict(
                      {t: t for t in ("barrnap", "nhmmer", "ITSx", "cmalign", "cmsearch", "vsearch", "hmmalign",
                                      "esl-translate", "diamond")},
                      minimap2=opts.minimap2, miniprot=opts.miniprot, hmmsearch=opts.hmmsearch,
                      sourmash=sourmash_of(opts), tiara=None if opts.no_tiara else opts.tiara)),
                  "keep_poor_genomes": bool(opts.keep_poor_genomes)}
        if wanted is not None:
            inputs["partial"] = {"species_clades": sorted(wanted)}  # a trial package: these clades only
        # the same-species merge (since 2026-11-20): its state, thresholds and rows by rule; its table where it ran
        inputs["species_merge"] = merges.about
        if merges.about.get("state") == "made":
            extra_tables.append((same_species.TABLE, same_species.COLUMNS, merges.rows))
        # the species left out, and why (since 2026-12-09, format 9; dropped.py)
        extra_tables.append((dropped_mod.TABLE, dropped_mod.COLUMNS, dropped.table()))
        inputs["species_dropped"] = dict(dropped.summary(), twin_id=dropped_mod.TWIN_ID, twin_loci=dropped_mod.TWIN_LOCI,
                                         isolate_twins="kept (--keep_isolate_twins)"
                                         if getattr(opts, "keep_isolate_twins", False) or opts.no_species_pairs
                                         else "dropped")
        say(f"species dropped: {inputs['species_dropped']['by_reason']}, their "
            f"{inputs['species_dropped']['rrna_records']:,} rRNA records and "
            f"{inputs['species_dropped']['organelle_genes']:,} organelle genes left out ({dropped_mod.TABLE})")
        # the copies' prokaryote screen and the species pairs (since 2026-11-28, format 8): their tables and states
        group_of = amend_mod.supergroup_of(ncbi)
        if screen_state:
            screened_rows = collected.get("screen_rows") or []
            extra_tables.append((prokaryote_screen.TABLE, prokaryote_screen.COLUMNS, screened_rows))
            inputs["prokaryote_screen"] = dict(screen_state, counts=prokaryote_screen.summary(
                screened_rows, supergroup_of=group_of))
            say(f"prokaryote screen: {inputs['prokaryote_screen']['counts']['copies']:,} copies of "
                f"{inputs['prokaryote_screen']['counts']['species']:,} species flagged, their windows a GTDB genome's "
                f"(by supergroup {inputs['prokaryote_screen']['counts']['by_supergroup']}); "
                f"{inputs['prokaryote_screen']['counts']['eukaryote_in_gtdb']['copies']:,} copies a GTDB MAG holds "
                f"(medium); {inputs['prokaryote_screen']['counts']['eukaryote_hashes']['copies']:,} copies' hashes "
                f"held by copies of species of more than {prokaryote_screen.EUKARYOTE_PHYLA} phyla left out "
                f"(eukaryote DNA), {inputs['prokaryote_screen']['counts']['eukaryote_hashes']['not_flagged']:,} of "
                "them not flagged")
        else:
            inputs["prokaryote_screen"] = None
        inputs["species_pairs"] = inputs["species_groups"] = None
        if collected.get("pair_identities") is not None:
            with timed(stages, "species pairs", opts):
                pair_rows = pairs_of(opts, src_dir, ncbi, collected, tree)
                # protal's groups of species, one kept name each (since 2026-12-09, format 9; species_groups.py): the
                # pairs' `keep` follows them; the package's species are not merged
                info = {int(g["species_taxid"]): dict(accession=a, fetched=g.get("fetched"), tier=g.get("tier"),
                                                      type_material=g.get("type_material"), loci=g.get("loci"))
                        for a, g in collected["genomes"].items() if g.get("representative") == "t"}
                model = {int(j["species_taxid"]) for j in job_map.values() if j["why"][0] == "model"}
                group_rows = species_groups.groups(pair_rows, info, model)
                species_groups.harmonize(pair_rows, group_rows, info)
            extra_tables.append((species_pairs.TABLE, species_pairs.COLUMNS, pair_rows))
            inputs["species_pairs"] = dict(rules=amend_mod.rules(), **species_pairs.summary(pair_rows, group_of))
            extra_tables.append((species_groups.TABLE, species_groups.COLUMNS, group_rows))
            inputs["species_groups"] = species_groups.summary(group_rows)
            say(f"species groups (protal's): {inputs['species_groups']['groups']:,} groups of "
                f"{inputs['species_groups']['species']:,} species, {inputs['species_groups']['across_genera']:,} "
                f"across genera; largest {', '.join(inputs['species_groups']['largest'])} ({species_groups.TABLE})")
        # every genome is called and extracted: the kept ones cut back to the budget, then the package names those kept
        firsts = {a for r in species.read_table() for a in species.accessions(r)}
        annotate_pass(opts, job_map, may_fetch="fetch" in opts.stages)
        # (the assembly metadata: described before the copies' collection since 2026-11-20: the merge reads the
        # sketches)
        # protal's genome sketch of the species (since 2026-11-19, --protal): before the prune, the genomes there
        # (since 2026-12-09 with --protal_job made meanwhile by a job of its own, waited for here)
        sketch_writer, inputs["protal_sketch"], contig_screen = protal_step(opts, collected, stages, screen_state,
                                                                            sketch_job)
        if sketch_writer is not None:
            writers.append(sketch_writer)
        # the sketch genomes' contigs a GTDB genome holds (since 2026-12-09, format 9) or whose marker genes cluster in
        # one GTDB order (since 2026-12-20, format 10): the flagged left out of it; the genomes screened
        inputs["prokaryote_contigs"] = None
        if contig_screen is not None:
            extra_tables.append((prokaryote_screen.CONTIG_TABLE, prokaryote_markers.TABLE_COLUMNS, contig_screen.rows))
            extra_tables.append((prokaryote_markers.SCREENED_TABLE, prokaryote_markers.SCREENED_COLUMNS,
                                 contig_screen.screened))
            inputs["prokaryote_contigs"] = dict(table=prokaryote_screen.CONTIG_TABLE,
                                                gtdb_release=(screen_state or {}).get("gtdb_release"),
                                                **prokaryote_screen.contig_summary(contig_screen.rows),
                                                markers=contig_screen.markers)
        drop_superseded(opts, job_map)

        def prune():
            # without --keep_gb, every genome kept (since 2026-11-08; the manifest written all the same)
            with genomes.cached_summaries():  # its done genomes read READ_THREADS at once (since 2026-11-11)
                genomes.prefetch(opts.work, job_map)
                rows_kept = genomes.prune(opts.genomes, opts.work,
                                          float("inf") if opts.keep_gb is None else opts.keep_gb * 1e9, set(), firsts)
            kept = sum(s for _a, s, st in rows_kept if st != "deleted")
            say(f"genomes kept in {opts.genomes}: {kept / 1e9:.1f} GB ("
                + ("no --keep_gb: none deleted)" if opts.keep_gb is None else
                   f"--keep_gb {opts.keep_gb:g}), {sum(st == 'deleted' for *_x, st in rows_kept)} deleted"))
        # the prune beside the reference labels, which read no genome nor done genome (since 2026-12-09; before them
        # until then, the 2026-11-17 build's 14 minutes at no core), ended before the package names the genomes kept
        pruning = concurrent.futures.ThreadPoolExecutor(1, thread_name_prefix="prune")
        pruned = pruning.submit(prune)
        pruning.shutdown(wait=False)
        with timed(stages, "reference labels", opts):
            references = labels.references(
                src_dir, sources.ready(src_dir, "EUKARYOME"), opts.ksgp_tax, say, opts.midori2,
                (refscreen.dropped(screened[0]), refscreen.stamp(screened[1])) if screened else None)
            held_species = {int(g["species_taxid"]) for g in collected["genomes"].values()
                            if g["representative"] == "t"} | {int(r["species_taxid"]) for _n, _s, r in records} | \
                {int(r["species_taxid"]) for _n, _s, r in organelle}
            # each record's PR2 and KSGP records and their labels (since 2026-11-14: taxonomy/links.tsv)
            link_rows, inputs["links"] = links.table(records, src_dir, opts.ksgp_tax, say)
            extra_tables.append(("taxonomy/links.tsv", links.LINK_COLUMNS, link_rows))
            extra_tables.append(("crossrefs.tsv", labels.CROSSREF_COLUMNS, labels.crossrefs(
                ncbi, held_species, references, os.path.join(labels.folder_of(src_dir), labels.OTT_FILE),
                opts.bold_tsv, say)))
            groups_mod.check(ncbi, say)  # data/supergroups.tsv's clades against this taxdump
        fates = None
        if not opts.no_benchmarks:
            fates = genomes.fates(ncbi, assemblies, job_map, opts.inside if wanted is not None else None)
            for sp in merges.species:  # chosen, then merged into a named species (since 2026-11-20)
                fates[sp] = same_species.FATE
            for r in collected.get("twins") or ():  # chosen, then dropped as an isolate's twin (since 2026-12-09)
                fates[int(r["taxid"])] = dropped_mod.FATE
        hook = None if opts.no_benchmarks else functools.partial(
            measure, opts=opts, src_dir=src_dir, ncbi=ncbi, collected=collected, vsearch=vsearch, stages=stages,
            fates=fates, references=references)
        meta = functools.partial(metadata_mod.write, work=opts.work, tables=tables(src_dir, "genbank", opts.groups)
                                 + tables(src_dir, "refseq", opts.groups), jobs=job_map)
        pruned.result()  # the genomes kept known before the package names them (genomes.tsv's `local`)
        out = package.write(os.path.join(opts.out, f"Eukore_{opts.version}"), opts.version, ncbi, collected,
                            loci_items(opts, src_dir), records, opts.genomes, inputs, organelle, references, hook,
                            metadata=meta, tables=extra_tables, writers=writers, threads=opts.threads, eukaryome=tree,
                            rrna_apart=rrna_apart)
        say(f"Eukore: {out} ({json.dumps(package.read(out)['counts'])})")
        why = package.check(out)  # its files there, each of its manifest's size (since 2026-12-23)
        if why:
            say(f"WARNING: the package is not whole: {why}")
        if pool is not None:  # the benchmarks' searches were the last: the helpers stop (HelperPool)
            pool.close()
        evaluation_bundle(opts, out)  # since 2026-11-12: the run's report and tables, to be looked at elsewhere
        if not opts.no_release:  # the website's data and the downloads (since 2026-11-09; --stage release again)
            release_mod.write(out, os.path.join(opts.out, "release"), say, threads=opts.threads)
    return 0


if __name__ == "__main__":
    sys.exit(main())
