"""A package's release (since 2026-11-09): what Eukore's website (website/) shows of a package and the files it offers
to download, written by the package stage into OUT/release/, laid out as the website is, so that copying the folder
onto the site publishes it (`rsync -a OUT/release/ <site>/`):

    release/
    ├── data/stats.json        the package's counts: its species by genome source and supergroup, its marker
    │                          categories (BUSCOs, Eukore's loci, rDNA, organelle genes), its headline benchmarks
    ├── data/taxonomy.json     its species as a tree (supergroup, group, phylum ... genus, species), each node's counts
    ├── data/downloads.json    each download: file, bytes, MD5, what it holds
    └── downloads/Eukore_<version>/
        ├── Eukore_<version>_core.tar.gz              the manifest, species and genome tables, taxonomy, metadata,
        │                                             benchmarks, organelle molecules: every file no part below holds
        ├── Eukore_<version>_marker_genes.tar.gz      the BUSCOs' and Eukore's loci's copies whole (exons, introns)
        │                                             and their tables
        ├── Eukore_<version>_marker_cds.tar.gz        their coding sequences and proteins (no introns)
        ├── Eukore_<version>_rrna_organelle.tar.gz    rDNA records and their 18S regions; the organelle genes (12S,
        │                                             16S, COX1, rbcL, ...)
        ├── Eukore_<version>_sketches.zip             the genomes' sourmash sketches, one collection (the package's
        │                                             metadata/sketches.zip, a hard link)
        ├── Eukore_<version>_protal_sketch.bin        protal's genome sketch of the species (the package's
        │                                             metadata/protal_sketch.bin, a hard link; since 2026-11-19)
        ├── Eukore_<version>_<table>.gz               each metadata table alone (species, genomes, assembly, ...)
        └── MD5SUMS

Each package file is in one download alone (since 2026-11-17; until then a complete package's tar beside the parts,
the sketches made again as one .sig.gz and every table copied: OUT held the package three times): the core and the
parts unpacked side by side make up the package, its sketches.zip and protal_sketch.bin apart (since 2026-11-19; a few
GB). A download that is a package file as it is (the sketches, a BGZF table) is a hard link to it, copied only where
the file system makes none: no second copy in OUT. The tables alone are also in the core (tens of MB). Every file is
BGZF at level 9 (util.bgzf_open; the sourmash sketches a zip, protal's sketch its own format): gzip to every reader,
decompressed on many threads by `bgzip -d -@`. A bundle's tar holds its files under Eukore_<version>/ as in the
package (package.read_copies reads them unpacked). A rerun keeps the downloads made from the same package (its
manifest's MD5) and makes those missing.
"""

import collections
import concurrent.futures
import contextlib
import datetime
import json
import os
import re
import shutil
import tarfile
import time
import zipfile

from . import metadata, package, util
from . import __version__

DATA, DOWNLOADS = "data", "downloads"
STATE = ".release.json"
SOURCES = ("NCBI RefSeq", "NCBI GenBank", "TOGA2", "ENA TSA", "EukProt", "rRNA records only",
           "organelle genes only")  # the last since format 7 (2026-11-14)
SOURCE_TEXT = {"NCBI RefSeq": "NCBI's RefSeq assembly", "NCBI GenBank": "NCBI's GenBank assembly",
               "TOGA2": "TOGA2's assembly (vertebrates with no NCBI genome)",
               "ENA TSA": "an INSDC transcriptome (no genome)",
               "EukProt": "EukProt's genome or transcriptome records (no assembly at NCBI)",
               "rRNA records only": "published rRNA records alone (EUKARYOME, ROD, PR2, GenBank, SILVA, ...)",
               "organelle genes only": "organelle genes alone (a RefSeq organelle genome, a published record)"}
TREE_RANKS = ("supergroup", "group", "phylum", "class", "order", "family", "genus", "species")
SKETCHES = "metadata/sketches.zip"
PROTAL_SKETCH = "metadata/protal_sketch.bin"  # protal's genome sketch (protal_sketch.py; since 2026-11-19)
AS_IS = ("sketches", "protal_sketch")  # downloads that are a package file as it is, no BGZF
TABLES = (("species.tsv", "Species", "one row per species: supergroup, group, NCBI's lineage and six references'"),
          ("genomes.tsv", "Genomes", "each species' genome: accession, quality flags, rRNA copies, genetic code, "
                                     "duplication"),
          ("crossrefs.tsv", "Cross-references", "each species' Open Tree, GBIF, WoRMS, IRMNG, UNITE SH and BOLD ids"),
          ("copy_numbers.tsv.gz", "Copy numbers", "each genome's copies of every locus, rRNA gene and unit, "
                                                  "organelle molecule and gene"),
          ("metadata/assembly.tsv.gz", "Assemblies", "each genome's size, contiguity, gaps, GC, masking, telomeres, "
                                                     "organelle molecules, where it came from"),
          ("metadata/ncbi.tsv.gz", "NCBI's assembly summary", "NCBI's own row of every genome"),
          ("metadata/tetranucleotides.tsv.gz", "Tetranucleotides", "each genome's 136 canonical tetranucleotides"),
          ("metadata/codons.tsv.gz", "Codons", "the genetic-code check's evidence per genome"))


def _rows(folder, name, columns):
    """A package table's rows, streamed, as tuples of the columns asked ('-' where a column is not there): the copy
    tables of a full build have millions of rows, never held as dicts."""
    path = os.path.join(folder, name)
    if not os.path.isfile(path):
        return
    with util.open_text(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        at = [head.index(c) if c in head else None for c in columns]
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            yield tuple(f[i] if i is not None and i < len(f) else "-" for i in at)


def source_of(genome):
    """A genome row's source as the website groups them (SOURCES; TOGA2 whoever assembled it)."""
    s = metadata.genome_source(genome)
    return "TOGA2" if s.startswith("TOGA2") else s if s in SOURCES else "other"


def _path(species):
    """A species row's place in the tree: [(rank, name)] from its supergroup down to itself, a name its parent's own
    (a group that is also its phylum) once; an empty rank the name above it with _X (PR2's way, as
    ncbi_lineage_filled's own), empty ranks in a row one level."""
    lineage = (species.get("ncbi_lineage_filled") or species.get("ncbi_lineage") or "").split(";")
    lineage += [""] * (8 - len(lineage))
    names = [species.get("supergroup") or "incertae sedis", species.get("group") or "other eukaryotes"] + \
        lineage[2:7] + [species.get("name") or str(species.get("taxid"))]
    out, above = [], "-"
    for rank, name in zip(TREE_RANKS, names):
        name = name.strip() if name and name != "-" else ""
        if name:
            above = re.sub(r"(_X)+$", "", name) or name
        else:
            name = f"{above}_X"
        if out and name.lower() == out[-1][1].lower() and rank != "species":
            continue
        out.append((rank, name))
    return out


# in a tree's species' accession's place: one known by its organelle genes alone ("-": by rRNA records alone)
ORGANELLE_ONLY = "+"


def without_genome(species):
    """Of a species row without a genome what it is known by: "organelle" (species.tsv's source `organelle`, format
    7: a RefSeq organelle genome, a MIDORI2 record) or "rrna" (published rRNA records); None with a genome."""
    if species.get("representative", "-") != "-":
        return None
    return "organelle" if species.get("source") == "organelle" else "rrna"


def tree(species_rows):
    """The species as a tree -> [name, rank, species, with a genome, children] nested, children by species, most first;
    a species is [name, rank, 1, 0 or 1, its genome's accession, '-' (rRNA records alone) or ORGANELLE_ONLY (since
    2026-11-17: the 2026-11 build's 244,135 species of organelle genes alone were shown as of rRNA records)]. rank: an
    index of TREE_RANKS (-1: the root)."""
    root = {"name": "Eukaryota", "rank": -1, "species": 0, "genomes": 0, "children": {}}
    for r in species_rows:
        has_genome = int(r.get("representative", "-") != "-")
        node = root
        node["species"] += 1
        node["genomes"] += has_genome
        for rank, name in _path(r):
            child = node["children"].get(name)
            if child is None:
                child = node["children"][name] = {"name": name, "rank": TREE_RANKS.index(rank), "species": 0,
                                                  "genomes": 0, "children": {}, "accession": "-"}
            child["species"] += 1
            child["genomes"] += has_genome
            if rank == "species":
                child["accession"] = ORGANELLE_ONLY if without_genome(r) == "organelle" \
                    else r.get("representative", "-")
            node = child

    def packed(n):
        if n["rank"] == TREE_RANKS.index("species"):
            return [n["name"], n["rank"], n["species"], n["genomes"], n["accession"]]
        kids = sorted(n["children"].values(), key=lambda c: (-c["species"], c["name"].lower()))
        return [n["name"], n["rank"], n["species"], n["genomes"], [packed(c) for c in kids]]
    return packed(root)


def _rank_counts(node, out=None):
    out = collections.Counter() if out is None else out
    if node[1] >= 0:
        out[TREE_RANKS[node[1]]] += 1
    if isinstance(node[4], list):
        for c in node[4]:
            _rank_counts(c, out)
    return out


def _histogram(values, edges=(0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0001)):
    out = []
    for lo, hi in zip(edges, edges[1:]):
        out.append(dict(name=f"{lo:.0%}-{min(hi, 1):.0%}", loci=sum(1 for v in values if lo <= v < hi)))
    return out


def _loci_category(folder, locus_set, species_of, title, what):
    """A locus set's (busco/, markers/) copies: loci, copies, species, confidence; per locus its copies and species."""
    loci = {}
    for locus, name, call_rate in _rows(folder, f"{locus_set}/loci.tsv", ("locus", "name", "call_rate")):
        loci[locus] = dict(name=name if name not in ("", "-") else locus, call_rate=_float(call_rate))
    if not loci:
        return None
    copies, confidence = collections.Counter(), collections.Counter()
    species, per_locus = set(), collections.defaultdict(set)
    for acc, locus, status, conf in _rows(folder, f"{locus_set}/copies.tsv",
                                          ("accession", "locus", "status", "confidence")):
        if status == "Missing":
            continue
        copies[locus] += 1
        confidence[conf] += 1
        sp = species_of.get(acc)
        if sp is not None:
            species.add(sp)
            per_locus[locus].add(sp)
    out = dict(key=locus_set, title=title, what=what, loci=len(loci), sequences=sum(copies.values()),
               species=len(species), confidence=_confidence(confidence))
    if locus_set == "busco":  # 129 loci: their call rates' spread, not one bar each
        out["items_title"] = "BUSCOs by the share of species they are called in"
        out["items"] = [dict(name=h["name"], sequences=h["loci"]) for h in
                        _histogram([v["call_rate"] for v in loci.values() if v["call_rate"] is not None])]
        out["items_unit"] = "BUSCOs"
    else:
        out["items_title"] = "copies and species per locus"
        out["items"] = [dict(name=v["name"], locus=k, sequences=copies.get(k, 0), species=len(per_locus.get(k, ())))
                        for k, v in loci.items()]
        out["items_unit"] = "copies"
    return out


def _float(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def _confidence(counter):
    return {k: counter.get(k, 0) for k in ("high", "unverified", "medium", "low")}  # unverified: format 6


RRNA_REGIONS = ("18S", "ITS1", "5.8S", "ITS2", "28S", "5S")
ORGANELLE_NAMES = {("mitochondrion", "SSU"): "SSU rRNA (12S)", ("mitochondrion", "LSU"): "LSU rRNA (16S)",
                   ("plastid", "SSU"): "SSU rRNA (16S)", ("plastid", "LSU"): "LSU rRNA (23S)",
                   ("mitochondrion", "5S"): "5S rRNA", ("plastid", "5S"): "5S rRNA"}
ORGANELLE_ORDER = ("SSU", "LSU", "5S", "COX1", "COX3", "CYTB", "nad1", "nad5", "atp6", "rbcL", "matK", "tufA", "psbA",
                   "ycf1", "trnH-psbA")


def _rrna_category(folder):
    records, species, confidence = 0, set(), collections.Counter()
    regions, region_species = collections.Counter(), collections.defaultdict(set)
    sources, units = collections.Counter(), 0
    for kind, sp, source, regs, conf in _rows(folder, "rrna/records.tsv",
                                              ("kind", "species_taxid", "source", "regions", "confidence")):
        records += 1
        species.add(sp)
        confidence[conf] += 1
        sources[source] += 1
        units += kind == "rDNA"
        parts = {p.split(":")[0] for p in regs.split(",") if p and p != "-"}
        for part in parts or ({"18S"} if kind == "18S" else ()):  # an 18S span is its own region (regions -)
            regions[part] += 1
            region_species[part].add(sp)
    if not records:
        return None
    items = [dict(name=r, sequences=regions[r], species=len(region_species[r])) for r in RRNA_REGIONS if regions[r]]
    items.append(dict(name="whole units (18S to 28S)", sequences=units, species=None))
    return dict(key="rrna", title="Nuclear rDNA", what="18S spans and whole operons (18S, ITS1, 5.8S, ITS2, 28S, "
                "5S) of the genomes, EUKARYOME's and ROD's long reads, with their 18S V1-V9",
                loci=sum(1 for r in RRNA_REGIONS if regions[r]), sequences=records, species=len(species),
                confidence=_confidence(confidence), items_title="records holding each region", items=items,
                items_unit="records", sources=dict(sources.most_common()))


def _organelle_categories(folder):
    out = []
    for organelle, title in (("mitochondrion", "Mitochondrial genes"), ("plastid", "Plastid genes")):
        records, species, confidence = 0, set(), collections.Counter()
        genes, gene_species = collections.Counter(), collections.defaultdict(set)
        for gene, org, sp, conf in _rows(folder, "organelle/genes.tsv",
                                         ("gene", "organelle", "species_taxid", "confidence")):
            if org != organelle:
                continue
            records += 1
            species.add(sp)
            confidence[conf] += 1
            genes[gene] += 1
            gene_species[gene].add(sp)
        if not records:
            continue
        order = {g: i for i, g in enumerate(ORGANELLE_ORDER)}
        items = [dict(name=ORGANELLE_NAMES.get((organelle, g), g), sequences=n, species=len(gene_species[g]))
                 for g, n in sorted(genes.items(), key=lambda kv: (order.get(kv[0], 99), kv[0]))]
        out.append(dict(key=organelle, title=title,
                        what=("rRNA (12S, 16S, 5S) and COX1, COX3, CYTB, nad1, nad5, atp6, with their proteins by "
                              "the organelle's code" if organelle == "mitochondrion" else
                              "rRNA (16S, 23S, 5S) and rbcL, matK, tufA, psbA, ycf1, the trnH-psbA spacer"),
                        loci=len(genes), sequences=records, species=len(species), confidence=_confidence(confidence),
                        items_title="records and species per gene", items=items, items_unit="records"))
    return out


def _benchmarks(folder):
    try:
        with open(os.path.join(folder, "benchmarks", "summary.json")) as fh:
            summary = json.load(fh)
    except (OSError, ValueError):
        return None
    out = {}
    if "completeness" in summary:
        out["completeness"] = {k: summary["completeness"].get(k) for k in ("median", "at_least_90", "by_supergroup")}
    if "resolution" in summary:
        out["resolution"] = summary["resolution"]
    if "rrna" in summary:
        out["rrna"] = summary["rrna"]
    if "primers" in summary:
        out["primers"] = summary["primers"]
    return out


# --- an evaluation bundle --------------------------------------------------------------------------------------------
# A build's evaluation bundle (docs/building.md: the manifest, species.tsv, genomes.tsv, busco/loci.tsv and
# benchmarks/; no sequence, no copy or record table) leaves the cluster before the package does. stats() of one (since
# 2026-11-15) takes its marker categories from what the bundle holds, every count the build's own:
# - the BUSCOs and Eukore's loci as one category (the manifest counts the two sets' copies and tiers together);
# - the rDNA records, regions, sources and tiers from benchmarks/rrna.tsv;
# - the organelle genes' records from the manifest, their species from benchmarks/organelle.tsv; no tiers (the
#   manifest of format 6 has none of the organelle genes': `confidence` None, which the page says).
# The species holding a category are species.tsv's (`loci`, `rrna_records`; the organelles apart are not told: None).
BUNDLE_TABLES = ("busco/copies.tsv", "rrna/records.tsv", "organelle/genes.tsv")
TIERS = ("high", "unverified", "medium", "low")


def is_bundle(folder):
    """Whether the folder is a package's evaluation bundle: a manifest, none of the copy and record tables."""
    return not any(os.path.isfile(os.path.join(folder, t)) for t in BUNDLE_TABLES)


def _int(text):
    return int(text) if str(text).isdigit() else 0


def _bundle_categories(folder, manifest, species_rows):
    """The marker categories of an evaluation bundle (above), as stats() gives a package's."""
    counts = manifest.get("counts", {})
    out = []
    if counts.get("copies"):
        rates = [_float(v) for (v,) in _rows(folder, "busco/loci.tsv", ("call_rate",))]
        alone = counts.get("copy_unverified")
        out.append(dict(
            key="busco", title="BUSCO genes and Eukore's marker loci",
            what="the near-universal single-copy orthologs of BUSCO's eukaryota_odb12 and the classic phylogenetic "
                 "markers BUSCO does not hold (RPB1, RPB2, EF-2, TEF1, β-tubulin, actin, HSP90, GAPDH, histone H3), "
                 "each copy whole with its introns, its coding sequence and protein",
            loci=counts.get("busco_loci", 0) + counts.get("marker_loci", 0), sequences=counts["copies"],
            species=sum(1 for r in species_rows if _int(r.get("loci")) > 0),
            confidence=_confidence(counts.get("copy_confidence", {})),
            unverified_alone=None if alone is None else sum(v.get("alone_in_family", 0) for v in alone.values()),
            items_title="BUSCOs by the share of species they are called in", items_unit="BUSCOs",
            items=[dict(name=h["name"], sequences=h["loci"]) for h in _histogram([v for v in rates if v is not None])]))
    records, units = 0, 0
    confidence, regions, sources = collections.Counter(), collections.Counter(), collections.Counter()
    for row in _rows(folder, "benchmarks/rrna.tsv", ("source", "kind", "records") + RRNA_REGIONS + TIERS):
        n = _int(row[2])
        records += n
        sources[row[0]] += n
        units += n if row[1] == "rDNA" else 0
        for region, v in zip(RRNA_REGIONS, row[3:3 + len(RRNA_REGIONS)]):
            regions[region] += _int(v)
        for tier, v in zip(TIERS, row[3 + len(RRNA_REGIONS):]):
            confidence[tier] += _int(v)
    if records:
        items = [dict(name=r, sequences=regions[r], species=None) for r in RRNA_REGIONS if regions[r]]
        items.append(dict(name="whole units (18S to 28S)", sequences=units, species=None))
        out.append(dict(key="rrna", title="Nuclear rDNA", what="18S spans and whole operons (18S, ITS1, 5.8S, ITS2, "
                        "28S, 5S) of the genomes, EUKARYOME's and ROD's long reads, with their 18S V1-V9",
                        loci=sum(1 for r in RRNA_REGIONS if regions[r]), sequences=records,
                        species=sum(1 for r in species_rows if _int(r.get("rrna_records")) > 0),
                        confidence=_confidence(confidence), items_title="records holding each region", items=items,
                        items_unit="records", sources=dict(sources.most_common())))
    with_gene = collections.Counter()
    for group, organelle, gene, n in _rows(folder, "benchmarks/organelle.tsv",
                                           ("supergroup", "organelle", "gene", "with_gene")):
        if group != "all":
            with_gene[organelle, gene] += _int(n)
    order = {g: i for i, g in enumerate(ORGANELLE_ORDER)}
    for organelle, title in (("mitochondrion", "Mitochondrial genes"), ("plastid", "Plastid genes")):
        genes = (counts.get("organelle_genes") or {}).get(organelle) or {}
        if not genes:
            continue
        items = [dict(name=ORGANELLE_NAMES.get((organelle, g), g), sequences=n, species=with_gene.get((organelle, g)))
                 for g, n in sorted(genes.items(), key=lambda kv: (order.get(kv[0], 99), kv[0]))]
        out.append(dict(key=organelle, title=title,
                        what=("rRNA (12S, 16S, 5S) and COX1, COX3, CYTB, nad1, nad5, atp6, with their proteins by "
                              "the organelle's code" if organelle == "mitochondrion" else
                              "rRNA (16S, 23S, 5S) and rbcL, matK, tufA, psbA, ycf1, the trnH-psbA spacer"),
                        loci=len(genes), sequences=sum(genes.values()), species=None, confidence=None,
                        items_title="records and species per gene", items=items, items_unit="records"))
    return out


def stats(folder):
    """A package's counts for the website -> (stats, taxonomy tree): its species per genome source and supergroup
    (and group), its marker categories, its headline benchmarks; the tree (tree). Of an evaluation bundle
    (is_bundle) too: its marker categories are then _bundle_categories', and the stats say so (`bundle`)."""
    manifest = package.read(folder) or {}
    species_rows = list(package.read_table(folder, "species.tsv"))
    genomes, species_of = {}, {}  # species_of: of every genome with copies, a merged one too (since 2026-12-23)
    for acc, fetched, source, sp, rep in _rows(folder, "genomes.tsv", ("accession", "fetched", "source",
                                                                       "species_taxid", "representative")):
        if rep == "t":
            genomes[acc] = dict(accession=acc, fetched=fetched, source=source, species_taxid=sp)
        if package.holds_copies(dict(representative=rep, source=source)):
            species_of[acc] = sp
    by_group = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    alone_of = {"organelle": "organelle genes only", "rrna": "rRNA records only"}
    for r in species_rows:
        rep = r.get("representative", "-")
        source = alone_of.get(without_genome(r)) or source_of(genomes.get(rep, dict(source=r.get("source", ""),
                                                                                      accession=rep)))
        by_group[r.get("supergroup") or "incertae sedis"][r.get("group") or "other eukaryotes"][source] += 1
    columns = [s for s in SOURCES + ("other",) if any(c[s] for g in by_group.values() for c in g.values())]
    supergroups = []
    for sg, groups in by_group.items():
        total = collections.Counter()
        for c in groups.values():
            total.update(c)
        supergroups.append(dict(name=sg, counts={s: total.get(s, 0) for s in columns}, species=sum(total.values()),
                                groups=sorted(({"name": g, "counts": {s: c.get(s, 0) for s in columns},
                                                "species": sum(c.values())} for g, c in groups.items()),
                                              key=lambda x: (-x["species"], x["name"]))))
    supergroups.sort(key=lambda x: (-x["species"], x["name"]))
    taxonomy = tree(species_rows)
    ranks = _rank_counts(taxonomy)
    bundle = is_bundle(folder)
    categories = _bundle_categories(folder, manifest, species_rows) if bundle else [c for c in (
        _loci_category(folder, "busco", species_of, "BUSCO genes",
                       "the near-universal single-copy orthologs of BUSCO's eukaryota_odb12, each copy whole with its "
                       "introns, its coding sequence and protein"),
        _loci_category(folder, "markers", species_of, "Eukore's marker loci",
                       "the classic phylogenetic markers BUSCO does not hold (RPB1, RPB2, EF-2, TEF1, β-tubulin, actin, "
                       "HSP90, GAPDH, histone H3)"),
        _rrna_category(folder)) if c] + _organelle_categories(folder)
    counts = manifest.get("counts", {})
    # of a locus set's `unverified` copies, those of a species alone in its family (since 2026-11-10; the manifest's
    # counts.copy_unverified, package.unverified_alone): unverified for want of a relative, not of a check that
    # failed. None for a package written before (its manifest has no such count)
    for c in categories:
        if c["key"] in package.LOCUS_SETS and "unverified_alone" not in c:
            alone = (counts.get("copy_unverified") or {}).get(c["key"], {} if "copy_unverified" in counts else None)
            c["unverified_alone"] = None if alone is None else alone.get("alone_in_family", 0)
    out = dict(package=os.path.basename(os.path.normpath(folder)), version=manifest.get("version"),
               eukore=manifest.get("eukore"), format=manifest.get("format"), built=manifest.get("built"),
               released=datetime.datetime.now().isoformat(timespec="seconds"), release_by=__version__,
               partial=manifest.get("inputs", {}).get("partial"), bundle=bundle,
               # species_rrna_only: until 2026-11-17 every species without a genome, so that the 2026-11 build's
               # 244,135 species of organelle genes alone were counted as of rRNA records alone (294,802, not 50,667)
               totals=dict(species=len(species_rows),
                           species_with_genome=sum(1 for r in species_rows if without_genome(r) is None),
                           species_rrna_only=sum(1 for r in species_rows if without_genome(r) == "rrna"),
                           species_organelle_only=sum(1 for r in species_rows if without_genome(r) == "organelle"),
                           genomes=len(genomes), assemblies_listed=counts.get("genomes"),
                           supergroups=ranks.get("supergroup", 0), groups=ranks.get("group", 0),
                           phyla=ranks.get("phylum", 0), classes=ranks.get("class", 0), orders=ranks.get("order", 0),
                           families=ranks.get("family", 0), genera=ranks.get("genus", 0),
                           marker_categories=len(categories),
                           marker_loci=sum(c["loci"] for c in categories),
                           sequences=sum(c["sequences"] for c in categories)),
               sources=dict(columns=columns, text={s: SOURCE_TEXT.get(s, s) for s in columns},
                            supergroups=supergroups),
               markers=categories, benchmarks=_benchmarks(folder), ranks=list(TREE_RANKS))
    return out, dict(ranks=list(TREE_RANKS), tree=taxonomy)


# --- downloads -----------------------------------------------------------------------------------------------------

def _in_sets(rel, subfolders, tables):
    parts = rel.split("/")
    return parts[0] in package.LOCUS_SETS and len(parts) >= 2 and (
        (len(parts) > 2 and parts[1] in subfolders) or (len(parts) == 2 and parts[1] in tables))


def _marker_genes(rel):
    return _in_sets(rel, ("copies",), ("loci.tsv", "copies.tsv", "features.tsv", "introns.tsv", "intron_sites.tsv"))


def _marker_cds(rel):
    return _in_sets(rel, ("cds", "proteins"), ())


def _rrna_organelle(rel):
    return rel.startswith("rrna/") or (rel.startswith("organelle/") and rel != "organelle/molecules.fna.gz")


def _core(rel):  # every file no part holds (bundle_of), the sketches apart (their own downloads)
    return rel not in (SKETCHES, PROTAL_SKETCH)


# Each package file in the first bundle that takes it (bundle_of): one copy of it among the downloads (since
# 2026-11-17; until then a complete package's tar, and species.tsv, genomes.tsv, loci.tsv and copies.tsv in every part)
BUNDLES = (("_marker_genes", "Marker genes", "Marker genes with introns",
            "the BUSCO genes and Eukore's own marker loci, each copy whole from first to last codon (exons and "
            "introns), one FASTA per locus; with their tables (copies, loci, exons and introns)", _marker_genes),
           ("_marker_cds", "Marker genes", "Marker genes without introns",
            "the same copies' coding sequences (exons joined) and proteins, one FASTA per locus; their tables are "
            "the marker genes with introns' (copies.tsv, loci.tsv)", _marker_cds),
           ("_rrna_organelle", "rRNA and organelle markers", "rRNA operons and organelle markers",
            "nuclear rDNA records (18S spans and whole operons: 18S, ITS1, 5.8S, ITS2, 28S, 5S), their 18S V1-V9 and "
            "in-silico PCR, and apart from them the prokaryote SSU found among the genomes' 18S; the mitochondrial and "
            "plastid genes (12S, 16S, 5S, COX1, CYTB, rbcL, matK, ...) with "
            "their coding sequences, proteins and PCR (the organelle molecules whole are in the core)",
            _rrna_organelle),
           ("_core", "Package core", "Eukore's core (with every part)",
            "the manifest of every file's size and MD5, species.tsv and genomes.tsv (what the accessions and taxids "
            "are), the taxonomy, metadata tables, benchmarks and organelle molecules: every file of the package no "
            "part above holds, the sketches apart. The core and the parts unpacked side by side are the package",
            _core))


def bundle_of(rel):
    """The suffix of the bundle a package file goes into (the first of BUNDLES that takes it), or None."""
    return next((suffix for suffix, _g, _t, _w, chosen in BUNDLES if chosen(rel)), None)


TAR_EPOCH = 1767225600  # 2026-01-01 UTC: a bundle's members' time where the manifest tells no build time


def built_time(folder):
    """The package's build time (its manifest's `built`, read as UTC where it names no zone: the same number on
    every machine) as seconds since 1970, TAR_EPOCH where the manifest tells none."""
    try:
        with open(os.path.join(folder, package.MANIFEST)) as fh:
            built = datetime.datetime.fromisoformat(json.load(fh)["built"])
    except (OSError, ValueError, TypeError, KeyError):
        return TAR_EPOCH
    if built.tzinfo is None:
        built = built.replace(tzinfo=datetime.timezone.utc)
    return int(built.timestamp())


def _plain(mtime):
    """A tar member's filter: no owner, plain modes, and one time for every member, mtime (since 2026-11-10: each
    file's own mtime, so that the bundles of one package differed, and their MD5s, wherever its files were copied or
    written again)."""
    def plain(info):
        info.uid = info.gid = 0
        info.uname = info.gname = ""
        info.mode = 0o644 if info.isfile() else 0o755
        info.mtime = mtime
        return info
    return plain


def _publish(part, dest):
    """A download written under its temporary name (part) into place: only a BGZF file that has its end block, and on
    the disk before its rename (util.publish; since 2026-11-10: renamed as it was)."""
    if not util.bgzf_whole(part):
        os.remove(part)
        raise OSError(f"release: {os.path.basename(dest)} was not written whole (no BGZF end block)")
    util.publish(part, dest)


def _tar(folder, rels, dest, top, mtime=TAR_EPOCH):
    """rels of folder as a BGZF tar (dest), each under top/, every member's time mtime (_plain): the same bytes from
    the same files, whenever and wherever it is made."""
    part, plain = util.part_of(dest), _plain(mtime)
    with util.bgzf_open(part, "wb") as raw, tarfile.open(fileobj=raw, mode="w|", format=tarfile.PAX_FORMAT) as tar:
        for rel in rels:
            tar.add(os.path.join(folder, rel), arcname=f"{top}/{rel}", recursive=False, filter=plain)
    _publish(part, dest)


def _link(src, dest):
    """A package file as a download (dest): a hard link to it, a copy where the file system makes none (another
    device, a file system without links). Since 2026-11-17 (until then copied, or made again)."""
    part = util.part_of(dest)
    with contextlib.suppress(FileNotFoundError):
        os.remove(part)
    try:
        os.link(src, part)
    except OSError:
        shutil.copyfile(src, part)
    util.publish(part, dest)


def _sketch_count(path):
    """The signature files of a sketches zip (sourmash reads the zip as one collection)."""
    with zipfile.ZipFile(path) as z:
        return sum(1 for n in z.namelist() if n.endswith((".sig", ".sig.gz", ".json", ".json.gz")))


def _sketches(src, dest):
    """The package's sketches.zip (sourmash signatures, one file a genome; sourmash reads it as one collection) as
    dest, a hard link -> the signatures. Since 2026-11-17: until then written again as one BGZF JSON list, a second
    copy of the largest file of the package (21 GB in the first full build), and a third in the complete tar."""
    n = _sketch_count(src)  # a zip whose central directory is read whole (the manifest's MD5 checks its bytes)
    _link(src, dest)
    return n


def _table(src, dest):
    """A package table as dest, BGZF at level 9: a BGZF table as it is (a hard link, since 2026-11-17; until then
    copied), another compressed. A BGZF table without its end block is cut short: no download of it (since
    2026-11-10: copied as it was)."""
    part = util.part_of(dest)
    if src.endswith(".gz") and util.is_bgzf(src):
        if not util.bgzf_whole(src):
            raise OSError(f"release: {src} is cut short (no BGZF end block): the package is damaged")
        _link(src, dest)
        return
    with util.open_binary(src) as fh, util.bgzf_open(part, "wb") as out:
        shutil.copyfileobj(fh, out, 1 << 22)
    _publish(part, dest)


def package_files(folder):
    """Every file of a package (relative, "/"), the manifest first."""
    rels = []
    for dirpath, _dirs, names in os.walk(folder):
        for name in names:
            rels.append(os.path.relpath(os.path.join(dirpath, name), folder).replace(os.sep, "/"))
    return sorted(rels, key=lambda r: (r != package.MANIFEST, r))


def _state(dest):
    """The downloads' state (STATE): the MD5 of the manifest of the package they were made from and, since
    2026-11-10, each download's bytes, mtime and MD5 as last measured ({} where there is none)."""
    try:
        with open(os.path.join(dest, STATE)) as fh:
            state = json.load(fh)
    except (OSError, ValueError):
        return {}
    return state if isinstance(state, dict) else {}


def _keep_state(dest, state):
    part = util.part_of(os.path.join(dest, STATE))
    with open(part, "w", newline="\n") as fh:
        json.dump(state, fh)
    util.publish(part, os.path.join(dest, STATE))


def _download(item, dest, known, log):
    """One download of the plan in dest, made where it is not there whole -> (its entry, its state: bytes, mtime_ns,
    md5). A file an earlier run left without BGZF's end block (a node that went down) is made again (since
    2026-11-10: kept, and listed with its MD5). A file kept whose size and mtime are those of its state (known) keeps
    that state's MD5 and count (since 2026-11-10: every download read again for its MD5 at every run, the sketches
    loaded whole to count them)."""
    path = os.path.join(dest, item["file"])
    entry = {k: v for k, v in item.items() if k != "make"}
    sketches, made = item["key"] == "sketches", False
    if os.path.isfile(path) and item["key"] not in AS_IS and not util.bgzf_whole(path):  # the sketches: links
        log(f"release: {item['file']} of an earlier run is cut short (no BGZF end block): made again")
        os.remove(path)
    if not os.path.isfile(path):
        started = time.time()
        got = item["make"](path)
        made = True
        if sketches:
            entry["files"] = got
        log(f"release: {item['file']} ({util.size_text(os.path.getsize(path))}, "
            f"{util.duration(time.time() - started)})")
    at = os.stat(path)
    old = known.get(item["file"])
    old = old if isinstance(old, dict) else {}
    same = not made and (old.get("bytes"), old.get("mtime_ns")) == (at.st_size, at.st_mtime_ns)
    md5 = old["md5"] if same and old.get("md5") else util.md5(path)
    if sketches and not made:
        if same and isinstance(old.get("files"), int):
            entry["files"] = old["files"]
        else:
            entry["files"] = _sketch_count(path)
    entry.update(bytes=at.st_size, md5=md5)
    state = dict(bytes=at.st_size, mtime_ns=at.st_mtime_ns, md5=md5)
    if sketches:
        state["files"] = entry["files"]
    return entry, state


def downloads(folder, dest, log=print, threads=1):
    """The package's downloads into dest (a folder of its own) -> [entry: key, group, title, what, file, bytes, md5,
    files]. Kept from an earlier run where the package is the same (STATE: its manifest's MD5), else made again.
    threads: the downloads made, and their MD5s taken, at once (since 2026-11-10: one after another; each is a file
    of its own, the same bytes whatever is made beside it, and listed in the plan's order). A download's own
    compression runs on the process' compression threads (util.compression_threads), 32 blocks at a time at most:
    on a node of more cores than that, one download at a time left the others idle."""
    name = os.path.basename(os.path.normpath(folder))
    stamp = util.md5(os.path.join(folder, package.MANIFEST))
    state = _state(dest)
    same = state.get("manifest_md5") == stamp
    if not same and os.path.isdir(dest):
        shutil.rmtree(dest)
    os.makedirs(dest, exist_ok=True)
    known = state.get("files") if same and isinstance(state.get("files"), dict) else {}
    _keep_state(dest, {"manifest_md5": stamp, "package": name, "files": known})
    rels = package_files(folder)
    mtime = built_time(folder)
    plan = []
    members = collections.defaultdict(list)
    for rel in rels:
        members[bundle_of(rel)].append(rel)
    for suffix, group, title, what, _chosen in sorted(BUNDLES, key=lambda b: b[0] != "_core"):  # the core first
        if not members[suffix]:  # a part the package has nothing of: none
            continue
        plan.append(dict(key=suffix.strip("_"), group=group, title=title, what=what,
                         file=f"{name}{suffix}.tar.gz", files=len(members[suffix]),
                         make=lambda path, m=members[suffix]: _tar(folder, m, path, name, mtime)))
    if os.path.isfile(os.path.join(folder, SKETCHES)):
        plan.append(dict(key="sketches", group="Sourmash sketches", title="Sourmash sketches of the genomes",
                         what="each genome's sourmash signature (taken before the build deleted the genome), one "
                              "collection: sourmash search, gather and compare read the zip as it is (the "
                              f"package's {SKETCHES})",
                         file=f"{name}_sketches.zip", files=None,
                         make=lambda path: _sketches(os.path.join(folder, SKETCHES), path)))
    if os.path.isfile(os.path.join(folder, PROTAL_SKETCH)):  # since 2026-11-19: a few GB, in no bundle
        plan.append(dict(key="protal_sketch", group="protal genome sketch",
                         title="protal's genome sketch of the species",
                         what="the genome sketch protal's database build merges into its own (about 10 entries a Mb "
                              "of each species' genome, its marker genes left out; protal's format, the "
                              f"package's {PROTAL_SKETCH})",
                         file=f"{name}_protal_sketch.bin", files=None,
                         make=lambda path: _link(os.path.join(folder, PROTAL_SKETCH), path)))
    for rel, title, what in TABLES:
        if os.path.isfile(os.path.join(folder, rel)):
            base = os.path.basename(rel)
            base = base[:-3] if base.endswith(".gz") else base
            plan.append(dict(key=base.split(".")[0], group="Metadata tables", title=title, what=what,
                             file=f"{name}_{base}.gz", files=None, source=rel,
                             make=lambda path, r=rel: _table(os.path.join(folder, r), path)))
    # the partial files of runs that were killed (since 2026-11-10: left there, and copied onto the site with the rest)
    _clear_partials(dest, [item["file"] for item in plan] + ["MD5SUMS", STATE])

    def one(item):
        return _download(item, dest, known, log)
    threads = min(max(1, int(threads or 1)), len(plan))
    if threads > 1:
        pool = concurrent.futures.ThreadPoolExecutor(threads, thread_name_prefix="release")
        try:
            done = list(pool.map(one, plan))
        finally:
            pool.shutdown(wait=True, cancel_futures=True)
    else:
        done = [one(item) for item in plan]
    out = [entry for entry, _state_of in done]
    part = util.part_of(os.path.join(dest, "MD5SUMS"))
    with open(part, "w", newline="\n") as fh:
        fh.writelines(f"{e['md5']}  {e['file']}\n" for e in out)
    util.publish(part, os.path.join(dest, "MD5SUMS"))
    _keep_state(dest, {"manifest_md5": stamp, "package": name,
                       "files": {entry["file"]: state_of for entry, state_of in done}})
    return out


def _clear_partials(folder, names):
    """The partial files (util.part_of) of these names that runs which ended left in folder, removed."""
    for name in names:
        for dead in util.dead_partials(folder, name):
            with contextlib.suppress(OSError):
                os.remove(dead)


def _json(path, value, compact=False):
    part = util.part_of(path)
    with open(part, "w", newline="\n", encoding="utf-8") as fh:
        if compact:
            json.dump(value, fh, separators=(",", ":"), ensure_ascii=False)
        else:
            json.dump(value, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    util.publish(part, path)


def write(folder, out, log=print, files=True, threads=1):
    """The package's release into out (data/, downloads/<package>/: the module's doc) -> out. files: the downloads
    made too (False: the website's data alone, the downloads' table kept); threads: the downloads made at once
    (downloads). The website's data is written once the downloads are whole (since 2026-11-10: stats.json and
    taxonomy.json before them, so that a run that failed there left the new package's numbers beside the old
    downloads)."""
    if package.read(folder) is None:
        raise SystemExit(f"release: {folder} is no finished Eukore package (no {package.MANIFEST})")
    name = os.path.basename(os.path.normpath(folder))
    started = time.time()
    bundle = is_bundle(folder)
    if bundle and files:  # an evaluation bundle holds no file to download (since 2026-11-15)
        log(f"release: {folder} is an evaluation bundle (no sequences): the website's data alone, no downloads")
        files = False
    numbers, taxonomy = stats(folder)
    data = os.path.join(out, DATA)
    os.makedirs(data, exist_ok=True)
    _clear_partials(data, ["stats.json", "taxonomy.json", "downloads.json"])
    if files:
        entries = downloads(folder, os.path.join(out, DOWNLOADS, name), log, threads)
    _json(os.path.join(data, "stats.json"), numbers)
    _json(os.path.join(data, "taxonomy.json"), taxonomy, compact=True)
    if files:
        _json(os.path.join(data, "downloads.json"),
              dict(package=name, version=numbers["version"], built=numbers["built"],
                   folder=f"{DOWNLOADS}/{name}/", compression="BGZF (gzip), level 9", files=entries))
    elif bundle:  # another package's downloads beside this one's numbers would mislead: none listed, its own kept
        listing = os.path.join(data, "downloads.json")
        try:
            with open(listing) as fh:
                kept = json.load(fh).get("package") == name
        except (OSError, ValueError, AttributeError):
            kept = False
        if not kept:
            _json(listing, dict(package=name, version=numbers["version"], built=numbers["built"],
                                folder=f"{DOWNLOADS}/{name}/", compression="BGZF (gzip), level 9", files=[]))
    log(f"release: {out} ({numbers['totals']['species']:,} species, {len(numbers['markers'])} marker categories"
        + (f", {len(entries)} downloads, {util.size_text(sum(e['bytes'] for e in entries))}" if files else "")
        + f"; {util.duration(time.time() - started)})")
    return out
