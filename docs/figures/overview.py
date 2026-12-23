#!/usr/bin/env python3
"""The Eukore overview figure: (a) the build, from its sources to the package, and (b) the package, what each of its
parts makes available. Drawn with the paper's palette (benchmarks/eukore_bench/figures.py).

    python3 docs/figures/overview.py                              # docs/figures/overview.png, the numbers below
    python3 docs/figures/overview.py --package OUT/Eukore_2026.11 # the package's own species, counts and format
    python3 docs/figures/overview.py --format svg --no_marks      # without the "added in 0.2" marks
    python3 docs/figures/overview.py --slide                      # overview_slide.png: fewer items, 16:9, the logo

The numbers are NUMBERS below: the genomes' those of the 2026-11-17 build (Eukore_2026.11, Eukore 0.2.7), the
references' those of 2026-11. With --package the species by source, the counts that head panel b and the Eukore and
format are the package's own (since 2026-12-23 the species too), and the parts of formats 8 to 10 are drawn where its
format holds them (since()); the rest is NUMBERS': update them where the sources moved.
An item that starts with "*" is a part added since Eukore 0.2 (format 5) and gets a mark (--no_marks: none; the figures
in docs/ and on the website are drawn so).
"""

import argparse
import collections
import json
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
# the palette and save() are the benchmarks' figures' (until 2026-11-12 docs/benchmarks/plot_benchmarks.py, which
# moved there: this script did not run since)
sys.path[:0] = [ROOT, os.path.join(ROOT, "benchmarks")]
from eukore_bench import figures as pb  # noqa: E402
from eukore import __version__ as VERSION, benchmarks  # noqa: E402
plt = pb.plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch  # noqa: E402 (after plot_benchmarks' rcParams)

INK, INK2, MUTED, GRID, SURFACE, BLUE = pb.INK, pb.INK2, pb.MUTED, pb.GRID, pb.SURFACE, pb.BLUE
NEW = pb.SERIES[1]            # the mark of a part added in 0.2
SOURCE_FILL = "#f3f7fd"       # the sources' and the package's boxes
STAGE_FILL = SURFACE

NUMBERS = {
    # the 2026-11-17 build's (Eukore_2026.11, 0.2.7): its species by source, its genomes' annotations by source (no
    # VEuPathDB key in that build: UCSC GenArk's 11 copies alone), 6.9 TB of genomes kept
    "ncbi_species": "28,736", "ncbi_tb": "~6.9 TB", "toga2_species": "67", "tsa_species": "4,606",
    "eukprot_species": "51", "veupathdb_species": "11", "ensembl_species": "1,901", "toga2_models": "797",
    "buscos": "129", "primer_pairs": "18", "refseq_organelle": "~2.2 GB", "fcs_gx_db": "~470 GB",
    "sources": "25", "panel_species": "133", "panel_assemblies": "3", "benchmark_tables": "23",
    "midori2_species": "~230,000",
    "rrna_primer_pairs": "10", "organelle_primer_pairs": "8", "tetranucleotides": "136", "references": "6",
    "id_systems": "7", "ncbi_date": "2026-11",
    # the build's Eukore and package format: the package's own with --package (manifest_counts), else the checkout's
    "eukore": VERSION, "format": "7",
}

# layout, in mm
WIDTH = 180
PAD, LINE, TITLE, GAP, INDENT = 1.6, 2.6, 3.6, 2.2, 2.0
FS_BODY, FS_TITLE, FS_HEAD, FS_PANEL = 6.0, 6.8, 8.0, 10
EM = 0.54 * FS_BODY * 0.3528    # DejaVu Sans: a character's width in mm, on average


def fmt(text, n):
    return text.format(**n)


def since(n, number, *items):
    """The items of a part that the package holds since format `number`: none for a package before it."""
    return [fmt(i, n) for i in items] if int(n["format"]) >= number else []


def wrap(items, w):
    """Each item (a string; "*" first marks it) as its wrapped lines [(text, marked, first)]."""
    lines = []
    for item in items:
        marked = item.startswith("*")
        text = item[1:].strip() if marked else item
        width = int((w - 2 * PAD - (INDENT if marked else 0)) / EM)
        parts = textwrap.wrap(text, width) or [""]
        lines += [(part, marked, i == 0) for i, part in enumerate(parts)]
    return lines


class Box:
    def __init__(self, title, items, w, min_h=0):
        self.title, self.w = title, w
        self.marked = title.startswith("*")
        if self.marked:
            self.title = title[1:].strip()
        self.lines = wrap(items, w)
        self.h = max(PAD * 2 + TITLE + LINE * len(self.lines), min_h)

    def draw(self, ax, x, y, fill, marks):
        """The box with its top-left corner at (x, y)."""
        ax.add_patch(FancyBboxPatch((x, y - self.h), self.w, self.h, boxstyle="round,pad=0,rounding_size=1.2",
                                    facecolor=fill, edgecolor=GRID, linewidth=0.7))
        tx = x + PAD
        if self.marked and marks:
            dot(ax, x + PAD + 0.6, y - PAD - TITLE * 0.55)
            tx += INDENT
        ax.text(tx, y - PAD - TITLE * 0.55, self.title, fontsize=FS_TITLE, fontweight="bold", color=INK,
                va="center", ha="left")
        yy = y - PAD - TITLE
        for text, marked, first in self.lines:
            indent = INDENT if (marked and marks) else 0
            if marked and marks and first:
                dot(ax, x + PAD + 0.6, yy - LINE * 0.55)
            ax.text(x + PAD + indent, yy - LINE * 0.55, text if marks else text.replace("*", ""), fontsize=FS_BODY,
                    color=INK, va="center", ha="left")
            yy -= LINE
        return y - self.h


def dot(ax, x, y):
    ax.plot([x], [y], marker="o", markersize=2.2, color=NEW, markeredgewidth=0, clip_on=False)


def column_height(boxes, gap=GAP):
    return sum(b.h for b in boxes) + gap * (len(boxes) - 1)


def column(ax, x, y, boxes, fill, marks, gap=GAP):
    """Boxes stacked from the top y down; returns [(top, bottom)] of each."""
    spans = []
    for b in boxes:
        bottom = b.draw(ax, x, y, fill, marks)
        spans.append((y, bottom))
        y = bottom - gap
    return spans


def head(ax, x, y, text, sub=None):
    ax.text(x, y, text, fontsize=FS_HEAD, fontweight="bold", color=INK, va="bottom", ha="left")
    if sub:
        ax.text(x, y - 3.0, sub, fontsize=FS_BODY, color=INK2, va="bottom", ha="left")


def arrow(ax, p, q, label=None, lw=0.9, color=INK2):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=7, linewidth=lw, color=color,
                                 shrinkA=0, shrinkB=0, clip_on=False))
    if label:
        ax.text((p[0] + q[0]) / 2, (p[1] + q[1]) / 2 + 1.0, label, fontsize=FS_BODY - 0.4, color=INK2,
                ha="center", va="bottom", bbox=dict(facecolor=SURFACE, edgecolor="none", pad=0.6))


def panel_a_content(n):
    xs, ws = 1, 50          # sources
    xf, wf = 55, 24         # fetch
    xp, wp = 83, 45         # process
    xk, wk = 132, 47        # package
    sources = [Box(t, items, ws) for t, items in [
        ("genomes", [
            fmt("NCBI assemblies (GenBank, RefSeq): {ncbi_species} species, {ncbi_tb}", n),
            fmt("TOGA2 assemblies: {toga2_species} vertebrates", n),
            fmt("* INSDC transcriptomes: {tsa_species} species with no genome", n),
            fmt("EukProt records: {eukprot_species} protists with no assembly", n)]),
        ("the genomes' own gene models", [
            fmt("NCBI · VEuPathDB ({veupathdb_species} sp.; UCSC GenArk's copies) · Ensembl "
                "({ensembl_species} sp.) · TOGA2 ({toga2_models} sp.)", n)]),
        ("marker models", [
            fmt("BUSCO eukaryota_odb12: {buscos} HMMs and their proteins", n),
            fmt("RefSeq organelle genomes ({refseq_organelle})", n),
            "* KEGG KOfam, Swiss-Prot, NCBI proteins: 9 classic markers",
            fmt("* Rfam's SSU models  ·  {primer_pairs} primer pairs", n)]),
        ("published rDNA and barcodes", [
            "EUKARYOME 2.1 long reads and SSU set  ·  ROD 1.2 operons",
            "* MIDORI2: mitochondrial SSU, COX1, CYTB"]),
        ("taxonomy and names", [
            "* NCBI taxdump, its nuclear and organelle codes",
            "* EUKARYOME 2.1's classification, made one tree",
            "PR2 5.1.1 · KSGP · SILVA 138.2* · UNITE 10.0* · MIDORI2*: names and record ids",
            "* Open Tree 3.7.3 (with GBIF, WoRMS, IRMNG, Index Fungorum ids) · BOLD BINs"]),
        ("quality screens", [
            fmt("NCBI's FCS-GX and ANI reports · FCS-GX database ({fcs_gx_db}) · tiara · UniVec", n)]
            + since(n, 8, "* GTDB's bacteria and archaea")),
    ]]
    fetch = [Box("genome set", [
        "one best assembly per species: NCBI's flags, FCS-GX and ANI exclude; then RefSeq reference, "
        "representative, level, contiguity",
        fmt("{ncbi_tb} of genomes, pruned as it goes", n),
        fmt("* {panel_species} species' {panel_assemblies} further assemblies each", n),
        "every stage resumable"], wf, min_h=column_height(sources))]
    process = [Box(t, items, wp) for t, items in [
        ("BUSCO calls", [
            "miniprot aligns the 30 nearest proteins with the genome's genetic code; hmmsearch confirms",
            "rescue pass: each Missing HMM in the genome's ORFs; a gene split across a skim's contigs joined",
            "the genome's own gene model where its HMM confirms it; the coding sequence checked",
            "the gene kept whole: exons, introns, frameshifts"]),
        ("rDNA", [
            "barrnap, ITSx: 18S spans and whole units, 18S–ITS1–5.8S–ITS2–28S (an inline 5S)",
            "* the published reads annotated alike and audited: vectors, flanks, chimeras"]),
        ("organelle genes", [
            "RefSeq's record, else the assembly's organelle molecules: nhmmer, barrnap",
            "* miniprot for the exons of a gene with introns"]),
        ("assembly metadata", [
            "one pass over the genome while it is on disk; sourmash sketch; organelle molecules kept"]),
        ("contamination windows", [
            "50 kb around each copy: tiara, FCS-GX"]),
    ]]
    package = [Box(t, items, wk) for t, items in [
        ("checks across species", [
            "own-species agreement, 99% collapses, length outliers, rDNA chimera screen, each 18S a nucleus'",
            "* MIDORI2's records screened: misnamed, chimeric, nuclear copies",
            *since(n, 8, "* the copies screened against GTDB: a prokaryote's is low; species near-identical across "
                         "genera listed"),
            "* a tier high / unverified / medium / low, with its reasons, on every copy, record and organelle "
            "gene; a tier on every genome"]),
        ("* genetics", [
            "hmmalign: intron phase, splice sites, U12, sites shared across species",
            "coding sequences and proteins; genetic-code check; duplication: haplotypes or a WGD"]),
        ("* rDNA regions and PCR", [
            "cmalign on RF01960: the 18S's V1–V9",
            fmt("in-silico PCR of {primer_pairs} primer pairs", n)]),
        ("names and ids", [
            "NCBI's and EUKARYOME's lineage on every species, record and gene",
            fmt("names in 5 more references, ids in {id_systems} systems", n),
            "* supergroup and group; empty ranks filled"]),
        ("* barcode gap", [
            "each marker's variation within a species beside its nearest other species"]),
        ("benchmarks, manifest", [
            fmt("{benchmark_tables} tables measured on the package; the manifest written last", n)]),
    ]]
    cols = [(xs, ws, sources, SOURCE_FILL), (xf, wf, fetch, STAGE_FILL), (xp, wp, process, STAGE_FILL),
            (xk, wk, package, STAGE_FILL)]
    return cols


def panel_a(ax, n, marks):
    """The build: sources -> fetch -> process (per genome) -> package (across species)."""
    cols = panel_a_content(n)
    top_pad = 13
    H = top_pad + 3.6 + max(column_height(b) for _x, _w, b, _f in cols) + 4
    ax.set_xlim(0, WIDTH)
    ax.set_ylim(0, H)
    ax.set_aspect("equal")
    ax.axis("off")
    top = H - top_pad
    ax.text(0, H - 1, "a", fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    ax.text(5, H - 1, "The build: every eukaryote genome NCBI holds, to one package", fontsize=FS_HEAD,
            fontweight="bold", va="top", ha="left")
    heads = [(fmt("sources: {sources}", n), fmt("NCBI's tables, the references of {ncbi_date}", n)),
             ("fetch", "the network stage"), ("process", "each genome once, in parallel"),
             ("package", "all species together")]
    spans = []
    for (x, w, boxes, fill), (title, sub) in zip(cols, heads):
        head(ax, x, top + 1.0, title, sub)
        spans.append(column(ax, x, top - 3.6, boxes, fill, marks))
    s_spans, f_spans, p_spans, k_spans = spans
    (xs, ws, _, _), (xf, wf, _, _), (xp, wp, _, _), (xk, _, _, _) = cols
    f_top, f_bot = f_spans[0]
    for t, b in s_spans:
        arrow(ax, (xs + ws, (t + b) / 2), (xf - 0.3, (t + b) / 2))
    p_mid = (p_spans[0][0] + p_spans[-1][1]) / 2
    arrow(ax, (xf + wf, (f_top + f_bot) / 2), (xp - 0.3, (f_top + f_bot) / 2))
    arrow(ax, (xp + wp, p_mid), (xk - 0.3, p_mid))
    if marks:
        dot(ax, WIDTH - 46, H - 2.6)
        ax.text(WIDTH - 44, H - 2.6, "and *: added since Eukore 0.2 (package format 5)", fontsize=FS_BODY,
                color=INK2, va="center", ha="left")
    return H


def panel_b_content(n):
    w = 42.6
    row1 = [Box(t, items, w) for t, items in [
        ("taxonomy and names", [
            "species.tsv: NCBI lineage, its empty ranks filled; EUKARYOME lineage; names in PR2, KSGP, SILVA*, "
            "UNITE*, MIDORI2*",
            "* supergroup and group of every species",
            "* crossrefs.tsv: Open Tree, GBIF, WoRMS, IRMNG, Index Fungorum, UNITE SH, BOLD BIN",
            "genomes.tsv: accession, flags, rRNA copies, genetic code*, duplication*, type material*",
            *since(n, 8, "* prokaryote_screen.tsv: the copies' windows against GTDB"),
            "* taxonomy/: NCBI's, cut to the package, 3 codes per node; EUKARYOME's as one tree; PR2's and "
            "KSGP's records linked"]),
        ("busco/, markers/", [
            fmt("{buscos} BUSCOs and 9 classic markers* × every species with a genome", n),
            "copies/: each gene whole, introns and all",
            "* cds/, proteins/: by the genome's code",
            "features.tsv: exons, introns, frameshifts, masked runs, assembly gaps",
            "* introns.tsv, intron_sites.tsv: each intron's phase, sites, class; the sites shared across species",
            "copies.tsv: each copy's call, checks, confidence",
            "loci.tsv: each BUSCO's call rate per group, to choose loci by"]),
        ("rrna/", [
            "records: 18S spans and whole units (18S, ITS1, 5.8S, ITS2, 28S, 5S) of genomes, EUKARYOME (long "
            "reads, SSU set) and ROD, labelled down to the rank their label reaches",
            "checks, chimera screen, confidence",
            "* audit.tsv: what was cut off a published read",
            "* regions.tsv: V1–V9 of every 18S",
            fmt("* amplicons.tsv: in-silico PCR of {rrna_primer_pairs} primer pairs", n)]),
        ("organelle/", [
            "mitochondrion: SSU, LSU, 5S; COX1, CYTB, COX3*, nad1*, nad5*, atp6*",
            "plastid: SSU, LSU, 5S; rbcL, matK, tufA, psbA*, ycf1*, the trnH–psbA spacer*",
            "* cds, proteins by the organelle's code; checks and confidence per gene",
            fmt("* amplicons.tsv: {organelle_primer_pairs} primer pairs", n),
            fmt("* MIDORI2's SSU, COX1, CYTB: {midori2_species} species without a RefSeq mitochondrion", n),
            "molecules.fna.gz: the organelles, whole"]),
    ]]
    row2 = [Box(t, items, w) for t, items in [
        ("metadata/", [
            "assembly.tsv.gz: size, contiguity, gaps, GC and its spread, masking, CpG, telomeres",
            fmt("{tetranucleotides} tetranucleotides; sourmash sketches", n),
            "ncbi.tsv.gz: NCBI's own summary",
            "* codons.tsv.gz: the genetic-code evidence",
            *since(n, 8, "* species_pairs.tsv: species near-identical across genera"),
            *since(n, 9, "* species_dropped.tsv: crosses and isolates' twins left out",
                   "* for protal: species_groups.tsv; prokaryote_contigs.tsv, the prokaryotes' contigs in its sketch's "
                   "genomes, by k-mers" + (" and marker genes" if int(n["format"]) >= 10 else ""))]),
        ("* intraspecific/", [
            fmt("{panel_species} species × {panel_assemblies} further assemblies: their copies, rDNA and "
                "organelle genes", n),
            "barcode_gap.tsv: per marker, identity within the species beside its nearest other species"]),
        ("benchmarks/", [
            fmt("{benchmark_tables} tables: completeness, agreement with OrthoDB and the genomes' annotation, "
                "resolution, rDNA, organelle genes, names, primers*, overlap with other databases, "
                "run time", n),
            "summary.json: the headline figures"]),
        ("manifest.json", [
            fmt("format {format}; the version of every input; the package's counts; every file's size and MD5; "
                "written last", n),
            "read by protal (its 30 BUSCOs), phylogenetics, primer design, contamination screens: plain TSV, "
            "by column header"]),
    ]]
    return w, row1, row2


def panel_b(ax, n, marks, counts):
    """The package: one row per species, and what each part holds."""
    w, row1, row2 = panel_b_content(n)
    gap = 2.6
    if counts:  # as many lines as the panel's width takes (since 2026-11-17: format 7's seven counts ran past it)
        lines = [""]
        for item in (f"{k}: {v}" for k, v in counts):
            joined = f"{lines[-1]}  ·  {item}" if lines[-1] else item
            if len(joined) * EM > WIDTH - 6 and lines[-1]:
                lines.append(item)
            else:
                lines[-1] = joined
    else:
        lines = [fmt("the first full build: {ncbi_species} species with a genome, {tsa_species} with a transcriptome, "
                     "{eukprot_species} with records; each with its {buscos} BUSCOs, rDNA, organelle genes", n)]
    top_pad = 13 + LINE * (len(lines) - 1)
    h1, h2 = max(b.h for b in row1), max(b.h for b in row2)
    H = top_pad + h1 + gap + h2 + 2
    ax.set_xlim(0, WIDTH)
    ax.set_ylim(0, H)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0, H - 1, "b", fontsize=FS_PANEL, fontweight="bold", va="top", ha="left")
    ax.text(5, H - 1, "The package: plain TSV and gzipped FASTA, one row per species", fontsize=FS_HEAD,
            fontweight="bold", va="top", ha="left")
    for i, line in enumerate(lines):
        ax.text(5, H - 5.6 - LINE * i, line, fontsize=FS_BODY, color=INK2, va="top", ha="left")
    top = H - top_pad
    xs = [1 + i * (w + gap) for i in range(4)]
    for x, b in zip(xs, row1):
        b.draw(ax, x, top, SOURCE_FILL, marks)
    for x, b in zip(xs, row2):
        b.draw(ax, x, top - h1 - gap, SOURCE_FILL, marks)
    return H


def manifest_counts(package, short=False):
    """The package's counts for panel b's head (its manifest's), and its Eukore, format and species by source
    (species.tsv's; since 2026-12-23) into NUMBERS. short: the slide's line, without the taxa (since 2026-11-17: with
    the species of organelle genes alone it ran off the slide)."""
    with open(os.path.join(package, "manifest.json")) as fh:
        m = json.load(fh)
    c = m["counts"]
    NUMBERS.update(eukore=str(m.get("eukore", VERSION)), format=str(m.get("format", NUMBERS["format"])))
    NUMBERS["sources"] = str(int(NUMBERS["sources"]) + len(since(NUMBERS, 8, "GTDB")))
    held = collections.Counter(r["source"] for r in benchmarks.rows_of(os.path.join(package, "species.tsv")))
    if held:  # a model species' reference is an NCBI assembly too
        NUMBERS.update(ncbi_species=f"{held['ncbi'] + held['model']:,}", toga2_species=f"{held['toga2']:,}",
                       tsa_species=f"{held['tsa']:,}", eukprot_species=f"{held['no_assembly']:,}")
    organelle = sum(sum(v.values()) for v in c.get("organelle_genes", {}).values())
    # the species of organelle genes alone (format 7; since 2026-11-17: 244,135 of the 2026-11 build's 328,262)
    alone = [("organelle genes alone", f"{c['species_organelle_only']:,}")] if c.get("species_organelle_only") else []
    return [("species with a genome", f"{c['species']:,}"), ("rDNA alone", f"{c.get('species_rrna_only', 0):,}"),
            *alone, ("BUSCO and marker copies", f"{c['copies']:,}"), ("rDNA records", f"{c['rrna_records']:,}"),
            ("organelle genes", f"{organelle:,}")] + ([] if short else [("taxa", f"{c['taxa']:,}")])


def slide(n, counts):
    """The simplified overview for a presentation: a 16:9 slide, sources -> build -> package, with the logo."""
    global PAD, LINE, TITLE, GAP, INDENT, FS_BODY, FS_TITLE, FS_HEAD, EM
    PAD, LINE, TITLE, GAP, INDENT = 2.6, 5.0, 6.4, 3.2, 3.6
    FS_BODY, FS_TITLE, FS_HEAD = 11.0, 12.5, 15.0
    EM = 0.57 * FS_BODY * 0.3528
    W, H = 338, 190
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_aspect("equal")
    ax.axis("off")
    logo = plt.imread(os.path.join(HERE, "..", "logo", "eukore_logo.png"))
    lh = 34
    lw = lh * logo.shape[1] / logo.shape[0]
    ax.imshow(logo, extent=[4, 4 + lw, H - 3 - lh, H - 3], zorder=3, interpolation="lanczos")
    ax.text(4 + lw + 10, H - 13, "Every eukaryote genome at NCBI, to one checked package of marker genes",
            fontsize=18, fontweight="bold", color=INK, va="center", ha="left")
    ax.text(4 + lw + 10, H - 24, fmt("Eukore {eukore}  ·  package format {format}  ·  NCBI's tables and the "
                                    "references of {ncbi_date}", n),
            fontsize=FS_BODY, color=INK2, va="center", ha="left")
    top = H - 48
    xs, ws = 4, 96          # sources
    xb, wb = 116, 96        # the build
    xk, wk = 224, 110       # the package
    sources = [Box(t, items, ws) for t, items in [
        ("genomes", [
            fmt("NCBI: {ncbi_species} species, {ncbi_tb}", n),
            fmt("TOGA2: {toga2_species} vertebrates", n),
            fmt("transcriptomes: {tsa_species} species", n),
            fmt("EukProt records: {eukprot_species} protists", n)]),
        ("models", [
            fmt("BUSCO eukaryota_odb12: {buscos} genes", n),
            "RefSeq organelle genomes",
            fmt("KOfam: 9 classic markers; Rfam's SSU models; {primer_pairs} primer pairs", n),
            "gene models: NCBI, Ensembl, VEuPathDB, TOGA2",
            "published records: EUKARYOME, ROD, MIDORI2"]),
        ("names and ids", [
            "NCBI's and EUKARYOME's taxonomy; PR2, KSGP, SILVA, UNITE, MIDORI2",
            "Open Tree, GBIF, WoRMS, IRMNG, BOLD"]),
        ("quality", ["NCBI's FCS-GX and ANI reports, tiara" + (", GTDB" if since(n, 8, "GTDB") else "")]),
    ]]
    build = [Box(t, items, wb) for t, items in [
        ("fetch: the genome set", ["one best assembly per species; contaminated and misidentified ones excluded"]),
        ("process: each genome once", [
            "BUSCO genes: miniprot, then BUSCO's HMMs; the genome's own gene model where it agrees",
            "rDNA operons: barrnap, ITSx; the published reads audited",
            "organelle genes; assembly metadata; 50 kb windows for contamination screens"]),
        ("package: all species together", [
            "own-species, 99% and chimera checks; MIDORI2 screened; a confidence tier on every copy, "
            "record and gene",
            "introns, proteins, genetic code; 18S V1–V9; in-silico PCR; names and ids; barcode gap",
            fmt("{benchmark_tables} benchmarks; manifest with checksums", n)]),
    ]]
    package = [Box(t, items, wk) for t, items in [
        ("BUSCO genes", [
            fmt("{buscos} per species and 9 classic markers, each whole with its introns; CDS, proteins, "
                "intron sites", n)]),
        ("rDNA", [fmt("18S and whole operons of genomes, EUKARYOME and ROD, audited; V1–V9; "
                      "{rrna_primer_pairs} primer pairs", n)]),
        ("organelle genes", [
            fmt("rRNA, COX1, CYTB, rbcL, matK, ...; {organelle_primer_pairs} primer pairs; MIDORI2's barcodes "
                "of {midori2_species} more species", n)]),
        ("taxonomy", [fmt("NCBI and EUKARYOME lineage on every record; names in 5 more references; ids in "
                          "{id_systems} systems", n)]),
        ("also", [fmt("assembly metadata, sketches; barcode gap of {panel_species} species; benchmarks; "
                      "plain TSV and FASTA", n)]),
    ]]
    heads = [(xs, fmt("{sources} sources", n)), (xb, "the build"), (xk, "the package: one row per species")]
    for x, title in heads:
        ax.text(x, top + 2, title, fontsize=FS_HEAD, fontweight="bold", color=INK, va="bottom", ha="left")
    s_spans = column(ax, xs, top - 2, sources, SOURCE_FILL, False)
    b_spans = column(ax, xb, top - 2, build, STAGE_FILL, False, gap=GAP * 2)
    k_spans = column(ax, xk, top - 2, package, SOURCE_FILL, False)
    s_mid = (s_spans[0][0] + s_spans[-1][1]) / 2
    b_mid = (b_spans[0][0] + b_spans[-1][1]) / 2
    k_mid = (k_spans[0][0] + k_spans[-1][1]) / 2
    for (t, b) in s_spans:
        arrow(ax, (xs + ws, (t + b) / 2), (xb - 0.5, min(max((t + b) / 2, b_spans[-1][1] + 6), b_spans[0][0] - 6)),
              lw=1.4)
    for (t, b) in b_spans[:-1]:
        y = (b + b_spans[b_spans.index((t, b)) + 1][0]) / 2
        arrow(ax, (xb + wb / 2, b), (xb + wb / 2, b_spans[b_spans.index((t, b)) + 1][0] + 0.5), lw=1.4)
    arrow(ax, (xb + wb, b_mid), (xk - 0.5, min(max(b_mid, k_spans[-1][1] + 6), k_spans[0][0] - 6)), lw=1.4)
    if counts:
        line = "  ·  ".join(f"{k}: {v}" for k, v in counts)
    else:
        line = fmt("the first full build: {ncbi_species} species with a genome, {tsa_species} with a transcriptome, "
                   "{eukprot_species} with records", n)
    # a line longer than the slide is drawn smaller, not past its edges (since 2026-11-17: format 7's counts)
    ax.text(W / 2, 3, line, fontsize=FS_BODY * min(1.0, (W - 16) / (len(line) * EM)), color=INK2, va="bottom",
            ha="center")
    return fig


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--package", help="a package whose species, counts and format are drawn")
    p.add_argument("--out", default=HERE)
    p.add_argument("--name", help="the file's name (overview; overview_slide with --slide)")
    p.add_argument("--format", default="png", choices=("png", "svg", "pdf"))
    p.add_argument("--no_marks", action="store_true", help="no marks on the parts added in 0.2")
    p.add_argument("--slide", action="store_true", help="the simplified 16:9 version, with the logo")
    a = p.parse_args(argv)
    counts = manifest_counts(a.package, short=a.slide) if a.package else None
    os.makedirs(a.out, exist_ok=True)
    if a.slide:
        print(pb.save(slide(NUMBERS, counts), a.out, a.name or "overview_slide", a.format))
        return
    a.name = a.name or "overview"
    # the panels' heights come from their content: lay them out once on throwaway axes
    probe = plt.figure()
    ha = panel_a(probe.add_subplot(211), NUMBERS, not a.no_marks)
    hb = panel_b(probe.add_subplot(212), NUMBERS, not a.no_marks, counts)
    plt.close(probe)
    fig = plt.figure(figsize=(WIDTH / 25.4, (ha + hb) / 25.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[ha, hb], hspace=0, left=0, right=1, top=1, bottom=0)
    panel_a(fig.add_subplot(gs[0]), NUMBERS, not a.no_marks)
    panel_b(fig.add_subplot(gs[1]), NUMBERS, not a.no_marks, counts)
    print(pb.save(fig, a.out, a.name, a.format))


if __name__ == "__main__":
    main()
