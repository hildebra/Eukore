"""The BUSCO genes called in a genome (since 2026-11-05; compleasm's method on BUSCO's eukaryota_odb12, odb.py): Eukore's
own copies, in place of EukDetect1's and EukDetect2's.

1. miniprot aligns the genome's queries (odb.Odb.queries: the nearest species' proteins and the ancestral variants of
   each locus) with the genome's genetic code (NCBI's, `table`: a ciliate's or a diplomonad's TAA and TAG are
   glutamine), keeping alignments of OUTS of a protein's best score (several per protein: a second copy); a genome
   over placement.CHUNK_BASES in pieces, a contig over that in overlapping windows (since 2026-11-10: whole_contigs);
2. per locus, the alignments overlapping on a contig's strand are one candidate region, of the alignments with
   MIN_IDENTITY and MIN_COVERAGE of their protein;
2b. a split copy (join_split, since 2026-11-14; after the rescue pass, 5): a locus without a complete region whose
   query's partial alignments lie on different contigs, tile its protein in order (JOIN_OVERLAP residues of overlap at
   most) and reach their contigs' ends where the gene goes on (JOIN_EDGE: a skim's gene cut by its contigs' ends) is
   one copy where the HMMs confirm their proteins joined as in 3: Single where that covers COMPLETE of the profile,
   else Fragmented; `model` joined, its copy the pieces' joined by JOIN_GAP N (a `join` feature), its place its best
   piece's (the anchor). miniprot keeps a query's alignments of JOIN_OUTS of its best score for it (the first pass
   OUTS of them);
3. hmmsearch scores the translations of a region's TOP_K best alignments (by miniprot's score) against every locus'
   HMM: a region is the locus where its best HMM is the locus' own at the locus' BUSCO score cutoff (scores_cutoff) or
   more, and its gene the confirmed alignment of the best HMM score;
4. a confirmed region is complete where its HMM alignment covers COMPLETE of the profile, else a fragment. The locus is
   Single (one complete region), Duplicated (more: the best by score is the copy, the others counted), Fragmented
   (fragments alone: the best), or Missing;
5. the rescue pass (rescue(), since 2026-11-06) of a Missing locus: its HMM searched in the genome's six-frame ORFs
   (esl-translate) places it, and miniprot aligns its queries and the HMM's hits joined (the "self" protein) on that
   place again, with sensitive seeding; the HMMs confirm as in 3. Its copy is `rescued` (a medium confidence: its span
   may be short of the gene's ends, and no own-protein run confirmed it);
6. the gene model (annotated(), since 2026-11-06): in a genome with its own gene models (annotation.py: NCBI's, else
   Ensembl's, else TOGA2's), a copy takes the annotated transcript sharing the most coding bases with miniprot's model
   where the locus' HMM confirms its translation at ANNOTATION_SHARE of miniprot's score or more (`model` the source:
   ncbi, ensembl, toga2), else keeps miniprot's. Since 2026-11-09 not a model with a stop inside its protein where
   miniprot's has none, nor one whose protein is over ANNOTATION_LONGER times miniprot's and the profile's (a fusion
   of two genes, which the HMM's score does not see). Since 2026-11-10 nor a fragment where miniprot's is complete; and
   a Fragmented locus whose model taken (or recovered) is complete is Single: a row's status and hmm_coverage are its
   shipped model's. Its identity, coverage, score and query stay miniprot's alignment's (how the gene was found).

A copy's coding sequence (`spliced`) leaves out the bases of miniprot's frameshifts (its CIGAR's F and G), which its
GFF keeps inside the CDS; they are `frameshift` features of the copy.

The coding sequence checked (since 2026-11-09; until then the HMM confirmed miniprot's own translation and the package
shipped the exons joined, unchecked: a call's frame lost by a misread of miniprot's output went out as a protein of
stops). Each confirmed alignment's coding sequence, as its copy would ship it, is translated and set beside the
protein the HMM confirmed (cds_state): `clean` where no stop is inside it and CDS_AGREE of its 5-mers are in that
protein, else `stops` or `mismatch`. A region's confirmed alignments are taken clean first (cleanest), complete before
a fragment as the best is, by HMM score; a locus' regions too (choose: a Duplicated locus' gene before its pseudogene
copy). A copy still not clean is aligned again on its place with RECOVER_RUNS' miniprot settings (recover), and a clean
model the HMMs confirm there takes its place: `recovered`. One that stays unclean ships as it is, its cds_check saying
why (the package flags it). A Duplicated locus' other complete copies, the ALTERNATES best, are kept whole beside it
(`alternates`): the package takes one of them where the chosen copy's lineage does not fit and theirs does
(package.collect).

A copy is the genome from the gene's first codon to its last on its own strand, introns and all, uncut and in upper
case (copies.whole, no length cap), with its features on it: exons and introns, the assembly's soft-masked runs of
SOFT_MIN bases or more, and low-complexity runs (DUST's triplet score over DUST_SCORE in DUST_WINDOW bases), which the
user masks as it sees fit.
"""

import collections
import concurrent.futures
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

from . import copies as copies_mod
from . import placement

OUTS = 0.95          # miniprot --outs: a protein's alignments of this share of its best score
OUTN = 10
# compleasm's 0.4 and 0.6 lost up to half the BUSCOs of divergent genomes (2026-11-06, of 129, with the translations
# parsed right: Cyanidioschyzon 33 -> 62 with these gates and the 5 best checked, Bodo saltans 62 -> 77, Galdieria
# 105 -> 112, Plasmodium falciparum 86 -> 88, Dictyostelium 123 -> 126; duplicates 0-3 a genome). No gates at all,
# 30 more queries spread over the eukaryote groups, or all ~100,000 dataset proteins added little or nothing. The
# HMM (the locus' own best, at BUSCO's cutoff) stays the test of a call.
MIN_IDENTITY = 0.2
MIN_COVERAGE = 0.4
TOP_K = 5
# of the HMM's length, by the union of its domains' alignments; since 2026-11-15 over what the call's query protein
# itself covers of it (odb.relative, odb.query_coverage), as the markers' over their members' (hmm_spans)
COMPLETE = 0.8
SOFT_MIN = 20
DUST_WINDOW = 64
DUST_SCORE = 20.0
WINDOW = 50_000      # a copy's flanks held for a contamination screen (windows.fna.gz)
# The rescue pass (since 2026-11-06). In a genome far from every dataset species, miniprot finds no seed for many genes
# with the distant proteins (Blastocystis hominis without its own: 27 of 98 BUSCOs lost; its genes compact, introns
# ~30 bp), but the HMM finds them in the six-frame ORFs (26 of the 27 on the right gene). Aligned again on that place
# with sensitive seeding, 32 missed went to 9 (all on the right gene, spans shorter: median overlap 0.62).
ORF_MIN = 20                 # esl-translate's shortest ORF (residues)
# An assembly gap's Ns are X in esl-translate's ORFs, not stops: a gap of ~300 kb made six ORFs over hmmsearch's limit
# of HMMSEARCH_MAX residues, which aborts it (Takifugu rubripes, 2026-11-06). The ORFs are split at runs of GAP_X X.
GAP_X = 10
HMMSEARCH_MAX = 100_000
RESCUE_DOM_E = 1e-3          # a domain's independent E-value in the ORFs
RESCUE_JOIN = 20_000         # the hits joined to the best one: on its contig and strand, this far from it
RESCUE_FLANK = 5_000         # bases each side of the hits' place aligned again
RESCUE_OPTIONS = ["-k5", "-M0", "-n1", "-l4"]  # miniprot's seeding: shorter k-mers, all of them, a chain of one
RESCUE_MAX_BASES = 1_000_000_000  # a genome over this is not rescued (its six-frame ORFs' search too long)
# Step 6 (since 2026-11-06): the genome's own annotation's gene model in place of miniprot's, where the locus' HMM
# scores its translation at this share of miniprot's or more. Against NCBI's curated models miniprot's are exact (every
# intron) for 81% of Drosophila's and Arabidopsis' BUSCOs and 38% of C. elegans'; all their annotated models pass the
# cutoff. Blastocystis hominis' 2011 annotation is weaker: miniprot's model outscores it by 5% or more in 23 of 94.
ANNOTATION_SHARE = 0.95
ANNOTATION_LONGER = 1.5  # an annotated model's protein over this times miniprot's and the profile's: a fusion, not taken
STATUS = ("Single", "Duplicated", "Fragmented", "Missing")
# The coding sequence checked (since 2026-11-09; module docstring)
CDS_AGREE = 0.9          # of a copy's translated 5-mers, this share in the protein its HMM confirmed: not a mismatch
CDS_KMER = 5
CDS_STATES = ("clean", "recovered", "stops", "mismatch")
RECOVER_FLANK = 2_000    # an unclean copy's bases each side aligned again
RECOVER_RUNS = ((), ("-J", "15"), tuple(RESCUE_OPTIONS))  # miniprot's: as it is, a cheaper intron, sensitive seeding
ALTERNATES = 3           # a Duplicated locus' other complete copies kept whole, the best HMM scores first
# Split copies (since 2026-11-14; module docstring, step 2b). Yeast, Drosophila and Blastocystis hominis cut into
# 1-3 kb contigs, 0-300 bases lost between two, each on a random strand (held-out queries; the first pass alone):
# Single 107 -> 62, 125 -> 68 and 54 -> 30 of whole. At OUTS a split gene's lesser piece is rarely kept (joined:
# yeast +2 Single, Drosophila +5); at 0.2, +13, +16, +2. A right join's pieces end 0-12 bases from their contigs'
# ends mostly (introns: up to 1.8 kb), every wrong one's 299 or more (7 of 60 joins without JOIN_EDGE: a paralog's or
# another gene's piece); within 200 bases 51 joins, all right. The whole run (rescue, recovery): Single 62 -> 75,
# 68 -> 87, 37 -> 40, the whole genomes' calls unchanged. miniprot's own --outs at OUTS keeps a few other alignments
# than best_of_each's OUTS of the JOIN_OUTS run (best_of_each).
JOIN = True
JOIN_OUTS = 0.2          # the first pass' miniprot --outs; the calls take OUTS of these (best_of_each), the join all
JOIN_OUTN = 30
JOIN_EDGE = 200          # bases at most from a piece's alignment to its contig's end where the gene goes on
JOIN_OVERLAP = 10        # residues of its protein two pieces may share
JOIN_MAX = 4             # pieces of a chain at most
JOIN_GAP = 100           # N between two pieces in a joined copy (an assembly gap of unknown length, AGP's 100)


def frameshifts(cigar):
    """miniprot's CIGAR (cg:Z) -> [(index, n)]: n bases at an index of the coding sequence (the exons joined, on the
    gene's strand) that a frameshift (F, G) leaves out of the reading frame; M and D read 3 bases an amino acid, I none;
    a phase-0 intron (N) is not in the coding sequence, a phase-1 or phase-2 one (U, V: "n nucleotides and 1 amino
    acid", miniprot's manual) holds the 3 bases of the codon it splits (until 2026-11-06 left out: each such intron
    put the frameshifts after it 3 bases early)."""
    out, at = [], 0
    for n, op in re.findall(r"(\d+)([MIDFGNUV])", cigar):
        if op in "MD":
            at += 3 * int(n)
        elif op in "UV":
            at += 3
        elif op in "FG":
            out.append((at, int(n)))
            at += int(n)
    return out


def in_frame(cds, shifts):
    """A coding sequence without its frameshifts' bases (frameshifts()). miniprot's GFF keeps them in the CDS, so that
    the exons joined read out of frame after the first (until 2026-11-06: 17 of 69 held-out Blastocystis hominis calls
    with an internal stop; left out, 3, and 21 -> 24 of its BUSCOs concordant with OrthoDB's). The exons stay as they
    are: a copy's coding sequence can be a base or two shorter than its exons."""
    if not shifts:
        return cds
    parts, at = [], 0
    for i, n in shifts:
        parts.append(cds[at:i])
        at = i + n
    return "".join(parts) + cds[at:]


def parse_alignments(text):
    """miniprot's GFF with --trans -> [dict(query, locus, contig, start, end, strand, score, identity, qstart, qend,
    exons [(start, end)] in genome order, protein, shifts (frameshifts())] (positions 1-based inclusive). miniprot
    writes an alignment's ##PAF (its CIGAR) and ##STA (its translation) before its mRNA line; until 2026-11-06 the
    translation was taken for the alignment before, so that the HMM scored a neighbour's protein (a copy at one place
    confirmed by another's: false duplicates). Its stop_codon (GENCODE's rule: in the mRNA, not the CDS) is coding, its
    last exon's (until 2026-11-06 left out: every copy ending in a stop held a 3-base "intron" at its end)."""
    out, cur, pending, cigar = [], None, "", ""
    for line in text.splitlines():
        if line.startswith("##PAF"):
            cigar = next((t[5:] for t in line.split("\t") if t.startswith("cg:Z:")), "")
            continue
        if line.startswith("##STA"):
            pending = line.split("\t", 1)[1].strip() if "\t" in line else line[5:].strip()
            continue
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        attrs = dict(a.split("=", 1) for a in f[8].split(";") if "=" in a)
        if f[2] == "mRNA":
            target = attrs.get("Target", "").split()
            cur = dict(query=target[0], locus=target[0].split("~", 1)[0], contig=f[0], start=int(f[3]),
                       end=int(f[4]), strand=f[6], score=float(f[5]) if f[5] != "." else 0.0,
                       identity=float(attrs.get("Identity", 0)), qstart=int(target[1]), qend=int(target[2]),
                       exons=[], protein=pending, shifts=frameshifts(cigar))
            out.append(cur)
            pending, cigar = "", ""
        elif f[2] in ("CDS", "stop_codon") and cur is not None:
            cur["exons"].append((int(f[3]), int(f[4])))
    for a in out:
        merged = []
        for x, y in sorted(a["exons"]):  # a stop codon touching its exon is that exon's end
            if merged and x <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], y))
            else:
                merged.append((x, y))
        a["exons"] = merged
    return out


def best_of_each(alignments, outs=OUTS, outn=OUTN):
    """miniprot's --outs and --outn over alignments of several runs (a genome in pieces: placement.chunks), or of one
    run at a lower --outs (the join's, since 2026-11-14) -> each query's of `outs` of its best score or more, its `outn`
    best (until 2026-11-06 applied in each piece alone: a weak paralogue, its protein's best in its piece, was kept).
    By the GFF's score: miniprot's own --outs, by its internal one, keeps a few others (a cut Drosophila's 4,490 at
    0.95: 6 of them not here, 7 here not there)."""
    by_query = collections.defaultdict(list)
    for a in alignments:
        by_query[a["query"]].append(a)
    out = []
    for hits in by_query.values():
        top = max(a["score"] for a in hits)
        out += sorted((a for a in hits if a["score"] >= outs * top), key=lambda a: -a["score"])[:outn]
    return out


def regions(alignments, lengths):
    """Per locus, the alignments' regions: overlapping alignments on a contig's strand are one -> {locus: [best
    alignment of each region, with its region's span]}; alignments under MIN_IDENTITY or MIN_COVERAGE of their protein
    (lengths: {query: protein length}) left out."""
    by_locus = collections.defaultdict(list)
    for a in alignments:
        cov = (a["qend"] - a["qstart"] + 1) / max(lengths.get(a["query"], 0), 1)
        if a["identity"] >= MIN_IDENTITY and cov >= MIN_COVERAGE:
            by_locus[a["locus"]].append(dict(a, coverage=cov))
    out = {}
    for locus, hits in by_locus.items():
        groups = []
        for a in sorted(hits, key=lambda a: (a["contig"], a["strand"], a["start"])):
            g = groups[-1] if groups else None
            if g and g["contig"] == a["contig"] and g["strand"] == a["strand"] and a["start"] <= g["end"]:
                g["end"] = max(g["end"], a["end"])
                g["members"].append(a)
            else:
                groups.append(dict(contig=a["contig"], strand=a["strand"], start=a["start"], end=a["end"],
                                   members=[a]))
        out[locus] = []
        for g in groups:
            ranked = sorted(g["members"], key=lambda a: (a["score"], a["identity"], a["query"]), reverse=True)
            out[locus].append(dict(ranked[0], region=(g["start"], g["end"]), support=len(g["members"]),
                                   top=ranked[:TOP_K]))
    return out


def edges(a, size):
    """An alignment's bases to its contig's ends on the gene's own strand -> (before its first codon, after its last);
    size: the contig's length."""
    return (a["start"] - 1, size - a["end"]) if a["strand"] == "+" else (size - a["end"], a["start"] - 1)


def split_chains(alignments, lengths, sizes=None, edge=None):
    """A gene split across contigs (step 2b; module docstring): per locus, each query's partial alignments
    (MIN_IDENTITY, no coverage gate) on JOIN_MAX different contigs at most that tile its protein in order, JOIN_OVERLAP
    residues of overlap at most, every piece but the last ending `edge` (JOIN_EDGE) bases or less before its contig's
    end on the gene's strand and every piece but the first starting as near its contig's start; the chain of the best
    summed score of each query, MIN_COVERAGE of its protein together -> {locus: [chain [alignments in the protein's
    order]]}.
    sizes: {contig: length}; None: the edges not checked (the contigs to read for a later check with them)."""
    edge = JOIN_EDGE if edge is None else edge
    by_query = collections.defaultdict(list)
    for a in alignments:
        if a["identity"] >= MIN_IDENTITY and (sizes is None or a["contig"] in sizes):
            by_query[a["query"]].append(a)
    out = collections.defaultdict(list)
    for query, hits in sorted(by_query.items()):
        if len({a["contig"] for a in hits}) < 2:
            continue
        hits.sort(key=lambda a: (a["qstart"], a["qend"], a["contig"], a["start"]))
        ends = [edges(a, sizes[a["contig"]]) if sizes is not None else (0, 0) for a in hits]
        best = (0.0, ())

        def grow(chain, total):
            nonlocal best
            if len(chain) > 1 and total > best[0]:
                best = (total, tuple(chain))
            if len(chain) == JOIN_MAX:
                return
            last = hits[chain[-1]]
            if ends[chain[-1]][1] > edge:
                return
            for j in range(chain[-1] + 1, len(hits)):
                a = hits[j]
                if a["qstart"] > last["qend"] - JOIN_OVERLAP and ends[j][0] <= edge \
                        and all(hits[i]["contig"] != a["contig"] for i in chain):
                    grow([*chain, j], total + a["score"])
        for i in range(len(hits)):
            grow([i], hits[i]["score"])
        if best[1]:
            chain = [hits[i] for i in best[1]]
            if sum(a["qend"] - a["qstart"] + 1 for a in chain) / max(lengths.get(query, 0), 1) >= MIN_COVERAGE:
                out[chain[0]["locus"]].append(chain)
    return dict(out)


def joinable(alignments):
    """The alignments that may be a chain's piece (split_chains, its edges not yet known: MIN_IDENTITY, and another
    alignment of their query on another contig before or after them on the protein, JOIN_OVERLAP residues of overlap
    at most): the contigs call reads for the join."""
    by_query = collections.defaultdict(list)
    for a in alignments:
        if a["identity"] >= MIN_IDENTITY:
            by_query[a["query"]].append(a)
    return [a for hits in by_query.values() for a in hits
            if any(b["contig"] != a["contig"] and (b["qstart"] > a["qend"] - JOIN_OVERLAP
                                                   or a["qstart"] > b["qend"] - JOIN_OVERLAP) for b in hits)]


def joined_alignment(chain, lengths):
    """A chain's pieces (split_chains) as one alignment: its protein theirs joined, its score theirs summed, its
    identity their mean by residues, its coverage of the protein by their spans; its place (contig, start, end, strand,
    exons, shifts) its anchor's, the piece of the best score (the copy's row, its window); `pieces` the chain."""
    anchor = max(chain, key=lambda a: (a["score"], a["qend"] - a["qstart"]))
    spans = [a["qend"] - a["qstart"] + 1 for a in chain]
    return dict(anchor, protein="".join(a["protein"] for a in chain), score=sum(a["score"] for a in chain),
                identity=sum(a["identity"] * n for a, n in zip(chain, spans)) / sum(spans),
                qstart=chain[0]["qstart"], qend=chain[-1]["qend"],
                coverage=sum(spans) / max(lengths.get(chain[0]["query"], 0), 1), pieces=list(chain), model="joined")


def join_split(alignments, lengths, confirmed, sizes, odb, hmm_db, hmmsearch_bin, threads, work):
    """The loci without a complete region (confirmed: confirm's, after the rescue), joined from their pieces on several
    contigs (split_chains; sizes: {contig: length} of the pieces' contigs) where the HMMs confirm the chain's protein
    as in confirm (the locus' own HMM the best, at its cutoff) -> {locus: the confirmed joined alignment
    (joined_alignment) of the best HMM score, with hmm_score and hmm_coverage}."""
    want = {locus for locus in odb.loci if not any(r["hmm_coverage"] >= COMPLETE for r in confirmed.get(locus, ()))}
    chains = split_chains([a for a in alignments if a["locus"] in want], lengths, sizes)
    # every query's chain checked (a locus' queries' at most): its TOP_K by summed score, one of each set of contigs,
    # lost a join of 26 in a cut Drosophila and of 4 in a Blastocystis (another query's chain the HMM's best); all of
    # them took 3.2 s there (of a 65 s call), 6-7 s in a cut yeast (345 chains, of a 9 s call)
    candidates = {f"j{i}": joined_alignment(chain, lengths) for i, chain in enumerate(
        chain for _locus, cs in sorted(chains.items()) for chain in cs)}
    if not candidates:
        return {}
    scores = hmmsearch({n: a["protein"] for n, a in candidates.items()}, hmm_db, hmmsearch_bin, threads, work)
    out = {}
    for name, a in candidates.items():
        got = odb.by_locus(scores.get(name, {}))
        if not got:
            continue
        locus = a["locus"]
        s, cov = got.get(locus, (0.0, 0.0))
        cov = relative(odb, a["query"], cov)
        if max(got, key=lambda h: got[h][0]) == locus and s >= odb.cutoff[locus] \
                and (locus not in out or (s, a["score"]) > (out[locus]["hmm_score"], out[locus]["score"])):
            out[locus] = dict(a, hmm_score=s, hmm_coverage=cov, region=(a["start"], a["end"]),
                              support=len(a["pieces"]), alts=[])
    return out


def hmm_shards(hmm_path, n):
    """hmm_path's models in n files (every n-th model each; fewer where it holds fewer models), made once beside it
    (each whole or not there: several runs may make them at once) -> their paths; [hmm_path] for n of 1."""
    if n <= 1:
        return [hmm_path]
    models, cur = [], []
    with open(hmm_path) as fh:
        for line in fh:
            cur.append(line)
            if line.startswith("//"):  # a model's last line
                models.append("".join(cur).rstrip("\n") + "\n")
                cur = []
    n = min(n, len(models))
    if n <= 1:
        return [hmm_path]
    paths = [f"{hmm_path}.{k + 1}of{n}" for k in range(n)]
    for k, path in enumerate(paths):
        if os.path.isfile(path) and os.path.getmtime(path) >= os.path.getmtime(hmm_path):
            continue
        part = f"{path}.{os.getpid()}.partial"
        with open(part, "w") as fh:
            fh.writelines(models[k::n])
        os.replace(part, path)
    return paths


def hmmsearch_runs(hmm_path, target, out_prefix, threads=1, binary="hmmsearch", options=()):
    """hmmsearch of target against hmm_path's models, in `threads` runs of a share of the models each at once (since
    2026-11-08: one run on every thread kept one core busy, its hmmsearch's reading of the models and the targets
    the work; 4 runs of a quarter: 8.0 s -> 2.6 s for Drosophila's 664 candidates). A model's scores and E-values
    do not depend on the other models (the targets are the same: Z, domZ), so that the hits are those of one run
    -> the runs' --domtblout files (out_prefix.<k>)."""
    shards = hmm_shards(hmm_path, threads)
    cpu = max(1, threads // len(shards))

    def one(k):
        dom = f"{out_prefix}.{k}"
        run = subprocess.run([binary, "--cpu", str(cpu), "--noali", "-o", os.devnull, *options, "--domtblout", dom,
                              shards[k], target], capture_output=True, text=True, check=False)
        if run.returncode != 0:
            raise RuntimeError(f"hmmsearch failed (exit {run.returncode}): {run.stderr.strip()[-200:]}")
        return dom
    if len(shards) == 1:
        return [one(0)]
    with concurrent.futures.ThreadPoolExecutor(len(shards)) as pool:
        doms = list(pool.map(one, range(len(shards))))
    # in one run's order (by model, as in hmm_path; a model's lines as its run gave them), so that ties go as before
    order = model_order(hmm_path)
    lines = sorted(domtbl_lines(doms), key=lambda line: order.get(line.split(None, 4)[3], len(order)))
    with open(out_prefix, "w") as fh:
        fh.writelines(lines)
    return [out_prefix]


_ORDER = {}


def model_order(hmm_path):
    """{model name: its place in hmm_path} (read once per file and its time)."""
    key = (hmm_path, os.path.getmtime(hmm_path))
    if key not in _ORDER:
        with open(hmm_path) as fh:
            names = [line.split()[1] for line in fh if line.startswith("NAME ")]
        if len(_ORDER) > 8:
            _ORDER.clear()
        _ORDER[key] = {name: i for i, name in enumerate(names)}
    return _ORDER[key]


def domtbl_lines(paths):
    """The hit lines of --domtblout files."""
    for path in paths:
        with open(path) as fh:
            yield from (line for line in fh if not line.startswith("#"))


def hmmsearch(proteins, hmm_db, binary="hmmsearch", threads=1, tmp=None):
    """Each protein's scores against the HMMs -> {protein: {hmm: (bit score, HMM coverage)}}; HMM coverage: the union
    of its domains' hmm_from..hmm_to over the HMM's length."""
    if not proteins:
        return {}
    with tempfile.TemporaryDirectory(dir=tmp) as work:
        faa = os.path.join(work, "c.faa")
        with open(faa, "w") as fh:
            fh.writelines(f">{n}\n{s.replace('*', 'X')}\n" for n, s in proteins.items() if s)
        score, spans, qlen = {}, collections.defaultdict(list), {}
        for line in domtbl_lines(hmmsearch_runs(hmm_db, faa, os.path.join(work, "dom"), threads, binary)):
            f = line.split()
            target, query, length, full = f[0], f[3], int(f[5]), float(f[7])
            score[(target, query)] = full
            qlen[query] = length
            spans[(target, query)].append((int(f[15]), int(f[16])))
    out = collections.defaultdict(dict)
    for key, s in score.items():  # the domains' union by their merged spans (until 2026-11-10 a set of every position)
        covered = sum(b - a + 1 for a, b in placement.merged(spans[key]))
        out[key[0]][key[1]] = (s, covered / max(qlen[key[1]], 1))
    return out


def dust(seq, window=DUST_WINDOW, threshold=DUST_SCORE):
    """Low-complexity runs of a sequence (DUST: in a window, the sum over its triplets of c(c-1)/2 over the window's
    triplets less one) -> [(start, end)] 0-based, end excluded, merged."""
    seq = seq.upper()
    n = len(seq)
    if n < window:
        return []
    step = window // 2
    starts = list(range(0, n - window + 1, step))
    if n % step and n > window:  # the tail
        starts.append(n - window)
    # Each triplet one number (its characters' code points, 21 bits each), each window's triplets sorted (since
    # 2026-12-10; until then a Counter a window, the same runs ~6x slower): a triplet seen c times is a run of c, whose
    # k-th member pairs with the k - 1 before it, so the window's sum of c(c-1)/2 is the sum over its triplets of their
    # place less their run's start. Integers until the division, as the Counter's sums were exact.
    c = np.frombuffer(seq.encode("utf-32-le"), np.uint32).astype(np.int64)
    rows = np.lib.stride_tricks.sliding_window_view(c[:-2] << 42 | c[1:-1] << 21 | c[2:], window - 2)[starts]
    rows.sort(axis=1)
    new = np.ones(rows.shape, bool)
    new[:, 1:] = rows[:, 1:] != rows[:, :-1]
    k = np.arange(window - 2, dtype=np.int32)
    pairs = (k - np.maximum.accumulate(np.where(new, k, 0), axis=1)).sum(axis=1).tolist()
    marked = [(s, s + window) for s, p in zip(starts, pairs) if p / (window - 3) > threshold]
    merged = []
    for a, b in sorted(marked):
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    return merged


def soft_runs(seq, min_len=SOFT_MIN):
    """Runs of lower-case bases (an assembly's soft mask) of min_len or more -> [(start, end)] 0-based."""
    return [m.span() for m in re.finditer("[a-z]+", seq) if m.end() - m.start() >= min_len]


def on_copy(intervals, start, end, strand):
    """Genome intervals of a copy's span (0-based on the span, its genome order) on the copy's own strand."""
    length = end - start + 1
    return sorted((a, b) if strand == "+" else (length - b, length - a) for a, b in intervals)


INDEX_OPTIONS = ("-k", "-M", "-L", "-b", "-T")  # miniprot's options that shape its index (its usage's "Indexing")


def split_options(options):
    """miniprot's options -> (those that shape its index, each as one word ("-k5"; "-k", "5" alike) in INDEX_OPTIONS'
    order, of one given twice the last; the others as given)."""
    indexing, others, options, i = {}, [], list(options), 0
    while i < len(options):
        o = options[i]
        if o in INDEX_OPTIONS and i + 1 < len(options):
            indexing[o] = options[i + 1]
            i += 1
        elif o[:2] in INDEX_OPTIONS and len(o) > 2:
            indexing[o[:2]] = o[2:]
        else:
            others.append(o)
        i += 1
    return [f"{o}{indexing[o]}" for o in INDEX_OPTIONS if o in indexing], others


def write_index(miniprot, threads, indexing, source, dest):
    """miniprot's index of a FASTA (-d, with its indexing options) written to dest -> why not, or None. miniprot
    writes it to its standard output and this process to the file, which sees a write fail: miniprot 0.18 exits 0
    where it cannot open or fill its -d file (a missing folder, a full disk), and aligns on a cut index without a
    word (a half index: 2 of 24 genes found, exit 0; checked 2026-11-10)."""
    with tempfile.TemporaryFile() as err:  # not beside the index: a full disk there is one of the failures to tell
        proc = subprocess.Popen([miniprot, "-t", str(threads), *indexing, "-d", "/dev/stdout", source],
                                stdout=subprocess.PIPE, stderr=err)
        why = None
        try:
            with proc.stdout, open(dest, "wb") as out:
                shutil.copyfileobj(proc.stdout, out, 1 << 22)
        except OSError as e:
            why = f"its index was not written ({e})"
            proc.kill()
        code = proc.wait()
        err.seek(0)
        last = (err.read().decode(errors="replace").strip().splitlines() or ["?"])[-1][:200]
    if why or code != 0:
        return why or last
    return None if os.path.getsize(dest) else "its index was not written (empty)"


def intron_bound(bases):
    """The longest intron of a genome of `bases` as miniprot's -I sets it (its manual: 3.6 times the square root of
    the genome's length, 10 kb at least, 300 kb at most), for the passes that name it (-G): the rescue's and the
    recovery's, on a few windows whose own length would say nothing (until 2026-11-10 without -I's two bounds: under
    10 kb for a genome under 7.7 Mb)."""
    return int(min(max(3.6 * bases ** 0.5, 10_000), 300_000))


def whole_contigs(alignments):
    """Alignments on a cut contig's windows (placement.chunks: a contig over CHUNK_BASES; since 2026-11-10) put back
    on the contig -> the alignments, every one of the windows' overlap once. A gene in two windows' overlap is aligned
    in both, the same or cut short at one window's end: of a protein's alignments of two windows that overlap on a
    contig's strand the best score is kept (of equal ones the first). Alignments of no window: as they are."""
    out, cut = [], collections.defaultdict(list)  # (query, contig, strand) -> [(alignment, its window's start)]
    for a in alignments:
        contig, shift = placement.window_of(a["contig"])
        if contig == a["contig"]:
            out.append(a)
            continue
        a = dict(a, contig=contig, start=a["start"] + shift, end=a["end"] + shift,
                 exons=[(x + shift, y + shift) for x, y in a["exons"]])
        cut[(a["query"], contig, a["strand"])].append((a, shift))
    for hits in cut.values():
        kept = []
        for a, w in sorted(hits, key=lambda h: -h[0]["score"]):  # stable: of equal scores the first window's
            if not any(w != v and a["start"] <= b["end"] and a["end"] >= b["start"] for b, v in kept):
                kept.append((a, w))
        out += [a for a, _w in kept]
    return out


def align(target, queries, miniprot, threads, table, work, options=None, index_dir=None, bases=None, outs=OUTS,
          outn=OUTN):
    """miniprot's alignments of queries {name: protein} on a genome or a windows file (in pieces where large; a contig
    over placement.CHUNK_BASES in windows, since 2026-11-10: whole_contigs) -> (alignments, why it failed or None).
    options: its intron and seeding options (default -I: the max intron 3.6 times the square root of the target's
    length). bases: the target's bases where the caller knows them (placement.chunks). outs, outn: miniprot's --outs
    and --outn (call's first pass: the join's JOIN_OUTS, JOIN_OUTN, since 2026-11-14).
    index_dir (since 2026-11-10): a folder that holds miniprot's index of each of the target's pieces, made by the
    first call that names it (miniprot -d, with the indexing options: the genetic code is one, the index holds the
    translated ORFs) and read by every later one of the same target and indexing options in place of the FASTA
    (placement.saved_indexes); the caller deletes it. For a target aligned more than once (a genome's main call and
    its hold-outs: the proteins differ, the genome does not); a single alignment only pays the index's write and
    read. The output is the same either way (miniprot 0.18, GFF with --trans, -I, tables 1 and 4: identical).
    None: the index made in memory by each run, the commands as before."""
    faa = os.path.join(work, "q.faa")
    with open(faa, "w") as fh:
        fh.writelines(f">{q}\n{p}\n" for q, p in queries.items())
    options, code = list(options or ["-I"]), ["-T", str(table or 1)]
    if index_dir is None:
        parts = placement.chunks(target, work, overlap=placement.CHUNK_OVERLAP, bases=bases)
    else:
        # the indexing options at the index's build alone; the genetic code at the alignment too: 0.18 keeps it in the
        # index and reads it there whatever -T says then (checked), a version that did not would need it
        indexing, options = split_options(options + code)
        parts, why = placement.saved_indexes(
            target, work, index_dir, [miniprot, *indexing],
            lambda source, dest: write_index(miniprot, threads, indexing, source, dest),
            overlap=placement.CHUNK_OVERLAP, bases=bases)
        if why:
            return [], "miniprot failed: " + why
    alignments = []
    for part in parts:
        run = subprocess.run([miniprot, "-t", str(threads)] + options + code + [
            "--gff", "--trans", f"--outs={outs}", f"--outn={outn}", part, faa],
            capture_output=True, text=True, check=False)
        if run.returncode != 0:
            return [], "miniprot failed: " + (run.stderr.strip().splitlines() or ["?"])[-1][:200]
        alignments += parse_alignments(run.stdout)
    return (best_of_each(whole_contigs(alignments), outs, outn) if len(parts) > 1 else alignments), None


def relative(odb, query, coverage):
    """odb.relative's coverage (since 2026-11-15), the coverage as it is for a dataset object without it."""
    f = getattr(odb, "relative", None)
    return f(query, coverage) if f else coverage


def confirm(alignments, lengths, odb, hmm_db, hmmsearch_bin, threads, work):
    """The alignments' regions the HMMs confirm (steps 2-3) -> {locus: [each region's confirmed alignment of the best
    HMM score, with hmm_score and hmm_coverage, and its region's other confirmed alignments in `alts` (since
    2026-11-09: cleanest's choice), by HMM score]}; lengths: {query: its protein's length}."""
    found = regions(alignments, lengths)
    candidates = {f"c{i}": (j, a) for i, (j, a) in enumerate(
        ((locus, j), a) for locus, rs in found.items() for j, r in enumerate(rs) for a in r["top"])}
    scores = hmmsearch({n: a["protein"] for n, (_j, a) in candidates.items()}, hmm_db, hmmsearch_bin, threads, work)
    by_region = collections.defaultdict(list)  # (locus, region) -> its confirmed alignments
    for name, (key, r) in candidates.items():
        got = odb.by_locus(scores.get(name, {}))
        if not got:
            continue
        best_hmm = max(got, key=lambda h: got[h][0])
        s, cov = got.get(r["locus"], (0.0, 0.0))
        if best_hmm == r["locus"] and s >= odb.cutoff[r["locus"]]:  # its coverage over its query's own (odb.relative)
            by_region[key].append(dict(r, hmm_score=s, hmm_coverage=relative(odb, r["query"], cov)))
    confirmed = collections.defaultdict(list)
    for (locus, _j), rs in sorted(by_region.items()):
        rs.sort(key=lambda a: (a["hmm_score"], a["score"]), reverse=True)  # stable: of equal ones, the first found
        confirmed[locus].append(dict(rs[0], alts=rs[1:]))
    return confirmed


def _kmers(protein, k=CDS_KMER):
    return {protein[i:i + k] for i in range(len(protein) - k + 1)
            if "*" not in protein[i:i + k] and "X" not in protein[i:i + k]}


def cds_state(cds, protein, table=1):
    """A copy's coding sequence as it ships (its exons joined, frameshifts out) against the protein its HMM confirmed
    -> `clean`, `stops` (a stop inside its translation by the genome's table) or `mismatch` (under CDS_AGREE of its
    5-mers in that protein: the exons do not read as the protein checked)."""
    from .gencode import translate  # noqa: PLC0415
    p = translate(cds, table)
    p = p[:-1] if p.endswith("*") else p
    if "*" in p:
        return "stops"
    mine, checked_ = _kmers(p), _kmers((protein or "").upper())
    if mine and checked_ and len(mine & checked_) < CDS_AGREE * len(mine):
        return "mismatch"
    return "clean"


def coding_of(a, contigs):
    """An alignment's coding sequence as its copy would ship it (copies.whole's exons joined, frameshifts out; a joined
    one's, its pieces' joined in the protein's order)."""
    if a.get("pieces"):
        return "".join(coding_of(p, contigs) for p in a["pieces"])
    seq = contigs[a["contig"]]
    return in_frame(copies_mod.whole(seq, a["start"], a["end"], a["strand"], a["exons"])["spliced"], a.get("shifts"))


def checked(a, contigs, table):
    """An alignment with its cds_check (cds_state of coding_of) set, measured once -> a."""
    if "cds_check" not in a:
        a["cds_check"] = cds_state(coding_of(a, contigs), a.get("protein"), table)
    return a


def is_clean(a):
    return a.get("cds_check") in ("clean", "recovered")


def cleanest(r, contigs, table):
    """A region's alignment to take (r: confirm's, the best HMM score, its region's others in r["alts"]): r where its
    coding sequence is clean, else the region's clean one of the best HMM score, complete where r is (`recovered`),
    else r."""
    checked(r, contigs, table)
    if is_clean(r):
        return r
    whole = r["hmm_coverage"] >= COMPLETE
    clean = [a for a in (checked(a, contigs, table) for a in r.get("alts", ()))
             if is_clean(a) and (a["hmm_coverage"] >= COMPLETE or not whole)]
    if not clean:
        return r
    best = max(clean, key=lambda a: (a["hmm_score"], a["score"]))
    return dict(best, cds_check="recovered", alts=r.get("alts", ()), rescued=r.get("rescued", False))


def choose(confirmed, loci):
    """Each locus' copy among its confirmed regions -> ({locus: alignment}, {locus: (status, the other complete
    regions' alignments, the best HMM scores first)}): a complete one before a fragment, then (since 2026-11-09) a
    clean coding sequence before one that is not (a Duplicated locus' gene before a pseudogene's copy), then the best
    HMM score. Single: one complete; Duplicated: more; Fragmented: fragments alone."""
    chosen, statuses = {}, {}
    for locus in loci:
        rs = confirmed.get(locus, [])
        if not rs:
            continue
        complete = [r for r in rs if r["hmm_coverage"] >= COMPLETE]
        best = max(complete or rs, key=lambda r: (is_clean(r), r["hmm_score"], r["score"]))
        chosen[locus] = best
        others = sorted((r for r in complete if r is not best), key=lambda r: (r["hmm_score"], r["score"]),
                        reverse=True)
        statuses[locus] = ("Single" if len(complete) == 1 else "Duplicated" if complete else "Fragmented", others)
    return chosen, statuses


def recover(unclean, contigs, queries, odb, miniprot, hmmsearch_bin, threads, table, hmm_db, work, intron):
    """The copies whose coding sequence is not clean (unclean: {locus: alignment}) aligned again on their place: each
    one's span and RECOVER_FLANK bases each side, by its locus' queries, with each of RECOVER_RUNS' miniprot settings
    (introns as long as `intron`); the HMMs confirm as in the first pass -> {locus: the clean confirmed alignment of the
    best HMM score on the copy's contig and strand, overlapping it, complete where it is (`recovered`)}."""
    target, starts = os.path.join(work, "recover.fna"), {}
    with open(target, "w") as fh:
        for locus, a in sorted(unclean.items()):
            seq = contigs[a["contig"]]
            lo, hi = max(1, a["start"] - RECOVER_FLANK), min(len(seq), a["end"] + RECOVER_FLANK)
            name = f"r{len(starts)}"
            starts[name] = (locus, a["contig"], lo)
            fh.write(f">{name}\n{seq[lo - 1:hi]}\n")
    q = {n: p for n, p in queries.items() if n.split("~", 1)[0] in unclean}
    lengths = {n: len(p) for n, p in q.items()}
    found = collections.defaultdict(list)
    for k, options in enumerate(RECOVER_RUNS):
        folder = os.path.join(work, f"recover{k}")
        os.makedirs(folder, exist_ok=True)
        alignments, failed = align(target, q, miniprot, threads, table, folder, ["-G", str(intron), *options])
        if failed:
            continue
        kept = []
        for a in alignments:  # back on the genome; another locus' alignment in a window is not its recovery
            locus, contig, lo = starts.get(a["contig"], (None, None, 0))
            if locus is not None and a["locus"] == locus:
                shift = lo - 1
                kept.append(dict(a, contig=contig, start=a["start"] + shift, end=a["end"] + shift,
                                 exons=[(x + shift, y + shift) for x, y in a["exons"]]))
        for locus, rs in confirm(kept, lengths, odb, hmm_db, hmmsearch_bin, threads, folder).items():
            for r in rs:
                found[locus] += [r, *r.pop("alts", ())]
    out = {}
    for locus, a in unclean.items():
        whole = a["hmm_coverage"] >= COMPLETE
        good = [checked(c, contigs, table) for c in found.get(locus, ())
                if (c["contig"], c["strand"]) == (a["contig"], a["strand"]) and c["start"] <= a["end"]
                and c["end"] >= a["start"] and (c["hmm_coverage"] >= COMPLETE or not whole)]
        good = [c for c in good if is_clean(c)]
        if good:
            best = max(good, key=lambda c: (c["hmm_score"], c["score"]))
            out[locus] = dict(best, cds_check="recovered", rescued=a.get("rescued", False))
    return out


def orf_pieces(seq, a, b):
    """An ORF (esl-translate's coords a..b, a > b on the reverse strand) split at its runs of GAP_X or more X (an
    assembly gap) -> [(piece, a, b)], the pieces of ORF_MIN to HMMSEARCH_MAX residues (hmmsearch's limit)."""
    step, out, at = (1 if a <= b else -1), [], 0
    for m in [*re.finditer(f"X{{{GAP_X},}}", seq), None]:
        end = m.start() if m else len(seq)
        if ORF_MIN <= end - at <= HMMSEARCH_MAX:
            out.append((seq[at:end], a + step * 3 * at, a + step * (3 * end - 1)))
        at = m.end() if m else at
    return out


def _records(lines, block=1 << 24):
    """A FASTA's records (header, its lines joined) from a stream (read in blocks) or an iterable of lines."""
    blocks = iter(lambda: lines.read(block), "") if hasattr(lines, "read") else ["".join(lines)]
    rest = ""
    for got in blocks:
        text = rest + got
        cut = text.rfind("\n>")
        if cut < 0:
            rest = text
            continue
        rest = text[cut + 1:]
        for rec in text[:cut].split("\n>"):
            yield rec
    if rest.strip():
        yield from rest.split("\n>")


def _field(desc, key):
    i = desc.find(key)
    if i < 0:
        return None
    j = desc.find(" ", i)
    return desc[i + len(key):j if j >= 0 else None]


def split_orfs(lines, out, prefix=""):
    """esl-translate's FASTA (lines: a stream or its lines) written to out as orf_pieces' pieces, each on one line:
    >{prefix}name.k source=.. coords=.. length=.. (since 2026-11-08 read in blocks, an ORF without an assembly gap
    written as it is)."""
    gap, write = "X" * GAP_X, out.write
    for rec in _records(lines):
        header, _, body = rec.partition("\n")
        name, _, desc = header.lstrip(">").strip().partition(" ")
        name = prefix + name
        if not name:
            continue
        seq = body.replace("\n", "").replace(" ", "").replace("\r", "")
        source, coords = _field(desc, "source="), _field(desc, "coords=")
        a, b = (int(v) for v in coords.split(".."))
        if gap not in seq:  # one piece, the ORF itself (orf_pieces')
            n = len(seq)
            if ORF_MIN <= n <= HMMSEARCH_MAX:
                write(f">{name}.0 source={source} coords={a}..{a + (3 * n - 1 if a <= b else 1 - 3 * n)} "
                      f"length={n}\n{seq}\n")
            continue
        for k, (p, x, y) in enumerate(orf_pieces(seq, a, b)):
            write(f">{name}.{k} source={source} coords={x}..{y} length={len(p)}\n{p}\n")


HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SPLIT = ("import sys; sys.path.insert(0, sys.argv[1]); from eukore.loci import split_orfs; "
         "split_orfs(sys.stdin, sys.stdout, sys.argv[2])")


def orf_file(genome, orfs, table, threads, work, translate="esl-translate"):
    """A genome's six-frame ORFs (esl-translate, split_orfs) into orfs, in `threads` pieces of its contigs at once,
    each esl-translate's and its split's own processes (since 2026-11-08: one esl-translate, its ORFs split by this
    process on one core, 11.6 s for Drosophila's 4.6 million), joined in the genome's order: the ORFs and their
    order those of one run, their names each piece's (p<k>.)."""
    pieces = [genome]
    if threads > 1:
        folder = os.path.join(work, "orf_pieces")
        os.makedirs(folder, exist_ok=True)
        pieces = placement.chunks(genome, folder, max(1, placement.genome_bases(genome) / threads))
    outs = [f"{orfs}.{k}" for k in range(len(pieces))]

    def one(k):
        err = f"{outs[k]}.err"
        with open(outs[k], "w") as fh, open(err, "w") as eh:
            tr = subprocess.Popen([translate, "-l", str(ORF_MIN), "-c", str(table or 1), pieces[k]],
                                  stdout=subprocess.PIPE, stderr=eh)
            split = subprocess.Popen([sys.executable, "-c", SPLIT, HERE, f"p{k}."], stdin=tr.stdout, stdout=fh,
                                     stderr=eh)
            tr.stdout.close()
            split.wait()
            tr.wait()
        if tr.returncode or split.returncode:
            with open(err) as eh:
                raise RuntimeError(f"esl-translate failed (exit {tr.returncode}, its split's {split.returncode}): "
                                   f"{eh.read().strip()[-200:]}")
        os.remove(err)
        if pieces[k] != genome:
            os.remove(pieces[k])
    with concurrent.futures.ThreadPoolExecutor(len(pieces)) as pool:
        list(pool.map(one, range(len(pieces))))
    with open(orfs, "wb") as fh:
        for path in outs:
            with open(path, "rb") as part:
                shutil.copyfileobj(part, fh, 1 << 24)
            os.remove(path)


def orf_hits(target, loci_, odb, table, hmmsearch_bin, threads, work, translate="esl-translate", bases=None):
    """The loci's HMMs in a genome's six-frame ORFs (esl-translate, ORF_MIN residues or more, split at assembly gaps:
    split_orfs) -> {locus: [dict(contig, strand, start, end (the ORF's span on the contig), score, hmm_from, hmm_to,
    protein (the domain's envelope on the ORF))]}, the domains of RESCUE_DOM_E or less. bases: the genome's, where
    the caller knows them (placement.chunks)."""
    hmm, wanted = os.path.join(work, "rescue.hmm"), set(loci_)
    with open(hmm, "w") as out:
        for locus in loci_:
            with open(odb.hmm[locus]) as fh:
                out.write(fh.read())
    hits = collections.defaultdict(list)
    for i, part in enumerate(placement.chunks(target, work, bases=bases)):
        orfs, dom = os.path.join(work, f"orfs{i}.faa"), os.path.join(work, f"orfs{i}.dom")
        orf_file(part, orfs, table, threads, work, translate)
        found = collections.defaultdict(list)  # ORF -> [(locus, score, hmm_from, hmm_to, env_from, env_to)]
        for line in domtbl_lines(hmmsearch_runs(hmm, orfs, dom, threads, hmmsearch_bin,
                                                ["--domE", str(RESCUE_DOM_E)])):
            f = line.split()
            locus = odb.locus_of_hmm.get(f[3], f[3])
            if locus in wanted and float(f[12]) <= RESCUE_DOM_E:
                found[f[0]].append((locus, float(f[13]), int(f[15]), int(f[16]), int(f[19]), int(f[20])))
        with open(orfs) as fh:  # the hit ORFs' places and sequences alone (a large genome's ORFs are many)
            lines = iter(fh)
            for line in lines:
                if not line.startswith(">"):
                    continue
                name, _, desc = line[1:].partition(" ")
                if name not in found:
                    continue
                seq = next(lines).strip()  # split_orfs writes an ORF on one line
                kv = dict(x.split("=", 1) for x in desc.split() if "=" in x)
                a, b = (int(v) for v in kv["coords"].split(".."))  # a > b on the reverse strand
                for locus, score, hf, ht, ef, et in found[name]:
                    hits[locus].append(dict(contig=kv["source"], strand="+" if a <= b else "-", start=min(a, b),
                                            end=max(a, b), score=score, hmm_from=hf, hmm_to=ht,
                                            protein=seq[ef - 1:et]))
        os.remove(orfs)
    return hits


def located(hits, join=RESCUE_JOIN):
    """Each locus' place from its ORF hits (orf_hits) -> {locus: (contig, start, end, self protein)}: its best hit and
    the hits on that contig and strand within `join` bases of it, those of the best scores that do not overlap on the
    HMM; the self protein their envelopes joined in the HMM's order (nearly the genome's own protein)."""
    out = {}
    for locus, hs in hits.items():
        best = max(hs, key=lambda h: h["score"])
        near = [h for h in hs if (h["contig"], h["strand"]) == (best["contig"], best["strand"])
                and h["start"] <= best["end"] + join and h["end"] >= best["start"] - join]
        chosen = []
        for h in sorted(near, key=lambda h: -h["score"]):
            if all(h["hmm_to"] < c["hmm_from"] or h["hmm_from"] > c["hmm_to"] for c in chosen):
                chosen.append(h)
        chosen.sort(key=lambda h: h["hmm_from"])
        out[locus] = (best["contig"], min(h["start"] for h in chosen), max(h["end"] for h in chosen),
                      "".join(h["protein"] for h in chosen))
    return out


def rescue(genome_path, missing, queries, odb, miniprot, hmmsearch_bin, threads, table, hmm_db, work,
           translate="esl-translate", bases=None):
    """The rescue pass (step 5) of the loci the first pass left Missing -> {locus: [confirmed alignments, rescued]}:
    the locus' HMM in the genome's six-frame ORFs places it (located); on that place and RESCUE_FLANK bases each side,
    miniprot with RESCUE_OPTIONS aligns the locus' queries and its self protein; the HMMs confirm as in the first pass.
    Introns as long as the first pass allows (-G: intron_bound of the genome's bases; `bases` where the caller knows
    them, since 2026-11-10, else estimated from the file's size)."""
    places = located(orf_hits(genome_path, missing, odb, table, hmmsearch_bin, threads, work, translate, bases))
    if not places:
        return {}
    by_contig = collections.defaultdict(list)
    for locus, (contig, start, end, _p) in places.items():
        by_contig[contig].append((locus, start, end))
    contigs = placement.read_spans(genome_path, {c: [(s - RESCUE_FLANK, e + RESCUE_FLANK) for _l, s, e in w]
                                                 for c, w in by_contig.items()})
    target = os.path.join(work, "rescue.fna")
    starts = {}  # window -> (locus, contig, its first base on the contig)
    with open(target, "w") as fh:
        for contig, wanted in sorted(by_contig.items()):
            seq = contigs[contig]
            for locus, start, end in wanted:
                lo, hi = max(1, start - RESCUE_FLANK), min(len(seq), end + RESCUE_FLANK)
                name = f"w{len(starts)}"
                starts[name] = (locus, contig, lo)
                fh.write(f">{name}\n{seq[lo - 1:hi]}\n")
    q = {n: p for n, p in queries.items() if n.split("~", 1)[0] in places}
    q.update({f"{locus}~{locus}_self": p[3] for locus, p in places.items() if p[3]})
    intron = intron_bound(bases or placement.genome_bases(genome_path))
    alignments, failed = align(target, q, miniprot, threads, table, work, ["-G", str(intron)] + RESCUE_OPTIONS)
    if failed:
        raise RuntimeError(f"rescue: {failed}")
    kept = []
    for a in alignments:  # back on the genome; another locus' alignment in a window is not this rescue's
        locus, contig, lo = starts[a["contig"]]
        if a["locus"] != locus:
            continue
        shift = lo - 1
        kept.append(dict(a, contig=contig, start=a["start"] + shift, end=a["end"] + shift,
                         exons=[(x + shift, y + shift) for x, y in a["exons"]]))
    confirmed = confirm(kept, {n: len(p) for n, p in q.items()}, odb, hmm_db, hmmsearch_bin, threads, work)
    return {locus: [dict(r, rescued=True) for r in rs] for locus, rs in confirmed.items()
            if locus in places and locus in missing}


def frameshift_features(exons, shifts):
    """A copy's frameshifts (shifts: frameshifts() on its coding sequence) as features: [("frameshift", start, end)]
    on the copy (0-based, end excluded), exons: the copy's [(start, end)] in its order."""
    out = []
    for i, n in shifts or ():
        at = 0
        for s, e in sorted(exons):
            for k in range(n):  # a frameshift's bases, each where the exons put it (rarely across two exons)
                if at <= i + k < at + e - s:
                    p = s + i + k - at
                    if out and out[-1][2] == p:
                        out[-1] = ("frameshift", out[-1][1], p + 1)
                    else:
                        out.append(("frameshift", p, p + 1))
            at += e - s
    return out


def annotated_transcripts(chosen, annotation):
    """The annotation's transcripts sharing coding bases with the calls' spans (annotation_mod.read_cds), chosen:
    {locus: alignment} or the alignments (since 2026-11-09: every region's, read before the copy is chosen);
    annotation: (its GFF, NCBI's assembly report or None, its source)."""
    from . import annotation as annotation_mod  # noqa: PLC0415
    gff, report = (tuple(annotation) + (None,))[:2]
    spans = collections.defaultdict(list)
    for a in (chosen.values() if isinstance(chosen, dict) else chosen):
        spans[a["contig"]].append((a["start"], a["end"]))
    return annotation_mod.read_cds(gff, spans, annotation_mod.aliases(report, gff))


def annotated(chosen, contigs, annotation, odb, hmmsearch_bin, threads, work, hmm_db, table, transcripts=None):
    """Step 6: the genome's own annotated gene model (annotation: (its GFF, NCBI's assembly report or None, its
    source)) in place of a call's, where the GFF holds a transcript on the call's contig and strand sharing coding
    bases with it (the most: annotation_mod.best_transcript) whose translation the locus' own HMM confirms (its best
    HMM, at the cutoff) at ANNOTATION_SHARE of the call's HMM score or more. chosen: {locus: alignment} -> the same, an
    annotated model with model=the source (annotation.SOURCES'), the transcript, and miniprot's model kept as
    miniprot=dict(start, end, exons) (annotation.py's benchmark compares that). The annotation's exons are its CDS: its 5' piece's phase left out (a partial gene).
    transcripts: annotated_transcripts' (read here where not given)."""
    from . import annotation as annotation_mod  # noqa: PLC0415
    from .gencode import translate  # noqa: PLC0415 (until 2026-11-08 through benchmarks' alias: a worker loaded it)
    source = (tuple(annotation) + ("ncbi",) * 3)[2]
    if transcripts is None:
        transcripts = annotated_transcripts(chosen, annotation)
    models, proteins = {}, {}
    for locus, a in chosen.items():
        if a.get("pieces"):  # a joined copy (join_split, since 2026-11-14): no one contig's model is it
            continue
        name = annotation_mod.best_transcript(a, transcripts)
        if not name:
            continue
        t = transcripts[name]
        exons = [list(x) for x in t["cds"]]
        five = exons[0] if t["strand"] == "+" else exons[-1]
        phase = t.get("phase", {}).get(tuple(five), 0)
        if phase:
            five[0 if t["strand"] == "+" else 1] += phase if t["strand"] == "+" else -phase
        exons = [tuple(x) for x in exons if x[0] <= x[1]]
        seq = contigs[a["contig"]]
        cds = "".join(seq[x - 1:y] for x, y in exons).upper()
        cds = copies_mod.revcomp(cds) if t["strand"] == "-" else cds
        models[locus] = dict(exons=exons, start=exons[0][0], end=exons[-1][1], transcript=name)
        proteins[locus] = translate(cds, table).rstrip("*")
    scores = hmmsearch(proteins, hmm_db, hmmsearch_bin, threads, work)
    out = dict(chosen)
    for locus, m in models.items():
        got = odb.by_locus(scores.get(locus, {}))
        if not got or max(got, key=lambda h: got[h][0]) != locus:
            continue
        a, p = chosen[locus], proteins[locus]
        s, cov = got[locus][0], relative(odb, a.get("query"), got[locus][1])  # as miniprot's (confirm)
        # since 2026-11-09: not a model of a stop inside where miniprot's has none, nor a fusion (its protein over
        # ANNOTATION_LONGER times miniprot's and the profile's: the HMM's score does not see a second gene).
        # Since 2026-11-10 (the audit's B8) nor a fragment where miniprot's is complete, as cleanest and recover take
        # a complete one for a complete one: the row is its model's (hmm_coverage), and read Single beside a
        # coverage under COMPLETE (Blastocystis hominis with NCBI's models: 1 of 72 taken, 0.817 -> 0.787)
        clean = "*" not in p
        if s >= odb.cutoff[locus] and s >= ANNOTATION_SHARE * a["hmm_score"] and (clean or not is_clean(a)) \
                and (cov >= COMPLETE or a["hmm_coverage"] < COMPLETE) \
                and len(p) <= ANNOTATION_LONGER * max(len((a.get("protein") or "").rstrip("*")), odb.length[locus]):
            out[locus] = dict(a, exons=m["exons"], start=m["start"], end=m["end"], shifts=[], hmm_score=s,
                              hmm_coverage=cov, protein=p, model=source, transcript=m["transcript"],
                              cds_check="clean" if clean else "stops",
                              miniprot=dict(start=a["start"], end=a["end"], exons=a["exons"]))
    return out


def call(genome_path, queries, odb, miniprot="miniprot", hmmsearch_bin="hmmsearch", threads=1, tmp=None,
         hmm_db=None, table=1, rescue_missing=True, translate="esl-translate", annotation=None, index_dir=None,
         bases=None):
    """The BUSCO genes of a genome (table: its NCBI genetic code) -> dict(loci {locus: dict(status, copy, spliced,
    features [(kind, start, end)],
    contig, start, end, strand, identity, coverage, score, hmm_score, hmm_coverage, cutoff, copies, query, protein,
    rescued, model (miniprot, the annotation's source: ncbi, ensembl, toga2, or joined: join_split's, since 2026-11-14),
    miniprot (its model: start, end, exons),
    others (the coding sequences of the locus' other complete copies, since 2026-11-07: dup_identity), cds_check
    (cds_state's, `recovered`; since 2026-11-09), alternates (the ALTERNATES best other complete copies as copy_record
    makes them; since 2026-11-09))}, failed (why the genome could not be called, or None), windows {name: sequence} of
    the copies' flanks).
    rescue_missing: the rescue pass (step 5) of the loci left Missing, in a genome of RESCUE_MAX_BASES or less;
    annotation: (the genome's GFF, NCBI's assembly report or None, its source) for step 6 (annotated()), or None;
    index_dir (since 2026-11-10): where the genome is called more than once (its hold-outs), a folder of the run's own
    for miniprot's index of the genome, made by the first call and read by the others (align; the genome's file, the
    table and miniprot the same in each); the caller deletes it. None: as before, the index made by every call.
    bases (since 2026-11-10, the audit's L5): the genome's bases where the caller knows them (NCBI's total length),
    for the rescue's gate, the pieces and the intron bound of the rescue and the recovery. None: estimated from the
    file's size as until then (placement.genome_bases: 0.98 to 1.07 times the true length on the trial's genomes,
    less by a genome's share of N), while the first pass' -I always had the true length."""
    lengths = {q: len(p) for q, p in queries.items()}
    size = bases or placement.genome_bases(genome_path)
    with tempfile.TemporaryDirectory(dir=tmp) as work:
        hmm_db = hmm_db or odb.hmm_db(os.path.join(work, "loci.hmm"))
        # the genome's own alignment alone: the rescue's and the recovery's windows are small files of this call
        # with JOIN (since 2026-11-14) at the join's lower --outs: the first pass takes OUTS of them (best_of_each)
        alignments, failed = align(genome_path, queries, miniprot, threads, table, work, index_dir=index_dir,
                                   bases=bases, **(dict(outs=JOIN_OUTS, outn=JOIN_OUTN) if JOIN else {}))
        if failed:
            return dict(loci={}, failed=failed, windows={})
        wide, alignments = (alignments, best_of_each(alignments)) if JOIN else ((), alignments)
        confirmed = confirm(alignments, lengths, odb, hmm_db, hmmsearch_bin, threads, work)
        missing = [locus for locus in odb.loci if not confirmed.get(locus)]
        if rescue_missing and missing and size <= RESCUE_MAX_BASES and shutil.which(translate):
            confirmed.update(rescue(genome_path, missing, queries, odb, miniprot, hmmsearch_bin, threads, table,
                                    hmm_db, work, translate, bases))
        incomplete = {locus for locus in odb.loci
                      if not any(r["hmm_coverage"] >= COMPLETE for r in confirmed.get(locus, ()))}
        pieces = joinable([a for a in wide if a["locus"] in incomplete])  # a split copy's (join_split)
        reps = [r for rs in confirmed.values() for r in rs]
        transcripts = annotated_transcripts(reps, annotation) if annotation and annotation[0] and reps else None
        # the genome's bases read once: every confirmed alignment's span (since 2026-11-09: their coding sequences
        # checked before a copy is chosen, a recovery's windows), the annotated models', WINDOW each side (since
        # 2026-11-08 these alone: every contig with a call was held whole, a chromosome-level genome whole)
        need = collections.defaultdict(list)
        for r in reps:  # RECOVER_FLANK more: a recovered model lies that far around its copy, its flanks WINDOW
            for a in [r, *r.get("alts", ())]:
                need[a["contig"]].append((a["start"] - WINDOW - RECOVER_FLANK, a["end"] + WINDOW + RECOVER_FLANK))
        for t in (transcripts or {}).values():
            need[t["contig"]].append((t["cds"][0][0] - WINDOW, max(b for _a, b in t["cds"]) + WINDOW))
        for a in pieces:  # WINDOW each side: the piece may be a joined copy's anchor
            need[a["contig"]].append((a["start"] - WINDOW, a["end"] + WINDOW))
        contigs = placement.read_spans(genome_path, need)
        for locus, rs in confirmed.items():  # each region's clean alignment first (cleanest)
            confirmed[locus] = [cleanest(r, contigs, table) for r in rs]
        if pieces:  # a locus without a complete region: its copy split across contigs joined (step 2b)
            sizes = {c: len(contigs[c]) for c in {a["contig"] for a in pieces}}
            for locus, a in join_split(pieces, lengths, confirmed, sizes, odb, hmm_db, hmmsearch_bin, threads,
                                       work).items():
                confirmed[locus] = [*confirmed.get(locus, ()), checked(a, contigs, table)]
        chosen, statuses = choose(confirmed, odb.loci)
        # a joined copy is not aligned again (its pieces' places are several contigs) nor swapped for an annotated model
        unclean = {locus: a for locus, a in chosen.items() if not is_clean(a) and not a.get("pieces")}
        if unclean:  # aligned again on their place (recover); one that stays unclean ships flagged
            chosen.update(recover(unclean, contigs, queries, odb, miniprot, hmmsearch_bin, threads, table, hmm_db,
                                  work, intron_bound(size)))
        if transcripts is not None:
            chosen = annotated(chosen, contigs, annotation, odb, hmmsearch_bin, threads, work, hmm_db, table,
                               transcripts)
    loci, windows = {}, {}
    for locus in odb.loci:
        if locus not in chosen:
            loci[locus] = dict(status="Missing")
            continue
        best = chosen[locus]
        status, others = statuses[locus]
        # since 2026-11-10 (the audit's B8): the status is the shipped model's. A Fragmented locus (no complete region
        # when the copy was chosen) whose copy is complete since, by the annotation's model or a recovered one, is
        # Single; until then the row read Fragmented beside its model's hmm_coverage (B. hominis with NCBI's models:
        # 1 of 72 taken, a fragment of 107 residues at 0.27 of the profile, the annotated gene 389 at 0.95)
        if status == "Fragmented" and best["hmm_coverage"] >= COMPLETE:
            status = "Single"
        seq = contigs[best["contig"]]
        loci[locus] = dict(copy_record(best, contigs, odb.cutoff[locus], table), status=status,
                           copies=len(others) + (status != "Fragmented"),
                           others=[coding_of(o, contigs) for o in others],
                           # the best other complete copies whole (since 2026-11-09): the package's choice by lineage
                           alternates=[copy_record(o, contigs, odb.cutoff[locus], table) for o in others[:ALTERNATES]])
        w1, w2 = max(1, best["start"] - WINDOW), min(len(seq), best["end"] + WINDOW)
        windows[f"{locus}|{best['contig']}|{w1}-{w2}"] = seq[w1 - 1:w2].upper()
    return dict(loci=loci, failed=None, windows=windows)


def piece_record(seq, a):
    """An alignment's copy on its contig (seq) -> (the copy whole, its coding sequence (frameshifts out), its features:
    exons, introns, frameshifts, soft-masked and low-complexity runs)."""
    fitted = copies_mod.whole(seq, a["start"], a["end"], a["strand"], a["exons"])
    raw = seq[a["start"] - 1:a["end"]]
    feats = list(fitted["features"])
    feats += frameshift_features([(s, e) for k, s, e in feats if k == "exon"], a.get("shifts"))
    feats += [("soft_masked", x, y) for x, y in on_copy(soft_runs(raw), a["start"], a["end"], a["strand"])]
    feats += [("low_complexity", x, y) for x, y in dust(fitted["copy"])]
    return fitted["copy"], in_frame(fitted["spliced"], a.get("shifts")), feats


def copy_record(best, contigs, cutoff, table=1):
    """A chosen alignment's copy (call's loci values but status, copies, others, alternates): the copy whole and its
    coding sequence, its features (exons, introns, frameshifts, soft-masked and low-complexity runs), its place and
    scores, its cds_check (checked). A joined copy (join_split, since 2026-11-14): its pieces' copies in the protein's
    order, JOIN_GAP N between two (a `join` feature), its place and contig its anchor's."""
    seq = contigs[best["contig"]]
    copy, spliced, feats = "", "", []
    for i, p in enumerate(best.get("pieces") or [best]):
        if i:
            feats.append(("join", len(copy), len(copy) + JOIN_GAP))
            copy += "N" * JOIN_GAP
        piece, coding, mine = piece_record(contigs[p["contig"]], p)
        feats += [(k, a + len(copy), b + len(copy)) for k, a, b in mine]
        copy, spliced = copy + piece, spliced + coding
    return dict(copy=copy, spliced=spliced,
                features=sorted(feats, key=lambda f: (f[1], f[0])), contig=best["contig"], contig_length=len(seq),
                start=best["start"], end=best["end"], strand=best["strand"], identity=best["identity"],
                coverage=best["coverage"], score=best["score"], hmm_score=best["hmm_score"],
                hmm_coverage=best["hmm_coverage"], cutoff=cutoff, query=best["query"].split("~", 1)[1],
                protein=best["protein"], exons=best["exons"], rescued=bool(best.get("rescued")),
                model=best.get("model", "miniprot"), transcript=best.get("transcript", "-"),
                cds_check=checked(best, contigs, table)["cds_check"],
                miniprot=best.get("miniprot") or dict(start=best["start"], end=best["end"], exons=best["exons"]))


DUP_MIN_ID = 0.5  # a duplicated copy's other copies compared down to this identity (below it: "<50")


def dup_identity(loci, vsearch, threads=1, tmp=None):
    """How alike a Duplicated locus' copies are (since 2026-11-07): the identity (vsearch, --iddef 2, %) of the nearest
    other complete copy's coding sequence to the chosen copy's -> {locus: "99.8", or "<50" where none is DUP_MIN_ID
    identical}; {} without vsearch. Uncollapsed haplotypes of a diploid's assembly are 99% and more alike, a whole
    genome duplication's copies less (package.duplication_of)."""
    dups = {locus: r for locus, r in loci.items() if r.get("others")}
    if not dups or not vsearch:
        return {}
    with tempfile.TemporaryDirectory(dir=tmp) as work:
        query, db, out = (os.path.join(work, n) for n in ("others.fna", "chosen.fna", "hits.tsv"))
        with open(query, "w") as fq, open(db, "w") as fd:
            for locus, r in dups.items():
                fd.write(f">{locus}\n{r['spliced']}\n")
                fq.writelines(f">{locus}|{i}\n{s}\n" for i, s in enumerate(r["others"]) if s)
        run = subprocess.run([vsearch, "--usearch_global", query, "--db", db, "--id", str(DUP_MIN_ID), "--iddef", "2",
                              "--maxaccepts", "0", "--maxrejects", "0", "--userout", out,
                              "--userfields", "query+target+id", "--threads", str(max(1, threads)), "--quiet"],
                             capture_output=True, text=True, check=False)
        if run.returncode != 0 or not os.path.isfile(out):
            return {}  # not measured (not "unlike")
        best = {}
        with open(out) as fh:
            for line in fh:
                q, t, ident = line.rstrip("\n").split("\t")[:3]
                if q.split("|")[0] == t:
                    best[t] = max(best.get(t, 0.0), float(ident))
    return {locus: f"{best[locus]:.1f}" if locus in best else f"<{DUP_MIN_ID * 100:.0f}" for locus in dups}
