"""A small world for Eukore's tests (since 2026-11-05: NCBI's genomes, no EukDetect): NCBI's taxonomy of a few fungi,
an unknown phylum, a nematode and human; NCBI's assembly tables; a stand-in BUSCO dataset (odb.py's layout) of three
loci; a genome holding two genes; stand-in miniprot, hmmsearch, vsearch and DIAMOND scripts (Python, as the tools
write)."""

import contextlib
import gzip
import io
import math
import multiprocessing
import os
import random
import stat
import tarfile
import threading

# NCBI's taxonomy: (taxid, parent, rank, name)
NODES = [
    (1, 1, "no rank", "root"),
    (2759, 1, "superkingdom", "Eukaryota"),
    (4751, 2759, "kingdom", "Fungi"),
    (4890, 4751, "phylum", "Ascomycota"),
    (4891, 4890, "class", "Saccharomycetes"),
    (4892, 4891, "order", "Saccharomycetales"),
    (4893, 4892, "family", "Saccharomycetaceae"),
    (4930, 4893, "genus", "Saccharomyces"),
    (4932, 4930, "species", "Saccharomyces cerevisiae"),
    (559292, 4932, "strain", "Saccharomyces cerevisiae S288C"),
    (27291, 4930, "species", "Saccharomyces paradoxus"),
    (1080349, 4930, "species", "Saccharomyces cerevisiae x Saccharomyces paradoxus"),  # NCBI's hybrid: no species
    (4910, 4893, "genus", "Kluyveromyces"),
    (28985, 4910, "species", "Kluyveromyces lactis"),
    (1535326, 4892, "family", "Debaryomycetaceae"),
    (5475, 1535326, "genus", "Candida"),
    (5476, 5475, "species", "Candida albicans"),
    (5204, 4751, "phylum", "Basidiomycota"),
    (155616, 5204, "class", "Tremellomycetes"),
    (5234, 155616, "order", "Tremellales"),
    (1884633, 5234, "family", "Cryptococcaceae"),
    (5206, 1884633, "genus", "Cryptococcus"),
    (40410, 5206, "species", "Cryptococcus deneoformans"),
    (950, 2759, "phylum", "Mysteriozoa"),
    (951, 950, "genus", "Mysterium"),
    (952, 951, "species", "Mysterium obscurum"),
    (953, 951, "species", "uncultured Mysterium"),
    (33208, 2759, "kingdom", "Metazoa"),
    (6231, 33208, "phylum", "Nematoda"),
    (6251, 6231, "genus", "Ascaris"),
    (6253, 6251, "species", "Ascaris lumbricoides"),
    (7711, 33208, "phylum", "Chordata"),
    (9605, 7711, "genus", "Homo"),
    (9606, 9605, "species", "Homo sapiens"),
]
SYNONYMS = [(28985, "Candida sphaerica", "anamorph")]


CODES = {28985: 6}  # a stand-in: Kluyveromyces lactis given the ciliates' code, to test that it is read
MITO_CODES = {9606: 2, 9605: 2, 4932: 3, 28985: 3}  # vertebrate and yeast mitochondria; else 1


def taxdump(path):
    with tarfile.open(path, "w:gz") as tar:
        # nodes.dmp as NCBI writes it (13 fields): taxid, parent, rank, EMBL code, division, inherited, genetic code (a
        # ciliate's 6, else 1), inherited, mitochondrial code, inherited, GenBank hidden, hidden subtree, comments
        for name, lines in (("nodes.dmp", [f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\t0\t|\t1\t|\t{CODES.get(t, 1)}\t|\t1\t|\t"
                                           f"{MITO_CODES.get(t, 1)}\t|\t1\t|\t0\t|\t0\t|\t\t|\n"
                                           for t, p, r, _ in NODES]),
                            ("names.dmp", [f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in NODES]
                             + [f"{t}\t|\t{n}\t|\t\t|\t{c}\t|\n" for t, n, c in SYNONYMS])):
            data = "".join(lines).encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return path


ASSEMBLY_COLUMNS = ("assembly_accession", "refseq_category", "taxid", "species_taxid", "organism_name",
                    "infraspecific_name", "isolate", "version_status", "assembly_level", "seq_rel_date", "asm_name",
                    "gbrs_paired_asm", "ftp_path", "excluded_from_refseq", "genome_size", "contig_count",
                    "relation_to_type_material")


def assembly(acc, taxid, species, organism, level="Scaffold", contigs=50, size=12_000_000, category="na",
             paired="na", flags="na", date="2020/01/01", status="latest", type_material="na"):
    return dict(assembly_accession=acc, refseq_category=category, taxid=taxid, species_taxid=species,
                organism_name=organism, infraspecific_name="", isolate="", version_status=status,
                assembly_level=level, seq_rel_date=date, asm_name=acc.replace(".", "_"), gbrs_paired_asm=paired,
                ftp_path=f"https://ftp.example/{acc}", excluded_from_refseq=flags, genome_size=size,
                contig_count=contigs, relation_to_type_material=type_material)


GENBANK = [
    assembly("GCA_000146045.2", 559292, 4932, "Saccharomyces cerevisiae S288C", "Complete Genome", 17,
             category="reference genome", paired="GCF_000146045.2", type_material="assembly from type material"),
    assembly("GCA_000000003.1", 4932, 4932, "Saccharomyces cerevisiae", "Contig", 300),
    assembly("GCA_000000011.1", 27291, 27291, "Saccharomyces paradoxus", "Contig", 900, flags="contaminated"),
    assembly("GCA_000000012.1", 27291, 27291, "Saccharomyces paradoxus", "Scaffold", 400,
             flags="derived from metagenome"),
    assembly("GCA_000000013.1", 27291, 27291, "Saccharomyces paradoxus", "Contig", 2000),
    assembly("GCA_000002515.1", 28985, 28985, "Kluyveromyces lactis", "Chromosome", 6),
    assembly("GCA_000002516.1", 28985, 28985, "Kluyveromyces lactis", "Chromosome", 6, date="2024/05/01"),
    assembly("GCA_000182965.3", 5476, 5476, "Candida albicans SC5314", "Chromosome", 8),
    assembly("GCA_000000952.1", 952, 952, "Mysterium obscurum", "Contig", 5000, size=200_000_000),
    assembly("GCA_000000953.1", 953, 953, "uncultured Mysterium", "Contig", 100),  # a placeholder: no species
    assembly("GCA_000000954.1", 1080349, 1080349, "Saccharomyces cerevisiae x Saccharomyces paradoxus", "Contig", 100),
    assembly("GCA_000000560.1", 4932, 4932, "Saccharomyces cerevisiae", "Complete Genome", 1, size=560),
]
REFSEQ = [assembly("GCF_000146045.2", 559292, 4932, "Saccharomyces cerevisiae S288C", "Complete Genome", 17,
                   category="reference genome", paired="GCA_000146045.2")]


def assembly_table(path, rows):
    with open(path, "w") as fh:
        fh.write("##  See ftp://ftp.ncbi.nlm.nih.gov/genomes/README_assembly_summary.txt\n")
        fh.write("#" + "\t".join(ASSEMBLY_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in ASSEMBLY_COLUMNS) + "\n")
    return path


# The stand-in BUSCO dataset: three loci, each a protein a test genome's gene encodes; species 4932 and 6253 hold them
LOCI = ["1at2759", "2at2759", "3at2759"]
CODE = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAA",
        "L": "CTG", "M": "ATG", "N": "AAT", "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT",
        "W": "TGG", "Y": "TAT"}


def protein(seed, n=120):
    rng = random.Random(seed)
    return "M" + "".join(rng.choice("ACDEFGHIKLNPQRSTVWY") for _ in range(n - 1))


PROTEINS = {locus: protein(i + 1) for i, locus in enumerate(LOCI)}
# the queries genome()'s alignments are of (odb.Odb.queries' names: <locus>~<record>)
QUERIES = {f"{locus}~{locus}_{taxid}_0:00000{taxid % 7}": p for locus, p in PROTEINS.items() for taxid in (4932, 6253)}


def odb_world(folder):
    """The dataset folder (odb.py's layout) -> its path."""
    root = os.path.join(folder, "eukaryota_odb12")
    os.makedirs(os.path.join(root, "hmms"))
    with open(os.path.join(root, "scores_cutoff"), "w") as fh:
        fh.writelines(f"{locus}\t50.0\n" for locus in LOCI)
    for locus in LOCI:
        with open(os.path.join(root, "hmms", f"{locus}.hmm"), "w") as fh:
            fh.write(f"HMMER3/f [3.4]\nNAME  {locus.split('at')[0]}\nLENG  120\nHMM          A        C\n//\n")
    with gzip.open(os.path.join(root, "refseq_db.faa.gz"), "wt") as fh:
        for locus, p in PROTEINS.items():
            for taxid in (4932, 6253, 9606):
                fh.write(f">{locus}_{taxid}_0:00000{taxid % 7}\n{p}\n")
    with open(os.path.join(root, "ancestral_variants"), "w") as fh:
        fh.writelines(f">{locus}_0\n{p}\n" for locus, p in PROTEINS.items())
    return root


def cds_of(p):
    return "".join(CODE[a] for a in p) + "TAA"


def genome(seed=5):
    """A contig 'c1' with locus 1's gene on + (two exons, an intron of 300 with a soft-masked run and a poly-A), locus
    2's gene on - (one exon), and locus 1 again (a second copy) further on; and the GFF miniprot writes for it.
    -> (contig sequence, GFF text, {locus: (start, end)} 1-based)."""
    rng = random.Random(seed)

    def bases(n):
        return "".join(rng.choice("ACGT") for _ in range(n))
    c1, c2 = cds_of(PROTEINS["1at2759"]), cds_of(PROTEINS["2at2759"])
    intron = "GT" + bases(60) + "a" * 80 + "A" * 70 + bases(86) + "AG"  # 300: a soft-masked run, a low-complexity run
    seq = bases(1000)
    g1 = (len(seq) + 1, len(seq) + len(c1) + len(intron))
    seq += c1[:180] + intron + c1[180:]
    seq += bases(2000)
    rc = c2.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    g2 = (len(seq) + 1, len(seq) + len(rc))
    seq += rc + bases(3000)
    g3 = (len(seq) + 1, len(seq) + len(c1))
    seq += c1 + bases(1000)
    lines = ["##gff-version 3"]
    n = 0
    for locus, (a, b), strand, exons in (
            ("1at2759", g1, "+", [(g1[0], g1[0] + 179), (g1[0] + 180 + len(intron), g1[1])]),
            ("2at2759", g2, "-", [g2]),
            ("1at2759", g3, "+", [g3])):
        for taxid in (4932, 6253):
            n += 1
            q = f"{locus}~{locus}_{taxid}_0:00000{taxid % 7}"
            score = 900 if taxid == 4932 else 700
            lines.append(f"##PAF\t{q}\t120")
            lines.append(f"##STA\t{PROTEINS[locus]}")  # miniprot's order: PAF, STA, then the alignment
            lines.append(f"c1\tminiprot\tmRNA\t{a}\t{b}\t{score}\t{strand}\t.\tID=MP{n};Rank=1;Identity=0.9500;"
                         f"Positive=0.97;Target={q} 1 120")
            # miniprot's stop codon (GENCODE's rule): in the mRNA, a stop_codon line, not in the CDS
            stop = (b - 2, b) if strand == "+" else (a, a + 2)
            for x, y in exons:
                x, y = (x, y - 3) if strand == "+" and y == b else (x + 3, y) if strand == "-" and x == a else (x, y)
                lines.append(f"c1\tminiprot\tCDS\t{x}\t{y}\t{score}\t{strand}\t0\tParent=MP{n};Rank=1;"
                             f"Identity=0.95;Target={q} 1 120")
            lines.append(f"c1\tminiprot\tstop_codon\t{stop[0]}\t{stop[1]}\t{score}\t{strand}\t0\tParent=MP{n};Rank=1")
    return seq, "\n".join(lines) + "\n", {"1at2759": g1, "2at2759": g2, "1at2759b": g3}


def tool(folder, name, text):
    path = os.path.join(folder, name)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)
    os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC)
    return path


MINIPROT = '''#!/usr/bin/env python3
"""miniprot's stand-in: the GFF's alignments (##PAF, ##STA, mRNA and CDS lines) of the queries in its protein file
(its last argument), as miniprot aligns only the proteins it is given. With -M0 (loci.py's rescue pass, sensitive
seeding) it searches instead: each query whose coding sequence (fixtures.CODE's codons) lies in a target record on
its forward strand, as one exon."""
import sys
args = sys.argv[1:]
if "-d" in args:  # the index of a genome called more than once (loci.write_index): any file
    open(args[args.index("-d") + 1], "w").write("index\\n")
    sys.exit(0)
queries, name = {}, None
for line in open(args[-1]):
    if line.startswith(">"):
        name = line[1:].split()[0]
        queries[name] = ""
    else:
        queries[name] += line.strip()
if "-M0" in args:
    CODE = %r
    target, rec = {}, None
    for line in open(args[-2]):
        if line.startswith(">"):
            rec = line[1:].split()[0]
            target[rec] = ""
        else:
            target[rec] += line.strip().upper()
    print("##gff-version 3")
    n = 0
    for q, p in queries.items():
        cds = "".join(CODE[a] for a in p)
        for rec, seq in target.items():
            i = seq.find(cds)
            if i < 0:
                continue
            n += 1
            a, b = i + 1, i + len(cds)
            stop = seq[b:b + 3] in ("TAA", "TAG", "TGA")  # in the mRNA, its own line (GENCODE's rule)
            print(f"##PAF\\t{q}\\t{len(p)}")
            print(f"##STA\\t{p}")
            print(f"{rec}\\tminiprot\\tmRNA\\t{a}\\t{b + 3 * stop}\\t900\\t+\\t.\\tID=R{n};Rank=1;Identity=1.0000;"
                  f"Target={q} 1 {len(p)}")
            print(f"{rec}\\tminiprot\\tCDS\\t{a}\\t{b}\\t900\\t+\\t0\\tParent=R{n};Rank=1;Identity=1.0;Target={q} 1 {len(p)}")
            if stop:
                print(f"{rec}\\tminiprot\\tstop_codon\\t{b + 1}\\t{b + 3}\\t900\\t+\\t0\\tParent=R{n};Rank=1")
    sys.exit(0)
keep = True
for line in open(%r):
    if line.startswith("##PAF"):
        keep = line.split("\\t")[1] in queries
    if keep or line.startswith("##gff"):
        sys.stdout.write(line)
'''


def miniprot(folder, gff):
    """A miniprot that prints the GFF's alignments of the queries it is given (and searches with -M0)."""
    path = os.path.join(folder, "mp.gff")
    with open(path, "w") as fh:
        fh.write(gff)
    return tool(folder, "miniprot", MINIPROT % (CODE, path))


ESL_TRANSLATE = '''#!/usr/bin/env python3
"""esl-translate's stand-in: a FASTA's six-frame ORFs (between stops, -l residues or more; the standard code), as it
writes them: >orfN source=<record> coords=<a>..<b> (b < a on the reverse strand) length=.. frame=.. desc=."""
import gzip
import sys
args = sys.argv[1:]
least = int(args[args.index("-l") + 1]) if "-l" in args else 20
CODE = %r
STOP = {"TAA", "TAG", "TGA"}
AA = {c: a for a, c in CODE.items()}
seqs, rec = {}, None
for line in (gzip.open(args[-1], "rt") if args[-1].endswith(".gz") else open(args[-1])):
    if line.startswith(">"):
        rec = line[1:].split()[0]
        seqs[rec] = ""
    else:
        seqs[rec] += line.strip().upper()
n = 0
for rec, seq in seqs.items():
    rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    for strand, s in (("+", seq), ("-", rc)):
        for frame in range(3):
            codons = [s[i:i + 3] for i in range(frame, len(s) - 2, 3)]
            prot, first = "", 0  # first: the ORF's first codon
            for k, c in enumerate(codons + ["TAA"]):  # a stop past the end ends the last ORF
                if c not in STOP:
                    prot += AA.get(c, "X")
                    continue
                if len(prot) >= least:
                    a, b = frame + 3 * first + 1, frame + 3 * k  # its first and last base
                    if strand == "-":
                        a, b = len(s) - a + 1, len(s) - b + 1
                    n += 1
                    print(f">orf{n} source={rec} coords={a}..{b} length={len(prot)} frame=1 desc=")
                    print(prot)
                prot, first = "", k + 1
'''


def esl_translate(folder):
    return tool(folder, "esl-translate", ESL_TRANSLATE % CODE)


HMMSEARCH = '''#!/usr/bin/env python3
"""hmmsearch's stand-in: a protein that is a locus' (fixtures.PROTEINS), or its first 30 residues or more, scores 300
against it (E-value 1e-50), 20 against the others (10); its domain covers the profile in proportion to its share of the
locus' protein. A longer protein holding a locus' whole (a six-frame ORF) scores 300, its envelope on that stretch."""
import sys
args = sys.argv[1:]
dom = args[args.index("--domtblout") + 1]
faa = args[-1]
proteins = {}
name = None
for line in open(faa):
    if line.startswith(">"):
        name = line[1:].split()[0]
        proteins[name] = ""
    else:
        proteins[name] += line.strip()
if any(len(s) > 100000 for s in proteins.values()):  # as hmmsearch 3.4 aborts
    sys.exit("Target sequence length > 100K, over comparison pipeline limit.")
LOCI = %r
with open(dom, "w") as out:
    out.write("# target\\n")
    for name, seq in proteins.items():
        for locus, p in LOCI.items():
            score = 300.0 if len(seq) >= 30 and p.startswith(seq) else 20.0
            to = max(1, int(120 * min(len(seq), len(p)) / len(p)))
            a, b = 1, len(seq)
            if score < 300 and len(seq) > len(p) and p in seq:
                score, to, a = 300.0, 120, seq.index(p) + 1
                b = a + len(p) - 1
            e = "1e-50" if score == 300 else "10"
            f = [name, "-", str(len(seq)), locus.split("at")[0], "-", "120", e, str(score), "0", "1", "1",
                 e, e, str(score), "0", "1", str(to), str(a), str(b), str(a), str(b), "0.99", "-"]
            out.write(" ".join(f) + "\\n")
'''


def hmmsearch(folder):
    return tool(folder, "hmmsearch", HMMSEARCH % PROTEINS)


VSEARCH = '''#!/usr/bin/env python3
"""vsearch --usearch_global's stand-in: the identity of two sequences is their share of equal positions (100 - 2 per
difference for those of one length), written to --userout (query, target, id), self hits left out; a query's first
--maxaccepts hits alone, the most identical first (as vsearch's k-mer order puts a genome's identical copies)."""
import sys
args = sys.argv[1:]
q, db, out = (args[args.index(o) + 1] for o in ("--usearch_global", "--db", "--userout"))
accepts = int(args[args.index("--maxaccepts") + 1]) if "--maxaccepts" in args else 0
accepts = accepts or 1 << 30  # 0: no limit, as vsearch reads it


def read(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].strip()
            seqs[name] = ""
        else:
            seqs[name] += line.strip()
    return seqs


seqs, targets = read(q), read(db)
loud = "--quiet" not in args  # vsearch's progress lines on stderr (not a terminal: each percent a line)
if loud:
    print(f"Reading file {db} 100%\\nCreating k-mer index 100%", file=sys.stderr, flush=True)
with open(out, "w") as fh:
    if loud:
        print("Searching 0%", file=sys.stderr, flush=True)
    for a, s in seqs.items():
        found = []
        for b, t in targets.items():
            if a == b:
                continue
            n = max(len(s), len(t))
            same = sum(x == y for x, y in zip(s, t))
            ident = 100.0 * same / n
            if ident >= 70:
                found.append((-ident, b))
        for ident, b in sorted(found)[:accepts]:
            fh.write(f"{a}\\t{b}\\t{-ident:.1f}\\n")
'''


def vsearch(folder):
    return tool(folder, "vsearch", VSEARCH)


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh]


HMMALIGN = '''#!/usr/bin/env python3
"""hmmalign --outformat Pfam -o out hmm faa's stand-in: every residue on the match state of its own position (the
profile as long as the longest protein), the rows padded with deletions, an RF line of x."""
import sys
args = sys.argv[1:]
out, faa = args[args.index("-o") + 1], args[-1]
proteins, name = {}, None
for line in open(faa):
    if line.startswith(">"):
        name = line[1:].split()[0]
        proteins[name] = ""
    else:
        proteins[name] += line.strip()
n = max(len(p) for p in proteins.values())
with open(out, "w") as fh:
    fh.write("# STOCKHOLM 1.0\\n")
    for name, p in proteins.items():
        fh.write(f"{name} {p.upper() + '-' * (n - len(p))}\\n")
    fh.write("#=GC RF " + "x" * n + "\\n//\\n")
'''


def hmmalign(folder):
    return tool(folder, "hmmalign", HMMALIGN)


DIAMOND = '''#!/usr/bin/env python3
"""diamond's stand-in (the marker screen's): makedb copies its protein FASTA to the database (-d's .dmnd); blastx reports
each protein of the database a query contig encodes on its + strand (cds_of's codons) whole, else its first half alone
(a partial hit), as --outfmt 6 qseqid sseqid pident length slen. Each call's command is logged in diamond.calls beside
it."""
import os
import shutil
import sys
CODE = %r
AA = {c: a for a, c in CODE.items()}
args = sys.argv[1:]
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "diamond.calls"), "a") as fh:
    fh.write(args[0] + "\\n")


def fasta(path):
    out, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        else:
            out[name].append(line.strip())
    return {n: "".join(p) for n, p in out.items()}


if args[0] == "makedb":
    shutil.copy(args[args.index("--in") + 1], args[args.index("-d") + 1] + ".dmnd")
    sys.exit(0)
db, query, out = (args[args.index(o) + 1] for o in ("-d", "-q", "-o"))
proteins = fasta(db)
with open(out, "w") as fh:
    for name, seq in fasta(query).items():
        frames = ["".join(AA.get(seq[i:i + 3], "X") for i in range(f, len(seq) - 2, 3)) for f in range(3)]
        for pname, p in proteins.items():
            for part in (p, p[:len(p) // 2]):
                if any(part in fr for fr in frames):
                    fh.write(f"{name}\\t{pname}\\t100.0\\t{len(part)}\\t{len(p)}\\n")
                    break
'''


def diamond(folder):
    """DIAMOND's stand-in in folder -> its path (its calls: diamond_calls)."""
    return tool(folder, "diamond", DIAMOND % (CODE,))


def diamond_calls(folder):
    """The stand-in's calls so far, by command: {'makedb': n, 'blastx': n}."""
    try:
        with open(os.path.join(folder, "diamond.calls")) as fh:
            words = fh.read().split()
    except FileNotFoundError:
        words = []
    return {c: words.count(c) for c in ("makedb", "blastx")}


def hmm_text(name, emissions):
    """An HMMER3 profile's text whose match states emit `emissions` ([{amino acid: p}], the rest shared out)."""
    amino = "ACDEFGHIKLMNPQRSTVWY"
    lines = [f"HMMER3/f [3.4]\nNAME  {name}\nLENG  {len(emissions)}\nALPH  amino\n",
             "HMM          " + "        ".join(amino) + "\n",
             "            m->m     m->i     m->d     i->m     i->i     d->m     d->d\n",
             "  COMPO   " + "  ".join(["2.99573"] * 20) + "\n", "          " + "  ".join(["2.99573"] * 20) + "\n",
             "          0.1 2.3 3.0 0.6 0.8 0.0 *\n"]
    for k, em in enumerate(emissions, 1):
        rest = (1 - sum(em.values())) / (20 - len(em)) if len(em) < 20 else 0
        probs = [em.get(a, rest) for a in amino]
        lines.append(f"     {k}   " + "  ".join(f"{-math.log(p):.5f}" for p in probs) + f"  {k} - - - -\n")
        lines.append("          " + "  ".join(["2.99573"] * 20) + "\n")
        lines.append("          0.1 2.3 3.0 0.6 0.8 0.0 *\n")
    return "".join(lines) + "//\n"


_FORKS = {"watch": 0, "seen": []}


def _before_fork():
    if _FORKS["watch"]:
        _FORKS["seen"].append(sorted(t.name for t in threading.enumerate() if t.name.startswith("bgzf")))


if hasattr(os, "register_at_fork"):
    os.register_at_fork(before=_before_fork)


def pools_fork():
    """Whether this process' pools fork their workers from it (util.process_pool, Python's default start method; since
    2026-11-11): fork on Linux until Python 3.14, where forks_watched sees each; forkserver since, whose workers fork
    from its server, never from this process, so that forks_watched sees none."""
    return multiprocessing.get_start_method() == "fork"


@contextlib.contextmanager
def forks_watched():
    """The compression threads (util's, named bgzf) alive at each fork of this process inside the block -> a list of
    their names' lists, one a fork (since 2026-11-10; none where the pools do not fork from it: pools_fork)."""
    seen = []
    _FORKS["watch"] += 1
    old, _FORKS["seen"] = _FORKS["seen"], seen
    try:
        yield seen
    finally:
        _FORKS["watch"] -= 1
        _FORKS["seen"] = old
