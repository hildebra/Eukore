# Building Eukore

How to install the build, run it (a trial, or all eukaryotes on a cluster), resume it, and read what it leaves.
The package it writes is described in [FORMAT.md](FORMAT.md), its methods in [methods.md](methods.md), its benchmarks in
[benchmarks.md](benchmarks.md).

## Install

Eukore runs on Linux (or WSL on Windows): its tools are bioconda's. It needs a conda-style package manager (micromamba,
mamba or conda), and nothing else from the system but `git`.

### 1. The code

```bash
git clone <this repository> Eukore      # or copy the folder: Eukore needs no build step
cd Eukore
```

Run everything from this folder (`eukore_build.py` finds its `eukore/` package and `data/` beside it).

### 2. The build environment

```bash
micromamba create -f envs/eukore.yaml
micromamba activate eukore
```

`envs/eukore.yaml` holds:
- Python 3.12 or later (the build stops at its start on a Python without `tarfile`'s extraction filter);
- miniprot and HMMER (hmmsearch, nhmmer, hmmalign; its easel tools' esl-translate for the rescue pass): the BUSCO calls,
  the introns' places and the genetic code check (hmmalign), and the
  organelle genes;
- barrnap and ITSx: the rRNA genes and the ITS borders;
- vsearch: the checks across species, the part screen, the duplicated copies' identity and the barcode gap;
- Infernal (cmalign): the 18S variable regions (since 0.2; without it, none);
- ISA-L's igzip: the downloads' gzip checks (else pigz, else Python's, ~3.5x slower);
- p7zip: EUKARYOME's archive;
- openpyxl: EUKARYOME's tables;
- ncbi-fcs-gx: optional, the FCS-GX screen;
- matplotlib: no longer the build's (since 2026-11-12 the figures are benchmarks/'s, in their own environment).

Check that the tools are found:

```bash
for t in miniprot hmmsearch hmmalign esl-translate nhmmer barrnap ITSx vsearch cmalign 7za curl igzip; do printf '%-10s %s\n' $t "$(command -v $t || echo MISSING)"; done
python3 eukore_build.py --help
```

The build stops before any work if miniprot or hmmsearch is missing, or if ITSx's profile database is incomplete (a
damaged ITSx_db gives silently wrong borders). Without barrnap it makes no rRNA records, and without ITSx it uses
barrnap's borders alone: it warns either way.

### 3. Optional: tiara

tiara classifies the 50 kb around each BUSCO copy (eukaryote, prokaryote, organelle: `busco/copies.tsv`'s
`window_class`). It needs a Python of 3.9 or older, so it gets its own environment:

```bash
micromamba create -f envs/tiara.yaml
```

The build is then given it with `--tiara $MAMBA_ROOT_PREFIX/envs/eukore-tiara/bin/tiara` (or finds `tiara` on the
PATH). Without it, `window_class` is `-`, and `--no_tiara` says so explicitly.

### 4. Optional: FCS-GX's database

NCBI's FCS-GX screens the windows around the copies for other organisms' sequence (`busco/copies.tsv`'s `fcs`). Its
database is ~470 GB and wants a node of ~512 GB of memory, best read from `/dev/shm`:

```bash
sync_files.py get --mft https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/database/latest/all.manifest --dir /data/gxdb
cp -r /data/gxdb /dev/shm/gxdb      # on the node that runs the package stage
```

Then give the package stage `--fcs_gx_db /dev/shm/gxdb/all`. NCBI's FCS-GX wiki describes the database and its
download. Without it, `fcs` is `-`. NCBI's own FCS-GX summaries of its assemblies, which rank the genomes, are fetched
either way.

### 5. Optional: protal's KSGP

`species.tsv` gives each species' KSGP lineage, and `taxonomy/links.tsv` (format 7) each rRNA record's KSGP and PR2
records with their labels. The fetch stage takes KSGP 4.0, the newest the KSGP site serves. To label species and link
records as a protal database does, give the build that KSGP release's tax file:
`--ksgp_tax /path/to/KSGP_v5.2/KSGP_v5.2_plus2.tax`. Since format 7 KSGP and PR2 give no records: the published 18S are
EUKARYOME's alone (its long reads and its SSU set, fetched), each audited by the build as KSGP audits its records
([FORMAT: rrna/](FORMAT.md#rrna)): the audit needs `nhmmer` (HMMER) and barrnap's models for the flanks, `minimap2`
for the chimeras' window screen (both in `envs/eukore.yaml`), vsearch for UCHIME, and NCBI's UniVec_Core (fetched).

### 6. Check the install

```bash
python3 -m unittest discover -s tests -t tests      # ~80 tests with stand-in tools, a few seconds
```

### What it takes

| | |
|---|---|
| sources (`WORK/sources`) | ~8.4 GB (since 2026-11-28 with GTDB r226's sketches and metadata, ~4 GB, `prokaryote_screen/`): NCBI's assembly tables, taxdump, FCS-GX and ANI reports; BUSCO's eukaryota_odb12; EUKARYOME 2.1; ROD v1.2; RefSeq's organelle genomes (~2.2 GB); PR2; KSGP (243 MB); since 0.2 Rfam's SSU model (1 MB), SILVA 138.2 SSU NR99 (201 MB), UNITE 10.0 (50 MB), Open Tree Taxonomy 3.7.3 (111 MB), ENA's list of TSA sets (2 MB) |
| genomes, fungi and protozoa | 8,772 species, ~135 GB gzipped (445 Gb of sequence) |
| genomes, all six groups | 29,114 species, ~6.5 TB gzipped (21.6 Tb); fetched and pruned as the build goes |
| transcriptomes (since 0.2) | ~5,000 species without a genome, 341 Gb of transcripts (ENA's TSA sets, 2026-11); `--no_tsa` skips them |
| the intraspecific panel (since 0.2) | up to 3 further assemblies of 40 species (2 of the vertebrates, rice and maize): ~110, pruned with the other genomes (`--keep_gb`) |
| protal's genome sketch (since 2026-11-19, `--protal`) | 5,000 entries for a genome of 4 Mb, growing with genome size to the power 0.25 (since 2026-11-20; 16,700 for 500 Mb, 26,200 for 3 Gb): for all eukaryotes (33,341 species) ~490 M entries, `metadata/protal_sketch.bin` ~5.9 GB (12 bytes an entry; a release download of its own); `protal sketch` reads every genome on disk at least twice, and again in each further round (since 2026-11-29, with protal 2.5.59 or later, `--memory_gb` sets each round's candidates by the memory the build leaves it: far fewer rounds; at 4 x a species' entries a round, the 2026-11-29 build's 27,749 genomes, 6.2 TB, took ~3 h a round and went past round 5) |
| memory | the package stage: ~2 GB for a trial's; for all eukaryotes several GB more (the copies' rows, coding sequences, proteins and introns; since 2026-11-08 the copies whole and their features are read again from `WORK/done` as they are written, not held), measure on a first run; per genome job, miniprot's index on that genome (~7 bytes a base, in pieces of 4 Gb at most: a few GB, ~22 GB for a mammal's), the rest of the run holding only the copies' stretches (since 2026-11-08; until then a chromosome-level genome whole), ~3 GB besides; the process stage begins each genome where its estimate fits in `--memory_gb` (since 0.2.1), so that a node of 200 GB runs ~6 mammals at once, ~20 threads each, and dozens of fungi (simulated on the 29,114 species' genome sizes with 80 cores: 384–512 GB keeps the cores busy, 256 GB takes 8–18% longer, 200 GB 13–28%, 128 GB 25–57%: two thirds of the bases are in the 7,088 genomes over 1 Gb, whose memory then sets how many run); cmalign up to 2 GB per thread for the 18S regions; since 2026-11-19 `protal sketch` (`--protal`) ~37 GB for all eukaryotes (4 candidates of 19 bytes an entry, ~490 M entries since 2026-11-20; ~20 GB before; since 2026-11-29, with protal 2.5.59 or later, what the build's own process leaves of `--memory_gb`, as protal's `--memory_gb`) and about 1 byte a base of the contig each thread reads; the fetch stage ~2 GB (the taxonomy) plus, per download of a TOGA2 `.2bit` genome, its longest chromosome (~250 MB for a mammal's; until 2026-11-08 ~6 times that: 12 downloads at once killed a build on a 10 GB node) |
| network | the fetch stage alone |

## Usage

### A first, trial build

A trial builds the package of a few clades on one machine, all stages in one run:

```bash
python3 eukore_build.py --build_dir work --out out --groups fungi --species 4930 -t 8
```

`--species` takes NCBI taxids (here *Saccharomyces*, 4930), comma-separated or a file of one per line. Only the species
inside those clades are built, and the manifest says so (`inputs.partial`): a trial package is not Eukore. The
2026-11-05 trial of seven clades (*Saccharomyces*, *Candida albicans*, *Blastocystis*, *Drosophila melanogaster*,
*C. elegans*, *Arabidopsis*, *Trichuris trichiura*; 42 genomes, 1 Gb) took on 6 threads:
- ~9 minutes for the genomes;
- ~21 minutes to annotate the published rRNA reads the first time (kept in `WORK/published` for later runs);
- ~7 minutes for the package stage after that.

### A full build, in three stages

On a cluster, the stage that needs the network runs where the network is, and the rest on compute nodes:

```bash
# a node with internet: the sources, then every species' genome
python3 eukore_build.py --build_dir WORK --out OUT --stage fetch --groups fungi,protozoa

# compute nodes, no network: each genome's BUSCOs and rRNA, then the organelle genes
python3 eukore_build.py --build_dir WORK --out OUT --stage process --groups fungi,protozoa -t 64 -j 16

# then the package: the checks across species, the published rRNA, the prune, the package, the release
python3 eukore_build.py --build_dir WORK --out OUT --stage package --groups fungi,protozoa -t 64 --keep_gb 1000 \
    [--fcs_gx_db /dev/shm/gxdb/all] [--tiara .../bin/tiara] [--ksgp_tax .../KSGP_v4.4_plus2.tax]

# only the release again (the website's data, the downloads) of a finished package
python3 eukore_build.py --build_dir WORK --out OUT --stage release --version 2026.11 -t 64

# a finished package of format 7 (no other: write a later one again) given format 8's files in place: protal's genome sketch, the copies' prokaryote
# screen, the species pairs (since 2026-11-28; eukore/amend.py). First, on a node with internet, GTDB's sketches and
# the package's genomes the prune deleted (the sketch reads them; ~5.5 TB for every eukaryote at --keep_gb 1000) ...
python3 eukore_build.py --build_dir WORK --out OUT --stage amend --version 2026.11 --amend_fetch --downloads 12
# ... then on a compute node (~37 GB for protal sketch); --keep_gb prunes the genomes again after, as the package stage
python3 eukore_build.py --build_dir WORK --out OUT --stage amend --version 2026.11 -t 92 --protal .../protal \
    --keep_gb 1000
# (tools/eukore.sh amend submits both, the second after the first)
```

Give every stage the same `--build_dir`, `--out`, `--genomes`, `--sources`, `--groups` and `--species`: each stage plans the same
genome set from them. `--build_dir` is the build's own state, kept for every rerun (the sources, each genome's
results, the caches); `--out` what it makes (the package, the release); `--local_tmp` a node's throwaway temporary
files. Until 2026-11-09 `--build_dir` was `--work` and `--local_tmp` `--scratch`: both old names are still taken, as
they were. The genomes go into `OUT/genomes` unless `--genomes DIR` puts them in a folder of their own (since
2026-11-09), e.g. a download area apart from the package; to move a build's genomes there, move the folder's files
(the genomes, their gene models, assembly reports and `.annotation_none` notes, `manifest.tsv`) with it.
`--stage all` (the default) runs the three in turn on one machine with internet. Stages that follow one another may
be given together (since 2026-11-10): `--stage process,package` is one run with one plan, the passes after the genomes
made once (`fetch,process` likewise).

The process stage may run on several nodes at once, e.g. a SLURM array: each run claims the genomes it takes, so the
runs share them out without a split. With `--genomes_only` (since 2026-11-09) each runs its genomes, then the passes
that take one done genome at a time under its claim (since 2026-11-10: the backfill, whose clade hold-outs are whole
miniprot calls, the assembly metadata, the packing of older done folders; since 2026-11-11 also the organelle genes of
the assemblies and the comparison with their gene models; until then the last run made them alone, on one node), and
stops; one run without it, after them all, makes what they left and the passes over all genomes (the intraspecific
panel, the gene models still to fetch), then the package. RefSeq's organelle release is parsed by one run at a time
(`WORK/organelle/.refseq_<key>.tsv.gz.lock`), the others wait for its file. No task list is written: the claims
are the queue, and a killed task's genomes and steps fall to the others. After the download, that is one chain of
two jobs, submitted together (since 2026-11-10):

```bash
B=(python3 eukore_build.py --build_dir WORK --out OUT --groups fungi,protozoa --version 2026.11)
# process.sh, 8 at once:  "${B[@]}" --stage process --genomes_only --local_tmp $TMP -t $SLURM_CPUS_PER_TASK
# final.sh, after them:   "${B[@]}" --stage process,package --local_tmp $TMP -t $SLURM_CPUS_PER_TASK --keep_gb 1000
jid=$(sbatch --parsable --array=1-8 process.sh)
sbatch --dependency=afterany:$jid final.sh
```

- `afterany`, not `afterok`: the final job starts once every process job has ended, however it ended. A task that ran
  into its time limit or lost a worker (the OOM killer) would leave an `afterok` job pending for good; the final run
  needs none of them to have ended well, since it runs the genomes they left itself. A genome whose claim is still
  live when it comes to it (a task killed less than 5 minutes ago, a process run still going) it waits for, then runs
  where that run left it, before the passes (since 2026-11-10: it went on without such a genome, and the package was
  written without it).
- A `process,package` run goes on to the package past genomes that are not fetched: it has no network to mend them,
  and a full build always has some assemblies NCBI no longer serves. It names them; `--stage fetch`, then the chain
  again, adds them. (`--stage process` alone still stops there with exit 0, `all` with 1.)
- Give `--version` on a cluster: its default is the month of the run's day, and a chain that crosses a month's end
  would otherwise write a second `Eukore_<version>`.
- `--local_tmp` serves the package stage too (since 2026-11-10): its tools' temporary files go to the node's disk.

`tools/eukore.sh` does this for a SLURM cluster: `bash tools/eukore.sh fetch` submits the download job,
`bash tools/eukore.sh build [N]` the chain (N process jobs, default 8, then the final job;
`AFTER=<job id>` makes the chain wait for the fetch job, and a failed fetch cancels it; `REVERSION=1` adds
`--reversion`). benchmarks/ runs on the finished package in the same environment as two steps (since 2026-11-17),
each a job on its own partition: `bash tools/eukore.sh bench_downloads` (`SBATCH_BENCH_DOWNLOADS`, default the fetch's;
`AFTER=<final job>` to wait for it) fetches the other references into the settings' `BENCH`, kept between builds;
`AFTER=<its job> bash tools/eukore.sh benchmark` (`SBATCH_BENCH`, default the process jobs') makes the comparisons,
the read benchmark and every figure into `BENCH_RESULTS` (default `OUT/Eukore_<version>_benchmarks`): the paper's,
the overview with the package's counts, and the website's Benchmarks page into `OUT/release/data`. Since 2026-11-19
`build` and `final` submit both jobs after the final job themselves where `BENCH` is set (`BENCH_AFTER_FINAL=0`: not;
without `BENCH` they say how to start them): the downloads once the final job ended well, the benchmark after them.
With `--protal` in `FINAL_OPTS` the final job submits `bash tools/eukore.sh sketch` itself (since 2026-12-09;
`SBATCH_SKETCH`, default `SBATCH_FINAL`'s; `SKETCH_APART=0`: the sketch made in the final job, after its other
steps): protal's sketch and its contig screen, a job of their own beside the final job's later steps (below, the
package stage's `--protal_job`).
Its settings (the folders, the partitions, the build's options) are a small bash file,
`tools/eukore.conf.example`, copied to `local/eukore.conf` or named by `$EUKORE_CONF`.

**The package stage's vsearch checks on several nodes** (since 2026-11-11). The checks across species search each
locus' copies (some 30,000 for a BUSCO) against each other: hours of one node's cores. Each locus' search is kept in
`WORK/qc/busco/` (and `WORK/qc/organelle/`), named by the locus and a digest of its sequences, so a package stage run
again with the same copies reads them rather than searching again. With `QC_TASKS` set in the settings (and
`SBATCH_QC` for their jobs), the final job writes the loci's inputs there, then submits `QC_TASKS` helper jobs
(`bash tools/eukore.sh qc`, an array). Every node, the final job's too, then claims one locus at a time, the largest
first; a killed node's locus is taken over. The final job waits for the others' last loci, then cancels the helpers
that are still pending. Since 2026-12-09 a search's size is its queries' bases times its database's (each sequence's
first 5,000, as searched): until then the count of its queries squared, which put a part of RPB1 (5 kb coding
sequences against the whole locus, 14 minutes on the final node) behind whole loci of short ones (the 2026-11-16
build began its RPB1 part 29 minutes into the search; in the 2026-11-17 build's the final node sat at 0 cores for 20
minutes while the helpers ended their last parts). The helpers take the heaviest first too: with the sizes right, the
parts last taken are the short ones. The time left that the search's progress says follows the same sizes.

**The pass after the searches a locus at a time** (since 2026-12-09). Once a search's parts are done, each locus' hits
are read and its copies' lengths and own-species verdicts made by a task of its own, `-t` of them at once in a pool of
processes (each sent the locus' names, lengths and the species' lineages, not the whole taxonomy), the results the
same. Until then the final job read every part's hits itself, one file after another (899 in the 2026-11-16 build),
held them all (38 GB more) and went through them on one core: some 20 minutes at 0.3 to 0.4 cores. Where isolate
twins are dropped (`dropped.twins`), the tasks run twice, the second time without their copies, as the checks were
made without them before. The choice by lineage reads the genomes whose copy it changes 16 at once (since
2026-12-09; one after another until then). The helpers' searches are exactly the final job's (the same inputs, the same vsearch
options), so the package is the same whether helpers ran or not.
Where a compute node cannot submit jobs, the final job says so and searches alone. You can still help it from the
login node, `bash tools/eukore.sh qc N`, once its log names the inputs. Outside SLURM, run
`python3 -m eukore.qc helper WORK/qc -t <threads>` on any node that sees the WORK.

**One helper array for the final job, a large locus in parts** (since 2026-11-15). The first search submits the
helper array, and every later search of the final job finds it pending or running (squeue) and leaves its parts to
it: until then each search (the BUSCOs', the six rRNA searches, the SSU models', cmalign's, the organelle genes', the
benchmarks') submitted an array of its own and waited in the queue again. A helper with nothing left waits
`QC_IDLE` seconds (default 1,800; `--idle` of `python3 -m eukore.qc helper`) for the next search; an array whose
helpers have all left is submitted again by the next search; at its end the final job writes `WORK/qc/helpers.stop`
and cancels the array. A command whose job squeue cannot tell (not SLURM's) is started for each search and stopped at
its end, as before. A locus of 5,000 copies or more is searched in parts (3 for each node searching, 5,000 queries
each at least) against all its copies, as the rRNA searches are: a query's hits do not depend on the other queries,
so the verdicts are the same, but no node holds a large locus alone (the 2026-11 build's final job waited 1 h 27 m
at 0 cores for one BUSCO locus a helper held, and 3 h 36 m for the benchmarks' one 18S resolution search). The
loci's kept searches are made again once, in parts. The benchmarks' searches share `WORK/qc/benchmarks/` without
removing each other's (until then each removed the one before, and a rerun searched every marker again); since
2026-12-09 their markers' searches are submitted together, as one check's, each kept under the name it had.

**The helpers at the search with the fewest parts left** (since 2026-11-17). A helper takes its next part from the
folder with the fewest parts left that no node holds, and looks at the folders again every 15 seconds. Until then it
went through one folder's whole listing before the next, the folders in their names' order: in the 2026-11-16 build
the eight helpers were at the SSU models' and then cmalign's 97 parts each (2 h 32 m) while the final job searched
the rRNA checks' three large searches alone (41 m, 45 m and 1 h 38 m; the same checks' later searches, with the
helpers, 5 minutes each). The final job's next step waits for a short search's end; a long one's is needed at the
stage's end alone. A helper in the middle of a long part (one of cmalign's: ten minutes) ends it first.

**The package stage's steps at once** (since 2026-11-15). Steps that need none of each other's results run at the
same time, each searching in folders of its own: the reference screen of MIDORI2 beside the copies' collection and
checks; then the introns and genetic codes, the rRNA records and the organelle genes (which wait only for the
records' species); within the rRNA records, their checks beside the 18S variable regions and amplicons (which need
the audited records alone), and within the checks the 99% typing, the own-species check, the part screen and the SSU
models. Since 2026-11-17 the part screen's four parts (the 18S, the junction, the 28S's two halves) are screened at
once too, their typing sharing the threads: until then one after another (3 h 31 m in the 2026-11-16 build, 72
minutes of them one genome's 99% types, typed for each part in turn).
A step that fails fails the stage once the others have ended, their searches kept for the next run. The
final node's memory holds the copies, the records and the organelle genes as before (they are all kept until the
package is written); what the steps' process pools add at once has not been measured on a full build.

**The published reads' annotation on several nodes** (since 2026-11-12). EUKARYOME's and ROD's reads (some
230,000) are annotated by barrnap and ITSx, which needs no genome. Every run on the WORK splits them into the same
batches of 250. The array's tasks, once their genomes and passes are done, annotate the batches no other task holds
(a claim each; a dead task's batch is taken over). The final job annotates what is left and waits for batches still
held elsewhere. Since 2026-12-23 a batch with a read whose line is missing, cut or of an older audit is done again (a
read of an older audit is audited alone, its regions kept). Until 2026-11-12 the final job annotated them all alone.
`bash tools/eukore.sh build N` on a WORK whose genomes are all done therefore spreads this step over N nodes;
`bash tools/eukore.sh final` alone runs it on one.

The 18S records' 99% types are made per species by a pool of processes, and pairs that cannot reach 99% are ruled
out by their shared 8-mers before they are aligned (the q-gram lemma: the types are the same). Until then this ran
in one Python process for hours. Since 2026-11-12 (later that day) the lemma is first tested on 4-mers against
every type at once: an assembly's thousands of rDNA copies with 1-2% errors, each its own type, are typed in seconds.
Since 2026-11-13 each genome's copies are typed for the own-species check and the screen (one search per 99% type)
by the same pool, each distinct copy sent once with its count; until then one genome after another in the main
process, over an hour for the 4.6 million records of all eukaryotes, again for each of the screen's four parts.
Since 2026-12-09 the 8-mers are tested against 64 types at once as sets of bits (numpy), not pair by pair on
Python's counts, the types the same: a synthetic array of 10,000 copies is typed in 20 seconds instead of 168 (14
instead of 279 where each copy is its own type), in a fifth of the memory, one of 30,386 copies (24,716 distinct,
13,921 types) in 73 seconds. Until then one genome's error-rich rDNA array (24,611 distinct copies, 16,148 types)
held one core for 16-26 minutes in the 2026-11-17 build, typed by its species, by its own-species check and by the
screen, each check's searches waiting for it. Since then too a group that two checks type alike
(the same 18S, each as often) is typed once, the second check waiting for the first's types (`rRNA 99% types of N
of M genome groups (...): as another check typed them`): a species of one genome is its screen's 18S group. The
largest groups are not: the species' 18S keep their introns, the own-species check's are the exons' first 2,500
bases of each source apart, the screen's the 18S region (that genome's three groups differed by a few copies).

**The rRNA checks' searches kept and shared** (since 2026-11-13). The own-species check searches the genomes' 18S
against every 18S and the published reads' against the genomes' (since 2026-12-09 both at once, with their follow-up
searches: the published reads' need the genomes' 18S, not their verdicts; until then one after the other, the
published reads' 45 minutes waiting for the genomes' 40 in the 2026-11-17 build); the part screen searches each of
four parts against itself. Each such search is kept in `WORK/qc/rrna_<phase>/` (`own_genomes`, `own_published`,
`screen_18S`, ...), its queries in parts against one database, so a package stage run again on the same records
reads them. A search is split into 3 parts for each node searching it, the final job's and its `QC_TASKS` helpers'
(`--qc_tasks`, which `tools/eukore.sh final` passes; 8 helpers assumed where only `--qc_helpers` is given), each
part at least 5,000 queries, since each part reads and indexes the whole database again on one thread. The parts are
interleaved: part *i* holds every *n*-th query from the *i*-th, so each holds some of every clade. Until then they were
runs of 10,000 consecutive names, and a part of one dense clade's sequences (many hits each) took up to 5 times as
long as the others while the search waited for it. A rerun with another `QC_TASKS` splits the search differently and
searches it again. A search of 4 parts or more goes to the helpers as the loci's do, each part with its own vsearch
settings (`todo.tsv` names them); a query's hits do not depend on the other queries, so the result is the same
however it is split. A part another node has held longer than twice this node's longest own search (15 minutes at
least), counted from when this node first saw it held, is searched here too once this node has nothing left, and
whichever finishes first writes the hits (since 2026-11-14; until 2026-11-15 it never fired: the claim file's time
is its heartbeat's, renewed every minute). Since 2026-12-09 the bar is twice the part's own time at this node's pace
(its size, as the parts are ordered, at the seconds a size this node's own searches took; 15 minutes at least), not
its longest search whatever the held part's size (a 14-minute RPB1 part set 28 minutes for every part), and the search
here ends once the holder's hits are there (looked at every 10 seconds): until then it ran to its own end, the node
waiting for it however soon the holder finished. The window screen's and UCHIME's parts are not searched twice. The
smaller searches that follow up on suspects (a clade's records each) run several at once
on the final job's node, each with a share of its threads (until then one after another). The step logs each
search's time (`rRNA own-species check: ...`, `rRNA screen 18S: ...`, a species whose 99% typing took a minute or
more), and each part's, wherever it was searched, with the share vsearch spent reading and indexing the database
(`screen_18S-3.<key>: searched in 2m 10s (database read and indexed in 25s)`).

**No checks of an 18S over 10,000 bases** (since 2026-11-13). The screen's last vsearch parts ran an hour on 2 of
64 threads: a few "18S" of 199-847 kb (18S-like pieces chained into one span) and published reads of 32,759 bases
were queries and targets, and an alignment costs the product of the two lengths. Such records (1,366 over 10 kb of
the screen's 401,955 18S types in job 24963327) are now kept but neither typed, searched nor screened, `low` with
the flag `too_long`; a screen part over 10,000 bases is left out of the screen. This changes the searches' inputs:
the next run searches the rRNA checks once again.

**The chained 18S split at their source** (since 2026-11-13). `rrna.joined` made barrnap's pieces within 1,500 bases
one span whatever their number. A span now takes a piece only while the pieces' shares of the model add up to 1.3
at most and it stays within 10,000 bases (a 28S's 15,000). The done genomes' saved 18S records of joined pieces
(those with introns) are extracted again at the package stage from their own sequence, barrnap on it alone with
`RESPLIT_THREADS` threads, `-t / 2` at once, so the genomes, mostly removed by `--keep_gb`, are not needed and no
genome record changes; each holder's rows are kept in `WORK/rrna/joined.*`, so a later run reads them. The log says
how many were extracted again and how many records they became.

**The SSU models' search in kept parts** (since 2026-11-13). Each 18S not yet in the SSU models' cache
(`WORK/cmalign/models.*`) is scored by Rfam's SSU models with cmsearch. Until then this was one cmsearch of every new
18S, over an hour on 60 cores for a release's, and nothing was kept until it ended. Now the new 18S are split into 3
parts for each node searching (as above), more where a part would hold over 20,000 sequences and none under 500,
kept in `WORK/qc/ssu_models/` as each part ends: a killed run's next run searches only the parts not done. With 4
parts or more the `QC_TASKS` helpers take parts too (`todo.tsv` names the models' file, which they read from the
WORK's file system; a helper without cmsearch leaves them to the other nodes). cmsearch's `-Z 1` makes a sequence's
score its own whatever is searched with it, so the calls are the same however the search is split. Once the cache
holds the calls, the parts' folder is removed. The log gives each part's time and the search's
(`SSU models: <n> 18S searched (cmsearch, <parts> parts): took <time>`). The one cmsearch of before held ~20 GB on 60
threads (job 24928071): `SBATCH_QC`'s memory should allow as much for a helper's part.

**The 18S alignments several at once and shared** (since 2026-11-13). The variable regions need each distinct 18S
not yet in the cache (`WORK/cmalign/ssu.*`) aligned to Rfam's eukaryote SSU model by cmalign, in batches of 500.
Until then the batches ran one after another, each a cmalign with all threads and then read on one core in the main
process: 5-9 cores of 60 busy, for 1.5 million 18S in job 24928071. Now each cmalign run has 4 threads, and the
threads' quarter of runs go at once, each alignment read in its own worker process (the threads in all, and so
cmalign's matrices, are as many as before). The 18S are split into parts as the SSU models' search is (3 for each
node searching, at most 20,000 a part), kept in `WORK/qc/cmalign/` as each ends and taken by the `QC_TASKS` helpers
too (`todo.tsv` names the model's file and the regions' model columns); once the cache holds them, the folder is
removed. A batch cmalign fails on is aligned in halves as before; the 18S that fail alone are kept as before. The log
gives each part's time and the step's (`18S variable regions: <n> 18S aligned (cmalign, <parts> parts): took
<time>`).

**The organelle search and the reference screen, quicker** (since 2026-11-16). The final job of the build of
2026-11-16 spent 3 h 28 m on its last 79 assemblies' organelle genes, the last hour one assembly (its candidate
contigs, nhmmer on one core) at 1 core of 60. Each assembly's search now has up to 8 threads (`organelle.TASK_THREADS`;
the node's cores are shared while many run, the last ones have them to themselves), the largest genomes first. The
reference screen of MIDORI2 runs in a process of its own (spawned; its result kept in `WORK/reference_screen/` and
read back), not as a thread of the package stage's process, where its Python slowed the copies' collection beside it
(27 minutes, 6 in the build of 2026-11-14); and it screens one record of each species and gene, not all 4.0 million
of MIDORI2's UNIQ files ([methods.md](methods.md)). Where the screen's process fails, the screen is made in the
package stage's process as before.

**The node's disk and the WORK.** The final job's scratch files go to `--local_tmp`: Python's and the tools'
temporary files (TMPDIR), hmmalign's, cmalign's and the SSU models' cmsearch files (since 2026-11-13; until then in
the WORK), and the inputs of a kept search no helper shares. The WORK holds what is kept or shared: the caches, the
kept searches' hits, and the inputs of the searches the helpers take.

**Few files on the WORK.** These steps add no file per item: a vsearch locus keeps one hits file
(`WORK/qc/<kind>/<locus>.<digest>.hits.gz`; its input and claim files exist only while it is searched), and the
published reads keep one regions file and one list of done batches per process that annotated
(`WORK/published/regions.4.<host>-<pid>.tsv`, `done.<host>-<pid>.txt`; a batch's claim file exists only while it
is annotated).

Each run opens with a banner on STDOUT (since 2026-11-08): Eukore's version, the date, host and Python, the command
(a `--veupathdb_key` on it hidden), then what each of its stages will do and with what: the groups and species, the
loci, the folders, the threads, the process stage's memory, the package stage's `--keep_gb`, and what is switched off.

- **fetch** gets the sources into `WORK/sources` (or the folder `--sources` names), each kept once there and whole:
  - NCBI's GenBank and RefSeq assembly tables of the `--groups`;
  - NCBI's taxdump, fetched again at every fetch stage where NCBI's is newer (its `taxdump.tar.gz.md5`; since
    2026-11-16), the old one kept where NCBI cannot be reached;
  - NCBI's FCS-GX summaries of its assemblies and its Saccharomycotina ANI report (~70 MB);
  - BUSCO's eukaryota_odb12;
  - EUKARYOME 2.1 (its long reads and, since 0.2.6, its SSU set, 29 MB) and ROD v1.2;
  - since 0.2.6 NCBI's UniVec_Core (build 10.0, 1 MB): the published 18S's audit's vectors and adapters;
  - RefSeq's organelle genomes (mitochondrion and plastid);
  - PR2 5.1.1's taxonomy (5 MB) and KSGP 4.0's (243 MB; not with `--ksgp_tax`);
  - since 0.2: SILVA 138.2's SSU Ref NR99, UNITE 10.0's release of all eukaryotes and Open Tree Taxonomy 3.7.3
    (`WORK/sources/labels`), Rfam's eukaryote SSU model (`WORK/sources/rfam`), ENA's list of eukaryote TSA sets
    (`WORK/sources/tsa`). Since 2026-11-14 MIDORI2's newest release too (its UNIQ gene files, from its Zenodo record:
    `WORK/sources/labels/midori2/`; `--midori2` gives other files, `--no_midori2` none), the taxdump again with
    `--refresh` or where it is a week older than the assembly tables, and UCSC GenArk's copies of VEuPathDB's gene
    models (VEuPathDB's own need an API key). A genome whose FASTA NCBI does not serve (a 404) is noted in
    `WORK/unavailable.tsv`; the next plan takes its species' next assembly. BOLD is not fetched (its bulk data needs a
    login): give it with `--bold_tsv`.
  - since 0.2, the inputs of Eukore's marker set (`WORK/sources/eukore_markers`, `eukore/markers.py`): KOfam's
    `ko_list` and its markers' and decoys' profiles (out of KOfam's 1.6 GB archive, fetched in 16 ranges at once and
    kept with `ko_list` since 2026-11-16), Swiss-Prot's eukaryote proteins (~90 MB, EBI's FTP) and NCBI's proteins named as each marker
    (`data/markers.tsv`'s Entrez query: RefSeq's of every eukaryote, GenBank's of the protists; 3 per organism, by
    E-utilities), and those of each decoy (`data/marker_decoys.tsv`). Most of an hour, NCBI's. The process stage
    builds the set of them (below; since 2026-11-11 the fetch stage did, its hmmsearch on the download node).

  The fetch stage downloads and unpacks; it computes nothing, so a cluster's download node (`tools/eukore.sh fetch`)
  needs few cores.

  It also fetches the transcriptomes of species without a genome and the intraspecific panel's further assemblies,
  as it fetches genomes.

  Then it fetches each species' genome into `OUT/genomes` (its RefSeq copy where it has one). Every minute for the
  first 10 minutes, then every 10 (`--report_minutes`; until 2026-11-09 the first after 1, 2, 3, 5 and 8 minutes), it
  says the genomes fetched, failed and left, the Gb left, the download rate and the time
  left, estimated by the genomes' sizes; the process stage reports its genomes alike. Beside each genome it fetches
  its gene models and NCBI's assembly report: NCBI's GFF (RefSeq's or a GenBank submitter's; not asked for where the
  assembly summary gives no protein-coding genes; a 404 or a GFF without coding sequences is none), else VEuPathDB's (with
  `--veupathdb_key`), else Ensembl's, else TOGA2's (their indexes fetched once into `SRC/annotation_sources`); the process stage takes a BUSCO copy's
  model from it where the HMM confirms it ([methods.md](methods.md)), compares miniprot's models with it
  (`annotation.tsv`). The GFF and the report stay beside the genome for its runs again (since 2026-11-16: deleted
  after the run); a better source found later is fetched in its place, the worse deleted, and the sources found to
  have none are noted beside the genome (`<accession>.annotation_none`) and not asked again.
- **process** first builds Eukore's marker set where it is not built from this code's tables, rules and inputs:
  the candidates scored with the KOfam profiles (hmmsearch, on `-t` threads) into the markers' query proteins, one
  per species, and the decoys' profiles (hmmalign, hmmbuild); the scores are kept for a rebuild; what it was made of is the package manifest's `inputs.markers`. One process run builds it at a time (a
  lock in its folder): a SLURM array's other tasks wait for it. An input missing (the fetch stage never fetched it)
  is said, and the genomes are called with the set of before, or without Eukore's markers. Then it
  calls each fetched genome's BUSCOs and extracts its rRNA into `WORK/done/<accession>.zip` (one file a
  genome since 2026-11-10; `--done_folders`: a folder of 8-14 small files, as before), `-j` genomes at a
  time with `-t / -j` threads each, the largest first (since 2026-11-08; the rRNA and the assembly metadata run beside
  miniprot). A genome not fetched yet is left for the next run; so is one whose annotation the fetch stage has not
  asked for yet (it fetches a genome's annotation before the genome itself). Several process runs may share one WORK,
  e.g. one per node (since 2026-11-08): each genome is claimed by the run that takes it (`WORK/done/.<accession>.claim`;
  touched every minute, a claim of a killed job or a node that died is taken over after 5 minutes untouched, so a
  restart runs the genomes its killed job held), a genome another run finished after this one planned is left alone
  (since 0.2.2: run again), and each run then makes the passes below too. Each run's plan, and its backfill and
  metadata passes, read the done genomes 16 at a time (since 2026-11-11: one after another, 5-10 calls of the shared
  file system each; with some 30,000 done genomes and 32 array tasks planning at once, half an hour with the cores
  idle before the first genome began), and a SLURM array's tasks share one plan of the genomes to run (since
  2026-11-11): the first task makes it under a lock (`WORK/plan/.<array job>.genomes.lock`) and writes
  `WORK/plan/<array job>.genomes.json`, the others wait for that file and read it (a killed planner's lock is taken
  over after 5 minutes, by a task that plans in its place; a plan that could not be written, e.g. on a full WORK,
  has each task make its own); with `--genomes_only` those that take a
  genome at a time under its claim (the backfill, the metadata, since 2026-11-11 the organelle genes and the gene
  models' comparison; the package stage's organelle genes, gene models and, since 2026-12-09, contig screen are
  shared with its `--qc_helpers` the same way), the others left to one run after them all (since
  2026-11-09; above). A failed rRNA extraction no longer fails its genome (since 2026-11-10: its calls were
  thrown away and made again by every run): the genome is done, `done.json` notes `rrna_failed`, and the backfill
  tries the rRNA again. A genome whose run fails has its reason noted in `WORK/failed/<accession>.txt` (with the
  time, host and SLURM job) until a later run does it, and each run's process stage ends by listing those of every
  run on the WORK in `WORK/failed.tsv` and its own failures by reason in its log (since 2026-11-11: the log named
  three of them; a full WORK, which notes nothing, still gets its reasons counted in the log). A dataset species' genome, called again for each hold-out, has miniprot's index built
  once in `--local_tmp` and read by the later calls (since 2026-11-10; genomes up to 4 Gb, some 4-8 bytes a
  base on the node's disk while the genome runs). A worker process that dies (the OOM killer,
  a crash) stops the stage with a message; a rerun goes on (since 0.2.2: the stage waited for it forever). A genome
  over 4 Gb is aligned in pieces of 4 Gb at most, a chromosome over that in windows of 4 Gb that reach 5 Mb
  into each other (since 2026-11-10; until then whole, alone in its piece, over the memory the scheduler reserved;
  since 0.2.2 a piece no longer takes one more whole chromosome past it). The rescue's gate and the intron bounds take
  NCBI's total length where the plan has it (since 2026-11-10: the gzip file's size over 0.3, up to 7% off, far more
  for an N-rich genome). Then it
  makes what a tool missing at a genome's run left out (tiara's classes, the rRNA, a clade hold-out: a backfill; since
  2026-11-10 begun as the genomes' memory fits, as the genome runs are: a hold-out is a miniprot call), takes the
  organelle genes (`WORK/organelle`; from the organelle molecules the metadata scan kept, not the genome again), and runs the
  intraspecific panel's further assemblies (their BUSCOs, rRNA and organelle genes; since 0.2.1 run in the same pool
  as the plan's genomes; their genome files pruned with the rest, `--keep_gb`). Since 0.2.1 the genomes are begun as their memory fits
  (`--memory_gb`; a genome taking a larger share of it than `-t / -j` threads of `-t` gets that share of the threads,
  up to 32), each genome's hmmsearch runs are split by model over its threads, the rescue's six-frame ORFs are made in
  as many pieces at once, and the organelle and metadata passes run a genome a core. Each of these passes reports on
  the same clock as the fetch stage (every minute of its first 10, then every `--report_minutes`), whether or not an
  item finished meanwhile (since 0.2.1). Each report gives the items done,
  failed, running and left, the time so far and the time left, and the resources the build uses: the cores its
  processes kept busy since the last report (out of `-t`), their resident memory and its peak, the node's free memory
  and load, and the free disk of WORK and OUT. The stage's first and last lines give the same, the last with its time:

  ```
  [14:02:11]   12/3,410 genomes run (0 failed), 3,398 left (1,204.5 Gb); 2h 00m so far, ~3d 04h left (until ~2026-11-11 18:30), 8 running; 30.2 cores busy (of 32), 84.1 GB resident (peak 120.3 GB); node: 300.0 GB of 512.0 GB free, load 31.5; disk free: WORK, OUT 2.1 TB
  ```
- **package**, in turn:
  - makes what a tool missing at a genome's run left out, as the process stage does (tiara given here: its classes);
  - runs FCS-GX where asked (`-t / 4` genomes at once, 4 cores each);
  - describes each done genome still on disk that lacks its metadata (`eukore/metadata.py`: a genome done before
    2026-11-07), as the process stage does after its runs (since 2026-11-20 here, before the copies' checks: the
    merge below reads its sketch);
  - since 2026-11-20, unless `--no_species_merge` or without sketches (`--no_sketches`, no sourmash): the same-species
    merge (`eukore/same_species.py`, [methods.md](methods.md#species-named-for-an-isolate-merged-since-2026-11-20)):
    within each genus the species' genomes compared by their sourmash sketches (k 31, `-t` genera at once; seconds
    to minutes), an isolate-named species (`<Genus> sp. <isolate>`) whose genome is 95% ANI or more to a named
    species', 70% or more of it held there, filed under that species from the copies' checks on (its genome a further
    genome, `source` `merged`; its rRNA records and organelle genes the named species'); named pairs, hybrids and the
    isolates not merged left to review (`metadata/species_merges.tsv`). A merge into a species whose genome is not done
    or whose copies are left out is undone, said in the log;
  - checks the copies across species;
  - since 2026-11-28 (format 8), unless `--no_prokaryote_screen` or without GTDB's sketches (the fetch stage's) or
    sourmash: screens each copy's window (its contig 50 kb either side, the run's `windows.fna.gz`) against GTDB r226's
    species representatives, since 2026-12-09 (format 9) r232's too, a genome of both once
    (`eukore/prokaryote_screen.py`: their sourmash sketches, k 31, scaled 1,000, r232's read from YACHT's index of
    them, indexed once
    into `SOURCES/prokaryote_screen/`, since 2026-12-09 beside the metadata and the merge above, ~6 GB of sorted
    hashes read memory-mapped by every reader of the genomes): a copy
    whose window one GTDB genome holds 10% or more of (and 2 hashes or more) is `low`, flagged `prokaryote`, its GTDB
    genome and taxon in `busco/copies.tsv`'s `prokaryote` and `prokaryote_screen.tsv`;
  - since 2026-11-28 (format 8), unless `--no_species_pairs`: lists the species pairs whose copies are 98% alike or
    more at the median shared locus, across genera, from the checks' own identities (`eukore/species_pairs.py`), with
    their genomes' ANI (the sketches), what NCBI's, Open Tree's and EUKARYOME's taxonomies say of them and which to
    keep (`metadata/species_pairs.tsv`); since 2026-12-09 (format 9) protal's groups of species from them, one kept
    name a group (`metadata/species_groups.tsv`; the package's species not merged);
  - since 2026-12-09 (format 9), unless `--keep_isolate_twins`: after the checks' searches, drops each isolate-named
    species 98% alike or more over 64 shared loci to a named species the merge did not take, and of isolates twinned
    only with each other all but one a group, by their genomes' ranking (`eukore/dropped.py`); the crossed species
    (crosses, fusants, hybrid cultivars, two names joined by `/`) are left out of every source from the plan on; both
    listed in `metadata/species_dropped.tsv`;
  - since 2026-12-09 (format 9), with `--protal` and the prokaryote screen: screens the whole contigs of protal's
    sketch genomes against the same index (`prokaryote_screen.screen_all_contigs`, each genome's result kept in
    `WORK/prokaryote_contigs/`): a contig a GTDB genome holds is left out of protal's sketch whole
    (`metadata/prokaryote_contigs.tsv`). The largest genomes first, each genome's result taken as it is ready (until
    2026-12-09 in the genomes' order: the first 2026-12-09 final job's 59 other cores waited 40 minutes on its
    largest genome, 29.6 GB, 86 minutes on one core); with `--qc_helpers` the genomes are shared with the helpers
    too (`WORK/qc/prokaryote_contigs_pass/`, each genome under its claim, `WORK/prokaryote_contigs/.<accession>.claim`;
    since 2026-12-09). About 0.34 GB of genome file a core-minute: the sketch genomes' 6.2 TB is ~300 core-hours;
  - since 2026-12-20 (format 10), with `--protal`, unless `--no_prokaryote_screen` or `--no_marker_screen`: searches
    the same genomes' contigs of 1 kb to under 10 Mb by DIAMOND blastx against GTDB r232's marker proteins, one
    representative a genus (`eukore/prokaryote_markers.py`; the reference `SOURCES/prokaryote_screen/markers.dmnd`,
    made once from the fetch stage's marker files and the release's metadata); a contig whose marker genes cluster in
    one GTDB order is left out of protal's sketch whole too (`metadata/prokaryote_contigs.tsv`'s `rule` `markers`;
    which genomes each screen searched: `metadata/prokaryote_screened.tsv`). Genomes of ~2 Gb of contigs a DIAMOND
    run, the largest first, on `-t` threads, DIAMOND's block size by the node's memory (`-b` 2 at ~24 GB: ~8 GB at its
    peak); with `--qc_helpers` the runs are shared with the helpers, one at a time on each, on all its cores
    (`WORK/qc/prokaryote_markers_pass/`, each run under its claim, `WORK/prokaryote_markers/.<run>.claim`). Each
    genome's hits are kept in `WORK/prokaryote_markers/<accession>.tsv` and the rule applied as they are read, so a
    rebuild searches only genomes new or changed. About 3.6 core-seconds a Mb searched (2026-12-20, 21 protist,
    fungal and algal genomes, 896 Mb: 571 s on 6 threads): the representatives' contigs under 10 Mb, ~5.6-11.1 Tb, are
    ~5,600-11,100 core-hours the first time. Without DIAMOND or GTDB's marker files it is said and the contigs are
    judged by the k-mer rule alone;
  - since 0.2: aligns the copies' proteins to BUSCO's HMMs (hmmalign, `-t` loci at once; cached in `WORK/align`), places their introns,
    checks each genome's genetic code;
  - annotates the published rRNA reads (barrnap and ITSx over `-t` threads, 250 reads a batch);
  - runs the rRNA checks and the part screen;
  - since 0.2: finds the 18S variable regions (cmalign; cached in `WORK/cmalign` batch by batch, an 18S cmalign
    failed on tried again by the next run) and runs the in-silico PCR;
  - takes the organelle genes of any genome not searched yet, checks them across species (since 0.2);
  - since 0.2: measures the intraspecific panel's barcode gap (since 2026-12-09 its assemblies' results read 16 at
    once beside the rRNA and organelle steps; one after another after them until then, the 2026-11-17 build's 368 in
    ~20 minutes);
  - names each species in PR2, EUKARYOME, KSGP and (since 0.2) SILVA, UNITE and MIDORI2, and finds its ids in Open
    Tree's taxonomy (`crossrefs.tsv`);
  - since 2026-11-19, with `--protal BIN`: makes protal's genome sketch of the package's species from the genomes
    still on disk (`BIN sketch` on `-t` threads; `eukore/protal_sketch.py`), the windows on their BUSCO and marker
    copies left out, into `metadata/protal_sketch.bin` ([FORMAT.md](FORMAT.md#metadata)): 5,000 entries for a genome
    of 4 Mb, a prokaryote's, growing with the genome's size to the power 0.25, at least 5,000, with no upper bound
    (`--kmers 5000 --kmers_mb 4 --kmers_exponent 0.25 --kmers_min 5000 --kmers_max 0`, since 2026-11-20, protal 2.3.10
    or later; 5,000 at 500 Mb in proportion, 1,000 to 100,000, before): 6,600 for a yeast of 12 Mb, 16,700 for 500 Mb,
    26,200 for 3 Gb; protal's database build takes them all. It is kept in
    `WORK/protal_sketch/` with its genome table, gene positions, key and protal's output (`sketch.log`), and made
    again only where protal, its entries' options, the genomes on disk or their copies changed; where the genomes of
    more than 1% of the kept sketch's species are gone since (pruned), the kept one serves, said stale and why (since
    2026-12-23; until then any one genome gone, a further assembly's too, kept the old sketch, without the new species
    and the newly flagged contigs). A failure is said, and the
    package is written without it. Without `--protal` none is made (protal is not looked for on the PATH). The
    sketch reads only the genomes on disk: on a WORK whose last build pruned them, `tools/eukore.sh build` and
    `final` (since 2026-11-28) submit a download job before the final job when `FINAL_OPTS` give `--protal`, which
    fetches the newest finished package's representatives, panel and merged genomes the prune deleted (`--stage amend --amend_fetch` of that
    package; GTDB's sketches too), and the final job's prune cuts them back after. A rebuild into a new `OUT` names
    the last package with `SKETCH_FROM` in the settings (`none`: only the genomes on disk); where WORK holds done
    genomes and no package is found, `build` and `final` stop and say so rather than sketch a part.
    Since 2026-12-09, with `--protal_job CMD` (`tools/eukore.sh`'s final job gives `bash eukore.sh sketch` where
    `FINAL_OPTS` give `--protal`; `SKETCH_APART=0` not), the contig screen and the sketch are made by a job of their
    own (`--stage sketch`, `SBATCH_SKETCH`, default `SBATCH_FINAL`), submitted once the copies' checks are done and
    the panel's assemblies read, so that both run beside the rRNA, organelle and species steps rather than after them
    (the 2026-11-17 final job's 9.5 hours, then for all eukaryotes ~300 core-hours of contig screen and the sketch's
    ~10 hours). The request is `WORK/protal_sketch/job/request.json` (the sketch's genome table, its options, a
    token); the job writes `end.json` with the token at its end. The step here waits for it, then finds its contig
    screen and sketch kept (a genome table that differs since is said, and what differs made here). A job still
    pending by then is cancelled and the sketch made here, as is one gone without its end; a rerun's final job takes
    over a job still under way on the same request, and cancels one of another;
  - prunes `OUT/genomes` to `--keep_gb` where given (the model species first, then the smallest); without it, no
    genome file is deleted (since 2026-11-08). The rRNA donors and the intraspecific panel's assemblies are pruned
    with them (since 2026-11-16: with `--keep_gb` deleted once done, whatever the room); annotations, assembly
    reports and notes stay. Since 2026-12-09 the prune runs beside the reference labels, the files' sizes and done
    genomes looked at 16 at once (until then one after another before them: the 2026-11-17 build's ~33,000 genomes
    in 14 minutes);
  - writes `OUT/Eukore_<version>/`, with its benchmarks ([benchmarks.md](benchmarks.md)). Since 2026-12-09 the
    assemblies' metadata (`metadata/`, `organelle/molecules.fna.gz`) is written beside the benchmarks, the files' MD5s
    are taken meanwhile (4 at once), and the benchmarks' parts that need none of each other's results run at once:
    the BUSCOs', the other markers' resolution (the 18S, ITS, 28S D1-D2, COX1, rbcL and matK searches, submitted
    together) and the tables of the package alone. Until then each ran after the other: the 2026-11-17 build's write
    took 56 minutes, 25 of them its benchmarks (12 the markers' searches, one after another) and 7 the MD5s. The
    package written is the same.

### Options

| option | default | |
|---|---|---|
| `--build_dir WORK` | required | the build's own folder, kept for the whole build and every rerun: the sources (`WORK/sources`, unless `--sources`), each genome's results (`WORK/done/<accession>/`: a full build's weeks of runs), the package stage's caches; not a scratch folder (`--work` before 2026-11-09, still taken) |
| `--out DIR` | required | where `Eukore_<version>/`, `release/` and `genomes/` (unless `--genomes`) go |
| `--genomes DIR` | `OUT/genomes` | the genomes' folder: the fetch stage downloads each species' genome, its gene models and NCBI's assembly report into it, the process stage reads them from it, the package stage cuts it back to `--keep_gb`; the same for every stage (since 2026-11-09) |
| `--sources DIR` | `WORK/sources` | the sources' folder: the fetch stage downloads into it what every other stage reads (NCBI's taxonomy and assembly tables, BUSCO's dataset, the marker set, the references' files); a folder of its own keeps them on a file system that keeps its files while WORK is elsewhere, e.g. on scratch. Builds may share it: a fetch takes its lock there too, one at a time. A moved folder serves as it was. A stage other than fetch stops at once without it (its `taxdump.tar.gz`); the same for every stage (since 2026-11-11) |
| `--stage` | `all` | `fetch`, `process`, `package` or `all` (the three in turn); stages that follow one another, with commas: `process,package`, `fetch,process` (one run, one plan; since 2026-11-10); `release`: `OUT/release/` again of a finished `OUT/Eukore_<version>/` (since 2026-11-09); `amend`: a finished `OUT/Eukore_<version>/` given format 8's files in place, protal's genome sketch (`--protal`), the copies' prokaryote screen and the species pairs, its manifest written anew, then `OUT/release/` (since 2026-11-28; `--amend_fetch` first, on a node with internet); `sketch`: protal's sketch and its contig screen of the request a package stage's `--protal_job` wrote (since 2026-12-09; `tools/eukore.sh sketch`'s job) |
| `--genomes_only` | | with `--stage process`: run the genomes, then the passes that take one genome at a time under its claim (since 2026-11-10: the backfill, the assembly metadata, the done folders' packing; since 2026-11-11 the organelle genes and the gene models' comparison, without fetching), and stop; the passes over all genomes (intraspecific panel, gene models to fetch) and what the runs left to a run without it after them all (`--stage process,package`: it waits for the genomes other runs still hold, runs what they left, then makes the passes and the package); for several runs on one WORK, e.g. a SLURM array ([A full build](#a-full-build-in-three-stages), `tools/eukore.sh`; since 2026-11-09). Since 2026-11-16 a run that found no genome left to run writes `WORK/process.nothing_left` with a digest of the steps' MAJORs ([since 2026-11-19](#when-a-step-runs-again-the-steps-versions); the code's text until then), options (but threads and the like), sources and genomes folder; a later run with the same digest ends within seconds, before reading the taxonomy (an array's tasks started after the work was done) |
| `--done_folders` | | keep each genome's results as a folder of 8-14 small files (`WORK/done/<accession>/`, as every build before 2026-11-10) rather than one file (`WORK/done/<accession>.zip`, the default: for all eukaryotes some 30,000 files in place of 300,000 in 30,000 folders on the shared file system). Either way a WORK holding the other form is read as it is; without this flag the process stage packs the folders it finds |
| `--no_release` | | the package stage writes no `OUT/release/` (the website's data and the downloads, a second copy of the package: since 2026-11-09 written last by default) |
| `--groups` | all six | NCBI's assembly groups: `fungi`, `protozoa`, `plant`, `invertebrate`, `vertebrate_mammalian`, `vertebrate_other` (comma-separated) |
| `--species` | | a trial: only the species inside these NCBI taxids' clades (comma-separated, or a file of one per line) |
| `--loci FILE` | every BUSCO | call only these BUSCOs (one per line, or a loci table's first column): a quicker trial |
| `--version` | `YYYY.MM` of today | the package's version, in its folder's name (Eukore's own version, `eukore/__init__.py`'s, is in the manifest's `eukore`) |
| `-V` | | print Eukore's own version and exit |
| `--keep_gb` | none: no genome deleted | the genomes kept in `OUT/genomes`, GB: cut back to it before the package is written (its `genomes.tsv` says which are kept); with it, a superseded assembly's genome file is deleted once the new one is done too; the rRNA donors and the intraspecific panel's assemblies are pruned with the rest (since 2026-11-16) (until 2026-11-08 the default was 1000) |
| `-t`, `--threads` | 8 | threads in all; since 2026-11-09 also those that compress every `.gz` file the build writes (BGZF: the package's and the release's at level 9, the work folder's at 6) |
| `-j`, `--jobs` | threads / 4 | genomes at a time at most, `-t / -j` threads each; fewer where `--memory_gb` holds fewer, each then with more threads (since 0.2.1) |
| `--memory_gb` | SLURM's allocation, else the cgroup's limit, else the node's memory available; 85% of it | the process stage's memory: a genome is begun where its run's estimate (~7.5 bytes a base, of 4 Gb at most, and 3 GB) fits in what the running ones leave, the largest first, a smaller one in the room a larger one does not fit (since 0.2.1; until then `-j` at once whatever their sizes) |
| `--downloads` | 8 | the fetch stage's genomes and annotations downloaded at a time, by `curl` where it is on the PATH (one NCBI connection: ~30–40 MB/s by curl, ~10 by Python's urllib); their gzip checks run in one process of their own, a second core, by ISA-L's `igzip` where it is on the PATH (conda-forge's `isa-l`; ~3.5x Python's), else `pigz`, else Python |
| `--local_tmp DIR` | beside `OUT/genomes`; `TMPDIR` | a node's local disk (or a scratch file system without backups) for temporary files: the fetch stage's unfinished downloads (`.part` files) and their gzip checks, each file copied into `OUT/genomes` once whole; since 0.2.1 the process stage's too: each genome run's copy of its genome (read there by every step, not from `OUT` some six times), miniprot's pieces of a genome over 4 Gb, the rescue's ORFs, tiara's and vsearch's files, and `TMPDIR`'s (barrnap's, ITSx's); only the results are written to `WORK`; since 2026-11-10 `TMPDIR` for the package stage's tools as well, since 2026-12-23 for every stage's (the sketch job's DIAMOND and sourmash wrote to `/tmp`). Room: up to ~3 times a genome's size per genome running (a few GB; ~10–20 GB for a mammal's, ~45 GB for a 30 Gb genome's pieces); `--scratch` before 2026-11-09, still taken |
| `--report_minutes` | 10 | minutes between progress reports of the genomes' downloads and the process stage's passes, after a report every minute of each one's first 10 (items left, time left; in the process stage the cores, memory and disk used) |
| `--tiara PATH`, `--no_tiara` | `tiara` on the PATH | tiara, which classifies the windows around the copies (`tools/eukore.sh` gives `--tiara` from the settings' `TIARA_ENV`, default `eukore-tiara`, or `TIARA`; since 2026-11-14) |
| `--keep_poor_genomes` | left out | the copies of the genomes of tier poor, partial or contaminated kept, flagged `poor_genome` (since 2026-11-14; `eukore/tiers.py`) |
| `--no_tsa_rrna` | extracted | no rRNA from the transcriptomes (since 2026-11-14 barrnap and ITSx run on them; a done transcriptome without is backfilled where its file is there) |
| `--no_rrna_donors` | donors | a species whose genome holds no 18S takes none from its next assembly (since 2026-11-14: that assembly fetched and run by barrnap and ITSx alone, `WORK/rrna_donors/`) |
| `--no_eukore_queries` | taken | no Eukore's own query proteins (since 2026-11-14: the package stage writes the clean copies' proteins of the groups BUSCO's dataset serves poorly, `WORK/eukore_queries.faa.gz`; the next build's genomes of those groups take them where nearer than the dataset's, never their own species', the held-out calls none, and a done one run without any is run again with them where its genome is on disk, once: since 2026-11-15 not again for a newer set, whose reruns changed the set again; the manifest's `inputs.queries` gives the set and how many genomes took which) |
| `--no_midori2` | fetched | no MIDORI2 (since 2026-11-14 the fetch stage takes its newest release from Zenodo) |
| `--sourmash PATH`, `--no_sketches` | `sourmash` on the PATH | sourmash, which sketches each genome before the prune (`metadata/sketches.zip`); without sketches no same-species merge |
| `--no_species_merge` | merged | no same-species merge (since 2026-11-20: an isolate-named species whose genome is 95% ANI or more to a named species' of its genus, 70% or more of it held there, is filed under that species; named pairs and hybrids left to review; `metadata/species_merges.tsv`, `eukore/same_species.py`): every NCBI species its own, as before |
| `--no_prokaryote_screen` | screened | no prokaryote screen of the copies' windows (since 2026-11-28: GTDB r226's species representatives' sourmash sketches, ~3.7 GB, and metadata, ~230 MB, which the fetch stage downloads into `SOURCES/prokaryote_screen/`; `busco/copies.tsv`'s `prokaryote`, `prokaryote_screen.tsv`; since 2026-12-09 r232's too: YACHT's index of their sourmash sketches from Zenodo, 5.1 GB, as sourmash publishes none, and ~230 MB of metadata; with `--protal` the sketch genomes' contigs, `metadata/prokaryote_contigs.tsv`); also no such download. Where a release's file is not served (or a page comes in its place, such as a host's maintenance page: removed, and fetched again by the next fetch), the fetch says so and goes on: `tools/gtdb_sketches.sh` makes a release's sketches from GTDB's genomes (r232's: ~192 GB download, then one sketch a genome on all cores), into `SOURCES/prokaryote_screen/` |
| `--no_marker_screen` | screened | no marker screen of protal's sketch genomes' contigs (since 2026-12-20, with `--protal` and the prokaryote screen: DIAMOND blastx of each contig of 1 kb to under 10 Mb against GTDB r232's bac120 and ar53 marker proteins, one representative a genus; a contig whose marker genes cluster in one GTDB order is left out of protal's sketch, `metadata/prokaryote_contigs.tsv`'s `rule` `markers`; ~5,600-11,100 core-hours the first time, then only new genomes); also no download of GTDB's marker genes (r232's ~10 GB into `SOURCES/prokaryote_screen/`; the k-mer screen's metadata names their genomes' orders) |
| `--no_species_pairs` | listed | no species pairs table (since 2026-11-28: `metadata/species_pairs.tsv`, the pairs whose copies are 98% alike or more across genera), nor protal's species groups (`metadata/species_groups.tsv`, since 2026-12-09), nor isolate twins dropped |
| `--keep_isolate_twins` | dropped | keeps every isolate-named species twinned with another species (since 2026-12-09: an isolate 98% alike or more over 64 shared loci to a named species the same-species merge did not take, and all but one of a group of isolates twinned only with each other, are dropped; `metadata/species_dropped.tsv`) |
| `--amend_fetch` | | with `--stage amend`: only GTDB's sketches and the package's genomes protal's sketch takes that are not in `--genomes` (the prune deleted them) fetched, `--downloads` at a time: a download node's job before `--stage amend` itself |
| `--protal BIN` | none made | protal, which makes its genome sketch of the package's species before the prune (`metadata/protal_sketch.bin`, which protal's database builds merge into their own sketch; since 2026-11-19), in the release a download of its own (`Eukore_<version>_protal_sketch.bin`); not looked for on the PATH |
| `--protal_sketch_kmers N` | 5000 | the protal sketch's entries for a species whose genome is `--protal_sketch_mb` Mb, growing with its genome's size to the power `--protal_sketch_exponent`, at least N, no upper bound (`protal sketch --kmers`, `--kmers_min`): by default 6,600 for a genome of 12 Mb, 16,700 for 500 Mb, 26,200 for 3 Gb; for all eukaryotes (33,341 species) ~490 M entries, ~5.9 GB, ~37 GB of memory while protal sketch runs. protal's database build takes them all |
| `--qc_helpers CMD` | none: this node alone | the package stage's shared work (the searches of the copies' checks, the rRNA's, the organelle genes, the panel, the contig screens) taken by other nodes too: CMD starts them, its output's last line their SLURM job's id (`bash tools/eukore.sh qc`: an array of `QC_TASKS` helpers, each `python3 -m eukore.qc helper WORK/qc`); one array serves every step, cancelled at the stage's end (since 2026-11-11) |
| `--qc_tasks N` | 8 with `--qc_helpers` | how many helpers CMD starts (`tools/eukore.sh`: `QC_TASKS`): the large rRNA searches are split into 3 parts for each node; another number searches them again (since 2026-11-13) |
| `--protal_job CMD` | made in the package stage | with `--protal`: the sketch and its contig screen made by a job of its own, which CMD submits (its stdout's last line the SLURM job's id; `bash tools/eukore.sh sketch`, which runs `--stage sketch`), once the copies' checks are done; the package stage waits for it before the prune, and makes the sketch itself where the job is still pending then or ended without its end (since 2026-12-09) |
| `--protal_sketch_mb MB` | 4 | the genome size, Mb, that has `--protal_sketch_kmers` entries (`protal sketch --kmers_mb`): a prokaryote's |
| `--protal_sketch_exponent A` | 0.25 | the power of the genome's size over `--protal_sketch_mb` that scales its entries (`protal sketch --kmers_exponent`, protal 2.3.10 or later; since 2026-11-20): a genome 10,000 times the size has 10 times the entries; 1: in proportion |
| `--no_rescue` | the rescue pass on (with `esl-translate` on the PATH) | no rescue pass of the BUSCOs miniprot missed ([methods.md](methods.md)) |
| `--held_out_ranks` | `genus,family,order` | the OrthoDB benchmark's clade hold-out: a BUSCO dataset species' genome called again without its genus', family's and order's dataset species in turn, one more BUSCO search each ([benchmarks.md](benchmarks.md); `none`: its own species' hold-out alone; since 2026-11-09) |
| `--reversion` | off | stamp every done genome of an older genome record with the build's, its calls kept, so that it is not run again ([Resuming and rebuilding](#resuming-and-rebuilding); since 2026-11-09) |
| `--organelle_models` | `miniprot` | the assemblies' organelle protein-coding genes: `nhmmer`'s hits alone, or with `miniprot`'s exons by the organelle's code where nhmmer joined several hits (a gene with introns) or its single hit is not the coding sequence (under 90% of the query, or more internal stops than miniprot's model; since 2026-11-10; measured: [methods.md](methods.md); format 5) |
| `--intraspecific` | 3 | further assemblies of each species of `data/intraspecific_panel.tsv` run for the barcode gap (`intraspecific/`); 0: none |
| `--no_markers` | markers on | no Eukore marker loci (`data/markers.tsv`: RPB1, RPB2, EF-2, EF-1α, ...), the BUSCOs alone |
| `--no_tsa` | transcriptomes on | no INSDC transcriptomes (ENA's TSA sets) for the species without a genome |
| `--midori2` | the fetched release (since 2026-11-14) | a MIDORI2 RAW FASTA whose lineages `species.tsv` gives; given again for its other genes' files (by default the newest release's UNIQ files, which the fetch stage takes from Zenodo). Its srRNA, CO1 and Cytb files' records are organelle genes too (format 7: one mitochondrial SSU a species without a RefSeq mitochondrial genome, the screen's drops left out; since 2026-11-15 one COX1 and one CYTB too, by protal's rules: the gene's length, at most 0.5% ambiguous bases, a reading frame by the species' mitochondrial code). Its records are screened (since 2026-11-10; minimap2 and vsearch): one that is another organism's gene or another gene names no species (`reference_screen.tsv`; [methods](methods.md#the-reference-screen-since-2026-11-10)) |
| `--no_reference_screen` | screened | `--midori2`'s records not screened: every one names its species |
| `--bold_tsv` | none | a BOLD data package's TSV (`bin_uri`, `species`): its BINs in `crossrefs.tsv` (BOLD's bulk data needs a login) |
| `--refresh` | off | fetch again NCBI's assembly tables and quality reports and the annotation indexes: newer genomes and gene models taken, old genome files deleted once replaced ([Resuming and rebuilding](#resuming-and-rebuilding)) |
| `--veupathdb_key KEY` | the environment's `VEUPATHDB_API_KEY`, else none | a VEuPathDB user's API key (its profile's Web Service Access), for VEuPathDB's gene models; it is sent to VEuPathDB's sites alone, over https (since 0.2.2 a redirect elsewhere drops it), and written nowhere; the environment variable keeps it off the command line, which every user of the node can see |
| `--fcs_gx_db PREFIX`, `--run_gx` | none, `run_gx` | FCS-GX's database (e.g. `/dev/shm/gxdb/all`) and runner |
| `--ksgp_tax FILE` | KSGP 4.0, fetched | the KSGP release `species.tsv`'s KSGP lineages and `taxonomy/links.tsv`'s KSGP records come from |
| `--miniprot`, `--hmmsearch` | on the PATH | the tools, where not on the PATH |
| `--no_benchmarks` | | write the package without its `benchmarks/` ([benchmarks.md](benchmarks.md)) |
| `--minimap2` | on the PATH | the reference screen's aligner (`--midori2`) |

### Resuming and rebuilding

Every stage is resumable: a rerun does only what is not done.
- A genome's results are in `WORK/done/<accession>.zip` (since 2026-11-10; `unzip -l` lists them, `unzip -p
  <file> done.json` prints one; a build before then, or `--done_folders`: the folder `WORK/done/<accession>/`).
  The file is written whole and renamed into place, so a killed job is redone whole, and a run again replaces
  the old results in one step. A WORK of folders needs nothing done to it: every stage reads both forms, and
  the process stage packs the folders (`--done_folders` keeps them).
- A genome run without a tool (tiara, barrnap) gets that step once the tool is there; one run without the rescue
  pass (`--no_rescue`, no `esl-translate`) is run again where it is made now (since 2026-11-08).
- A genome searched for fewer BUSCOs than the build calls (a run before format 4, or one with `--loci`) is run again.
- A fetch that stopped is taken up where it stopped. A source is downloaded again only where its version changed.
- The published rRNA reads' annotation is kept in `WORK/published`.
- A done genome is run again where better gene models than its run took are there (since 2026-11-07): the first of
  NCBI's, VEuPathDB's, Ensembl's and TOGA2's that its sources' indexes name for its assembly and that was not found
  to have none, where it comes before the one its run took (`done.json`'s `annotation` and `annotation_none`; a run
  before 2026-11-07 took NCBI's or none). The fetch stage fetches that annotation (and the genome again, where the
  prune deleted it); the process stage runs the genome again with it, its metadata, rRNA and held-out calls kept. This catches a genome run
  before an index named its assembly, before `--veupathdb_key` was given, or before its annotation was fetched.
  The fetch stage also fetches the annotation of every genome the process stage will run, whatever its done folder
  holds (since 2026-11-16: a done genome of an older genome record, still on disk, kept its old `annotation.tsv`
  until its rerun, so none was fetched and it was run again without its gene models; the next fetch and process
  runs mend such a genome by the rule above).
- A species whose genome changed since the last plan (`WORK/genome_set.tsv`: TOGA2's assembly in its place; NCBI's
  newer assembly or version, after `--refresh`) gets the new one fetched and run; the old file (and its annotation)
  is deleted once the new one is done (`WORK/superseded.tsv`), its done folder kept.
- A done genome of an older genome record than the build's is run again (since 2026-11-09; the fetch stage fetches
  it again where the prune deleted it). The genome record (`genomes.GENOME_RECORD`, `done.json`'s `genome_record`)
  names what made a genome's calls: it is raised only where a change to Eukore's calls should not be mixed with older
  runs' in one package, not at every version (1: runs before 2026-11-09; 2: the coding sequences checked and recovered,
  a Duplicated locus' other copies kept for the choice by lineage: [methods.md](methods.md#checks-and-choices-format-6-since-2026-11-09)).
  `--reversion` stamps every done genome of an older record with the build's instead and keeps its calls, so that
  a build whose genomes were run by an earlier Eukore goes on without running them again: their copies keep the best
  HMM score's choice and their coding sequences unchecked (the package stage still checks each one's protein for
  stops and its lineage across species). Its `done.json` notes `reversioned` (the record it had, when, by which
  Eukore). The package stage says how many genomes are of an older record; `genomes.tsv`'s `genome_record` says each
  one's.

On a build begun before 2026-11-09 (every done genome of record 1), run the next stage with `--reversion` once to keep
its genomes' calls, or without it to run them all again with the checked coding sequences and the alternates:

```bash
python3 eukore_build.py --build_dir WORK --out OUT --stage process --reversion -t 120 -j 30 --memory_gb 200
```

`--refresh` (with the fetch stage, or `all`) fetches again what chooses the genomes and their gene models: NCBI's
assembly tables, its FCS-GX and ANI reports, and Ensembl's, VEuPathDB's and TOGA2's indexes (each old one kept where
its download fails). The next plan then takes NCBI's newer assemblies, and the rules above fetch and run what changed.
Without it, these sources stay as first fetched; the taxdump is fetched again whenever NCBI's is newer (since
2026-11-16), with or without `--refresh`.

#### When a step runs again: the steps' versions

A kept result is taken by a later run where what it was made from is the same: its inputs (the sources' files, the
genome, the models, the options) and the version of the step that made it. Eukore's code itself is never compared:
an edit to it, a new Eukore, runs nothing again by itself (since 2026-11-19; until then the process stage's
`WORK/process.nothing_left` held a digest of every module's text, so that any edit, a comment's too, sent a SLURM
array's tasks through the plan again).

Each step that keeps a result has a version, `MAJOR.MINOR`, in one place: `eukore/versions.py` (`STEPS`, each step's
history beside it). Its kept results hold the MAJOR that made them (in `done.json`, in their key or in their file's
name); a run makes again those of another MAJOR.
- A change to a step's code that leaves its results as they were (a crash or its speed fixed, a message, a refactor)
  raises its MINOR: nothing is run again.
- A change that changes its results (another call, rule, threshold, column) raises its MAJOR, the MINOR back to 0:
  the next run makes every kept result of the step again (a genome's unless `--reversion`), so that a package never
  mixes the results of two MAJORs.

The build's banner names every step's version (`steps`), and the package's `manifest.json` keeps them (`steps`). Where
a step's key holds the values of its rules (RefSeq's parsing rules, the marker set's recipe, the rRNA joins' limits,
the organelle searches' thresholds), a changed value makes its results again as a raised MAJOR would.

| step | version | its kept results, where the MAJOR is |
|---|---|---|
| `genome` | 4.0 | a genome's run: `done.json`'s `genome_record` (`genomes.GENOME_RECORD`; `--reversion` above) |
| `process_plan` | 2.0 | which genomes and passes a process run takes: `WORK/process.nothing_left` holds every step's MAJOR |
| `protein_rows` | 1.0 | a locus' proteins' hmmalign rows, `WORK/align/<locus>.<HMM's MD5>` |
| `qc_search`, `qc_cmsearch`, `qc_cmalign`, `qc_window_screen` | 1.0 | the checks' kept search parts in `WORK/qc/`: in their key |
| `qc_uchime` | 2.0 | the kept UCHIME parts: in their key |
| `ssu_models`, `ssu_regions` | 1.0 | the 18S' model calls and variable regions, `WORK/cmalign/models.*`, `ssu.*`, `unaligned.*` |
| `rrna_audit` | 2.0 | a read's audit of its ends and flanks, in the regions caches' lines |
| `rrna_join` | 1.0 | the 18S of joined pieces extracted again, `WORK/rrna/joined.*` |
| `published_regions` | 4.0 | the published reads' regions, `WORK/published/regions.4.tsv` |
| `markers` | 1.0 | Eukore's own marker set, `SOURCES/eukore_markers/` (its state's `recipe`) |
| `organelle` | 5.0 | RefSeq's parsed organelle genes, `WORK/organelle/refseq_*`, and each assembly's search |
| `organelle_candidates`, `organelle_one` | 1.0 | an assembly's search of its candidate contigs, and of one organelle a molecule |
| `midori2_choice` | 1.0 | the MIDORI2 records screened, `WORK/reference_screen/<key>/chosen.tsv` (in the key) |
| `reference_screen` | 2.0 | the screen's result, `WORK/reference_screen/<key>/`, its key also RefSeq's release and the `organelle` MAJOR (since 2026-12-23) |
| `prokaryote_screen_index` | 2.0 | the prokaryote screen's index of GTDB's sketches, `SOURCES/prokaryote_screen/` (its `state.json`'s `version`) |
| `prokaryote_contigs` | 1.0 | each sketch genome's contig screen by the k-mer rule, `WORK/prokaryote_contigs/<accession>.tsv` (in its key) |
| `prokaryote_markers_reference` | 1.0 | the marker screen's DIAMOND reference, `SOURCES/prokaryote_screen/markers.dmnd` (its `markers.json`'s `version`; since 2026-12-20) |
| `prokaryote_markers` | 1.0 | each sketch genome's DIAMOND hits of the marker screen, `WORK/prokaryote_markers/<accession>.tsv` (in its key; the rule is applied as they are read: a change to it searches nothing again; since 2026-12-20) |

A step that had no version before 2026-11-19 (`protein_rows`, `ssu_models`, `ssu_regions`) takes its MAJOR into
its files' names from 2 on (`.v2`), so that its results kept until then stay good at 1. The steps whose results are
kept only by their file being there (a done genome's metadata, sketch, FCS-GX table, gene models' comparison and
backfilled steps, the rRNA donors, the release's downloads) have no version yet: none is made again but by deleting it.

### What a build leaves

| path | |
|---|---|
| `OUT/Eukore_<version>/` | the package ([FORMAT.md](FORMAT.md)), with its `benchmarks/` ([benchmarks.md](benchmarks.md)); its `manifest.json` is written last, so a folder without one is unfinished |
| `OUT/release/` | since 2026-11-09, the package's release, laid out as Eukore's website (`website/`) is, so that `rsync -a OUT/release/ <site>/` publishes it: `data/stats.json` (species by genome source and supergroup, the marker categories, the headline benchmarks), `data/taxonomy.json` (the species as a tree, each taxon's counts), `data/downloads.json`; `downloads/Eukore_<version>/`: the package's core (`Eukore_<version>_core.tar.gz`: the manifest, species and genome tables, taxonomy, metadata, benchmarks, organelle molecules), the marker genes with introns (`_marker_genes.tar.gz`) and without (`_marker_cds.tar.gz`: coding sequences, proteins), the rDNA and organelle markers (`_rrna_organelle.tar.gz`), the genomes' sourmash sketches as one collection (`_sketches.zip`), since 2026-11-19 protal's genome sketch (`_protal_sketch.bin`, where the build made one), each metadata table alone (`_species.tsv.gz`, `_genomes.tsv.gz`, `_assembly.tsv.gz`, ...) and `MD5SUMS`. A bundle's files sit under `Eukore_<version>/` as in the package. Since 2026-11-17 each package file is in one bundle alone (the core and the parts unpacked side by side are the package), and the sketches (sourmash's and protal's) and BGZF tables are hard links to the package's own files: OUT holds the package once and its bundles once (until then a complete package's tar beside the parts, and the sketches written again: the package three times). A rerun keeps the downloads of the same package (its manifest's MD5). `--stage release` writes it again; `--no_release`, none |
| `OUT/genomes/` | the genomes kept after the prune (`<accession>.fna.gz`, as NCBI serves them; `manifest.tsv` lists kept and deleted). `genomes.tsv`'s `local` column names them |
| `WORK/sources/` (or `--sources`) | the sources, with their versions and checks (`source.json`, `labels.json`, ...) |
| `WORK/done/<accession>.zip` (`WORK/done/<accession>/` before 2026-11-10 and with `--done_folders`) | each genome's calls (`loci.tsv`, `copies.fna`, `features.tsv`), windows, rRNA (`rrna.tsv`), FCS-GX's ranges; for a species of BUSCO's dataset, its calls made without its own proteins (`held_out.tsv`, the OrthoDB benchmark's) |
| `WORK/organelle/`, `WORK/published/` | the organelle genes' searches; the published rRNA reads' annotation |
| `WORK/prokaryote_contigs/`, `WORK/prokaryote_markers/` | with `--protal`: each sketch genome's contig screen by the k-mer rule (since 2026-12-09) and its DIAMOND hits of the marker screen (since 2026-12-20) |
| `WORK/protal_sketch/` | since 2026-11-19, with `--protal`: protal's genome sketch (`protal_sketch.bin`), the genome table and gene positions it was made from (`genomes.tsv`, `gene_positions.tsv`), its key (`key.json`) and protal's output (`sketch.log`); a rerun reuses it where the key is the same, or where the genomes it was made from have been pruned since (said stale). Since 2026-12-09, with `--protal_job`, `job/`: the package stage's request to the sketch job (`request.json`), the job's id (`job.json`) and its end (`end.json`) |

### The evaluation bundle

Since 2026-11-12 the package stage ends by writing `OUT/Eukore_<version>_evaluation.tar.gz` (tens of MB), before the
release. It holds what it takes to judge the run away from the cluster: the run report (below), the package's
`manifest.json`, `species.tsv`, `genomes.tsv`, `busco/loci.tsv`, `intraspecific/barcode_gap.tsv` and its `benchmarks/`
tables, `WORK`'s `failed.tsv`, `genome_set.tsv` and `superseded.tsv`, and the logs `EUKORE_LOGS` names (colon-separated;
`tools/eukore.sh`'s final job gives its own two), the last 20 MB of each. Copy it into `local/` of a checkout to have
the run looked at. A failure to write it is said and never stops the build.

### How a run went

```bash
python3 -m eukore.run_report --work WORK --package OUT/Eukore_2026.11 --genomes OUT/genomes -t 16 --out run_report.md
```

`eukore/run_report.py` (since 2026-11-11; `tools/run_report.py` until 2026-11-12) reads a build's work folder, and the
package where given, and writes one Markdown report. The package stage writes it into its evaluation bundle (below). It changes nothing in either. Its findings come first, most severe first, each with what to do. The
tables follow:

- **The plan's genomes** (`WORK/genome_set.tsv`), each counted as done, failed (a note in `WORK/failed/`), killed (a
  stale claim or a partial done folder), running (a live claim), not fetched (with `--genomes`: no genome file there)
  or never tried. Each count is split by the accession's kind (an NCBI assembly, a transcriptome, records alone) and,
  with `--package`, by supergroup.
- **The failures' reasons**, counted with their paths left out, by host and by SLURM job. A single node with most of
  the failures is named.
- **The done genomes' checks** from their `done.json`: `rrna_failed`, `metadata_failed`, tiara failed, an older genome
  record. Also their BUSCO completeness, with the poorest listed, and the slowest runs.
- **The WORK's free space.**
- **The package's benchmarks** (`benchmarks/summary.json`): those left out, supergroups with poor completeness, the
  OrthoDB verdicts (the held-out ones too), markers with a poor barcode gap.
- **The package's tables:** supergroups mostly of rRNA alone (`composition.tsv`), the copies' confidence and its
  reasons by supergroup (`flags.tsv`), and the poorest and most duplicated genomes (`completeness.tsv`).

Its thresholds are the constants at the top of the script.

### Checking and reading a package

```bash
python3 -c "from eukore import package; print(package.check('OUT/Eukore_2026.11', deep=True) or 'whole')"
```

`check` compares every file with the manifest's size (and, with `deep`, its MD5), and says what is missing or
changed. The tables are plain TSV ([FORMAT.md](FORMAT.md)):

```python
from eukore import package, ncbi
pkg = "OUT/Eukore_2026.11"
species = package.read_table(pkg, "species.tsv")       # taxid, lineages in NCBI, PR2, EUKARYOME, KSGP, ...
copies = package.read_table(pkg, "busco/copies.tsv")   # each BUSCO copy's call, checks and confidence
loci = package.read_table(pkg, "busco/loci.tsv")       # each BUSCO's call rates, to choose loci by
seqs = package.read_copies(pkg, "10248812at2759")      # {accession: the copy, introns and all}
tax = ncbi.Ncbi(f"{pkg}/taxonomy")                     # the NCBI taxonomy the package was built on
```

A reader that is not Eukore's own (protal's) reads the tables by their header, so that new columns do not break it.

### Into protal

protal's database build converts a package into a GTDB release folder's eukaryote files:

```bash
python3 scripts/download_ref_data.py ... --eukdb OUT/Eukore_2026.11 [--eukdb_loci TABLE]
```

It takes protal's 30 BUSCOs (`--eukdb_loci` others), names the species by its KSGP and masks and fits the copies.
Since 2026-11-19 a package built with `--protal` holds `metadata/protal_sketch.bin`, protal's genome sketch of its
species, keyed by `genomes.tsv`'s accessions, which protal's database build merges into its own sketch (a subset: its
smallest hashes), so that the eukaryote genomes are read once per Eukore release.
Since 2026-11-28 (format 8) the package also says which copies are a bacterium's (`busco/copies.tsv`'s `prokaryote`,
`low`; `prokaryote_screen.tsv`) and which species pairs are near-identical, with which to keep
(`metadata/species_pairs.tsv`); a package of format 7, protal's sketch missing, is given all three in place by
`--stage amend` (`tools/eukore.sh amend`), which re-fetches the genomes the prune deleted for the sketch. A rebuild
on the same WORK (`tools/eukore.sh final`, `--protal` in `FINAL_OPTS`) makes them too, with every change to the
package since its build, and runs no done genome again where the genome step's version is the same
([the steps' versions](#when-a-step-runs-again-the-steps-versions)); it fetches the sketch's pruned genomes first.
protal's `docs/databases.md` describes it.
