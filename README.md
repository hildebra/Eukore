<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/eukore_logo_dark.png">
    <img src="docs/logo/eukore_logo.png" alt="Eukore" width="360">
  </picture>
</p>

<p align="center">
  <b>A checked, complete reference of eukaryote marker genes, built from every eukaryote genome NCBI holds.</b><br>
  BUSCO genes with all their introns, their CDS and proteins · nine classic phylogenetic markers · whole rDNA operons
  and EUKARYOME's 18S, audited · 15 organelle barcode genes, with MIDORI2's screened COX1, CYTB and 12S · in-silico
  PCR of 18 barcode primer pairs · introns, genetic codes, duplication · NCBI's and EUKARYOME's taxonomy on every
  record, five more references' lineages and GBIF, Open Tree, WoRMS, UNITE, BOLD ids · a barcode gap · assembly metadata
</p>

<p align="center">
  <a href="#what-is-in-eukore">Contents</a> ·
  <a href="#where-to-find-it">Find it</a> ·
  <a href="#get-eukore">Get it</a> ·
  <a href="#use-a-package">Use it</a> ·
  <a href="#build-eukore">Build it</a> ·
  <a href="#benchmarks">Benchmarks</a> ·
  <a href="#documentation">Docs</a>
</p>

---

Eukore is two things:
- **a database**: for each eukaryote species with a genome at NCBI, its genes of BUSCO's 129 near-universal
  eukaryote orthologs and of nine classic markers, its rDNA operons and its organelle genes; beside them the published
  18S and operon reads of EUKARYOME and ROD and, for species without a genome, the mitochondrial barcode genes of
  RefSeq and MIDORI2. Each sequence is complete, carries its NCBI and its EUKARYOME lineage, is checked across
  species and given a confidence tier;
- **the software that builds it** (this repository): from NCBI's assemblies to a versioned, self-describing package,
  resumable on a cluster, with benchmarks measured on every build.

It is made for tools that detect and profile eukaryotes in metagenomes (protal reads it as its only source of
eukaryote marker genes, rRNA and names), and for anyone needing clean eukaryote marker genes: phylogenetics, primer
design, barcoding, contamination screens. Eukore's version is 0.2.13 (package format 10); it was named EUKDB until
2026-11-06.

<p align="center">
  <img src="docs/figures/overview_slide.png" alt="Eukore at a glance: 25 sources, the build's three stages, the package's parts" width="860">
</p>

## What Eukore holds, and what it leaves out

**Capabilities.** One package gives a user, per species: nuclear protein-coding markers that tell congeners apart
(129 BUSCOs, 9 classic markers; gene, CDS and protein), the rRNA that amplicon studies use (18S with V1-V9, ITS,
28S), the organelle barcodes (COI, CYTB, 12S, 16S, rbcL, matK, ...), which primer pairs amplify it, its names in
seven taxonomies, and how far each sequence can be trusted.

**Taken in** (Eukore 0.2.9, format 9):
- **Genomes**: one assembly per NCBI species of GenBank's six eukaryote divisions (fungi, protists, plants,
  invertebrates, vertebrates), the best by NCBI's flags, its FCS-GX and ANI reports, RefSeq status, level and
  contiguity; TOGA2's vertebrate assemblies NCBI lacks; for a species without a genome, its INSDC transcriptome (TSA,
  10 Mb or more) or EukProt's records. The build of 2026-11-17 (Eukore 0.2.7) ran 33,460 species: 28,736 NCBI
  assemblies, 4,606 transcriptomes, 67 TOGA2 assemblies, 51 EukProt records.
- **Nuclear genes**: every BUSCO of eukaryota_odb12 and Eukore's nine own loci (RPB1, RPB2, EF-2, EF-1α, β-tubulin,
  actin, HSP90, GAPDH, H3), called by Eukore; a genome's own annotation (NCBI, VEuPathDB, Ensembl, TOGA2) gives the
  gene model where the HMM confirms it.
- **rRNA**: every genome's 18S and rDNA units (a transcriptome's too; an 18S from the species' next assembly where
  its genome holds none); as published records EUKARYOME 2.1's long reads and SSU set and ROD 1.2's operons, labelled
  down to the rank their label reaches.
- **Organelle genes**: of every species with a RefSeq organelle genome (with or without a nuclear genome), else of
  its assembly's organelle molecules; EUKARYOME's mitochondrial, plastid and nucleomorph SSU; and, one record a
  species without a RefSeq mitochondrial genome, MIDORI2's mitochondrial SSU (12S), COX1 and CYTB (COX1 of 213,812
  species, CYTB of 50,844, SSU of 56,311 on MIDORI2 GB273).
- **Names**: NCBI's taxonomy and EUKARYOME's as one tree, on every species, record and gene; each species' lineage
  in PR2, KSGP, SILVA, UNITE and MIDORI2 and its ids elsewhere.

**Left out:**
- an assembly NCBI flags (contaminated, unverified source organism, misassembled, chimeric, low quality), one FCS-GX
  finds mostly another organism's or that fails NCBI's ANI check, where the species has a better one; assemblies
  under 2 Mb or under 30% of the species' typical size; NCBI's placeholder species (`sp.`, uncultured);
- crossed species, from every source (since 2026-12-09; until then NCBI's crosses alone): crosses of two species
  ("Bos indicus x Bos taurus", TOGA2's), fusants ("Saccharomyces cerevisiae/Schizosaccharomyces pombe fusant"),
  hybrid cultivars and rootstocks, and names of two species joined by "/" ("Leishmania cf. guyanensis/panamensis"):
  their genomes, transcriptomes, rRNA records and organelle genes. A named hybrid species ("Fragaria x ananassa")
  stays (`metadata/species_dropped.tsv`);
- as a species of its own, an isolate-named species ("Saccharomyces sp. M14") whose genome is a named species' of its
  genus (95% ANI): its genome is that species' further genome (`metadata/species_merges.tsv`, since 2026-11-20);
- an isolate-named species whose copies are another species' (98% alike or more at the median over 64 shared loci or
  more; since 2026-12-09): dropped where its twin is a named species the merge above did not merge it into; of
  isolates twinned only with each other (Blastocystis' subtype isolates), the best genome's kept
  (`metadata/species_dropped.tsv`, with the twin; `--keep_isolate_twins` keeps them);
- the BUSCO copies of a genome that is a part of one, holds under half its clade's expected BUSCOs, or is the
  flagged only assembly of its species (the species stays, with its rRNA and organelle genes;
  `--keep_poor_genomes` keeps the copies, `low`). A clade below a group whose reference genomes hold under half of
  the group's expected BUSCOs has its own set since 2026-12-09 (Fornicata: Giardia's genomes were all left out
  against Metamonada's set);
- the sequences of PR2, KSGP and SILVA: their records are linked to Eukore's by accession and their lineages given,
  never taken; EUKARYOME's reads of compromised quality, its bacterial and archaeal SSU and pseudogenes;
- of a published read, what the audit finds is not its rRNA: vectors, adapters, barcodes, telomere repeats, DNA
  beside the gene, a chimera's foreign part;
- of MIDORI2, the records its screen calls another organism's gene, a chimera or another gene, those outside the
  gene's length, with over 0.5% ambiguous bases or without a reading frame (NUMTs), and its 16S (lrRNA) file;
- the rRNA of an assembly's mitochondrion and plastid molecules among the nuclear records (a mitochondrial SSU is not
  an 18S); prokaryote and virus species;
- among the rRNA records, since 2026-11-19, an SSU that Rfam's bacterial or archaeal model scores best (a
  contaminant's 16S on another contig, a symbiont's in a transcriptome, an organelle's on a contig not titled so):
  set apart in `rrna/prokaryote_ssu.tsv` and `.fna.gz`, no species' record. Until then they stayed among the
  records, `low`, and in the benchmark of 2026-11-18 they took every bacterial read the 2026-11-17 build's rRNA
  records placed (73 records, 72 of them from 61 eukaryote assemblies and transcriptomes).

**Flagged, never silently dropped**: everything else. A fragment, a copy at a contig's end, a sequence shared with
another clade or a contaminant's copy stays in the package with its tier (`high`, `unverified`, `medium`, `low`) and
the reasons for it.

## What is in Eukore

| | per species | from | complete as |
|---|---|---|---|
| **BUSCO genes** | each of the 129 BUSCOs of eukaryota_odb12 called in its genome, with its exons and introns; their coding sequences and proteins | NCBI's best assembly of the species (else an INSDC transcriptome), called by Eukore (miniprot, then BUSCO's HMMs; a rescue pass for divergent genomes; a gene split across a skim's contigs joined) | the gene from first to last codon, introns and all, uncut and unmasked |
| **classic markers** | RPB1, RPB2, EF-2, EF-1α (TEF1), β-tubulin, actin, HSP90, GAPDH, histone H3: none is a BUSCO; Eukore's own loci, called as the BUSCOs are | KOfam's profiles of each ortholog, its paralogs' as decoys; Swiss-Prot's and NCBI's proteins | as the BUSCO genes (`markers/`) |
| **genetics** | each intron's phase, splice sites, U12 look and site on the gene's HMM; the genome's genetic code checked; its duplicated BUSCOs (haplotypes or a whole-genome duplication) | hmmalign on BUSCO's HMMs; vsearch | `busco/introns.tsv`, `intron_sites.tsv`, `genomes.tsv` |
| **rDNA operons** | its 18S spans and whole units (18S, ITS1, 5.8S, ITS2, 28S, an inline 5S); the 18S's V1-V9; in-silico PCR of 10 amplicon primer pairs | its assembly (barrnap, ITSx), else its next assembly's 18S; EUKARYOME's long reads and SSU set (labelled above species too; format 7) and ROD's operons, each audited as KSGP audits its records (vectors, flanks, chimeras); Infernal on Rfam's SSU models | from the 18S's start to the 28S's end |
| **organelle genes** | mitochondrial and plastid SSU, LSU, 5S rRNA; mitochondrial COX1, COX3, CYTB, nad1, nad5, atp6; plastid rbcL, matK, tufA, psbA, ycf1 and the trnH-psbA spacer; their proteins by the organelle's code, checks and confidence, barcode primers' PCR | RefSeq's organelle genomes (of every species with one), else its assembly's organelle molecules (kept whole too); EUKARYOME's organelle SSU; MIDORI2's screened mitochondrial SSU, COX1 and CYTB of species without a RefSeq mitochondrial genome | the gene with its introns (MIDORI2's: the record as published, on the gene's strand) |
| **assembly metadata** | its genome's size, contiguity, gaps, GC and its spread, soft-masking, CpG, duplicates, telomeres, organelle molecules, tetranucleotides, a sourmash sketch; NCBI's own summary | measured while the genome is on disk, before the build deletes it | in the package's `metadata/` |
| **taxonomy** | NCBI's lineage (and with its empty ranks filled), supergroup (Obazoa, TSAR, ...) and group; its complete EUKARYOME lineage in one EUKARYOME tree free of homonyms, as every record's and organelle gene's (format 7); its lineage in PR2, KSGP, SILVA, UNITE and MIDORI2; each rRNA record's PR2 and KSGP records (`taxonomy/links.tsv`); its Open Tree, GBIF, WoRMS, IRMNG, UNITE SH (and BOLD BIN) ids; its genome's type material | NCBI's taxdump, cut to the package; EUKARYOME 2.1's classification | tied to no GTDB release |
| **barcode gap** | for a panel of 133 well-sampled species, each marker's variation within the species beside its distance to the nearest other species | up to 3 further assemblies of each (other strains) | `intraspecific/` |
| **checks** | per copy and record: own-species agreement (the owner of a sequence two clades' genomes share told), 99% collapses, length outliers, contig ends, assembly gaps, coding sequences against the proteins confirmed, a prokaryote screen of each copy's contig against GTDB's genomes (format 8), tiara's and FCS-GX's contamination screens, an rRNA chimera screen, each 18S a nucleus', the published reads' audit, MIDORI2's reference screen; a `high`/`unverified`/`medium`/`low` tier with its reasons; per genome a tier (`genome`, `draft`, `transcriptome`, `poor`, `partial`, `contaminated`) by its clade's expected BUSCOs | Eukore's checks across species | flagged, never silently dropped |
| **benchmarks** | completeness, agreement with OrthoDB's gene models, marker resolution, rRNA completeness, naming, primer coverage, the barcode gap, run time | measured by each build | in the package's `benchmarks/` |

A species is in the package by its genome (`species.tsv`'s `source`: an NCBI or TOGA2 assembly, `tsa` a
transcriptome, EukProt's records), by rRNA records alone, or by organelle genes alone (`organelle`). The first full
build (format 6) held 47,479 species, 33,664 of them with a genome; the build of 2026-11-17 (format 7: EUKARYOME's
published 18S, MIDORI2's genes) lists 328,262: 33,460 with a genome (235 of them without a record: nothing the genome
gave was kept), 50,667 by rRNA records alone and 244,135 by organelle genes alone, most of those a mitochondrial
barcode gene.

A package is plain TSV and gzipped FASTA with a `manifest.json` of checksums; its format is
[docs/FORMAT.md](docs/FORMAT.md) (format 10). Every `.gz` file is BGZF (blocked gzip, since 2026-11-09): any gzip
reader reads it, `bgzip -d -@` decompresses it on many threads.

```
Eukore_2026.11/
├── manifest.json            versions, inputs, counts, every file's size and MD5 (written last)
├── species.tsv              one row per species: its source, supergroup, group, NCBI and six references' lineages
├── crossrefs.tsv            each species' ids: Open Tree, GBIF, WoRMS, IRMNG, UNITE SH, BOLD BIN
├── genomes.tsv              the species' genomes: accession, tier, quality flags, rRNA copies, genetic code, duplication
├── copy_numbers.tsv.gz      each genome's copies of every locus, rRNA gene and unit, organelle molecule and gene
├── reference_screen.tsv     MIDORI2's records the screen dropped, cut or left for review
├── taxonomy/                NCBI's taxonomy, cut to the package (nodes with nuclear and organelle codes, names);
│                            EUKARYOME's as one tree (eukaryome.tsv); PR2's and KSGP's records linked (links.tsv)
├── busco/                   loci.tsv (call rates per BUSCO), copies.tsv (calls, checks, confidence),
│                            features.tsv, introns.tsv, intron_sites.tsv, copies/, cds/, proteins/<locus>.*.gz
├── markers/                 Eukore's nine own loci (RPB1, RPB2, EF-2, TEF1, ...), as busco/
├── rrna/                    records.tsv, records.fna.gz, audit.tsv (what was cut off the published reads, and why),
│                            regions.tsv (18S V1-V9), amplicons.tsv (in-silico PCR)
├── organelle/               genes.tsv, genes.fna.gz, cds.fna.gz, proteins.faa.gz, amplicons.tsv, molecules.fna.gz
├── intraspecific/           the panel's further assemblies' copies, barcode_gap.tsv
├── metadata/                assembly.tsv.gz, tetranucleotides.tsv.gz, sketches.zip, ncbi.tsv.gz, codons.tsv.gz
└── benchmarks/              the build's measures of the package
```

## Where to find it

What you may want, where it is in a package, and where it is described. The file-by-file description is
[docs/FORMAT.md](docs/FORMAT.md) ([every file](docs/FORMAT.md#every-file)); how each is made,
[docs/methods.md](docs/methods.md).

| you want | file | its columns / records | described in |
|---|---|---|---|
| **Marker genes** | | | |
| a BUSCO's copies, introns and all | `busco/copies/<locus>.fna.gz` | `>accession` | [FORMAT: busco/](docs/FORMAT.md#busco) |
| their coding sequences, proteins | `busco/cds/<locus>.fna.gz`, `busco/proteins/<locus>.faa.gz` | `>accession` | [FORMAT: busco/](docs/FORMAT.md#busco) |
| RPB1, RPB2, EF-2, EF-1α (TEF1), β-tubulin, actin, HSP90, GAPDH, histone H3: the classic phylogenetic markers BUSCO cannot hold | `markers/copies/`, `cds/`, `proteins/<locus>.*.gz`; `markers/copies.tsv` | as `busco/`'s | [FORMAT: markers/](docs/FORMAT.md#markers-format-5), [loci.md](docs/loci.md) |
| which BUSCOs a clade holds (to choose loci) | `busco/loci.tsv` | `call_rate`, `call_<group>` | [loci.md](docs/loci.md) |
| a copy's quality | `busco/copies.tsv` | `confidence`, `flags`, `own_species`, `same_as` | [FORMAT: busco/](docs/FORMAT.md#busco) |
| 18S, ITS, 28S of a species | `rrna/records.fna.gz`, `rrna/records.tsv` | `regions` (18S, ITS1, 5.8S, ITS2, 28S, 5S) | [FORMAT: rrna/](docs/FORMAT.md#rrna) |
| an 18S variable region (V4, V9, ...) | `rrna/regions.tsv` | `record`, `region`, `start`, `end`, `complete` | [FORMAT: rrna/](docs/FORMAT.md#rrna), [methods](docs/methods.md#18s-variable-regions-and-in-silico-pcr-since-2026-11-07) |
| COI, CYTB, 12S, 16S, nad1, nad5, atp6, COX3; rbcL, matK, psbA, ycf1, tufA, trnH-psbA | `organelle/genes.fna.gz`, `cds.fna.gz`, `proteins.faa.gz`; `organelle/genes.tsv` | `gene`, `name`, `confidence`, `flags` | [FORMAT: organelle/](docs/FORMAT.md#organelle) |
| **Primers and amplicons** | | | |
| whether a primer pair amplifies a species (V4, V9, ITS, D1-D2, COI, rbcL, matK, psbA-trnH, 12S, 16S) | `rrna/amplicons.tsv`, `organelle/amplicons.tsv` | `pair`, `amplifies`, mismatches, `length` | [FORMAT: rrna/](docs/FORMAT.md#rrna), primers: `data/primers.tsv` |
| a pair's coverage per group | `benchmarks/primers.tsv` | `pair`, `supergroup`, `share` | [benchmarks.md](docs/benchmarks.md) |
| **Genetics** | | | |
| introns: phase, splice sites, U12, conserved sites | `busco/introns.tsv`, `busco/intron_sites.tsv` | `phase`, `class`, `u12`, `site`, `share_<group>` | [FORMAT: busco/](docs/FORMAT.md#busco) |
| a genome's genetic code and its check | `genomes.tsv`; `metadata/codons.tsv.gz` | `gencode`, `gencode_check`, `best_table` | [FORMAT: genomes.tsv](docs/FORMAT.md#genomestsv) |
| organelle genetic codes | `taxonomy/nodes.tsv` | `mgcode`, `pgcode` | [FORMAT: taxonomy/](docs/FORMAT.md#taxonomy) |
| haplotypes in an assembly, a whole-genome duplication | `genomes.tsv`; `busco/copies.tsv` | `duplication`, `dup_identity_median`; `dup_identity` | [FORMAT: genomes.tsv](docs/FORMAT.md#genomestsv) |
| a genome's copy numbers: each locus, rRNA gene and unit, organelle molecule and gene (by reads where measured) | `copy_numbers.tsv.gz` | `set`, `element`, `copies`, `partial`, `basis` | [FORMAT: copy_numbers.tsv.gz](docs/FORMAT.md#copy_numberstsvgz-format-5) |
| how far a marker varies within a species | `intraspecific/barcode_gap.tsv` | `intra_min`, `inter_max`, `gap`, `resolved` | [FORMAT: intraspecific/](docs/FORMAT.md#intraspecific-format-5) |
| **Taxonomy and names** | | | |
| a species' supergroup (Obazoa, TSAR, ...) and group | `species.tsv` | `supergroup`, `group` | [FORMAT: species.tsv](docs/FORMAT.md#speciestsv), `data/supergroups.tsv` |
| its NCBI lineage, empty ranks filled | `species.tsv` | `ncbi_lineage`, `ncbi_lineage_filled` | [FORMAT: species.tsv](docs/FORMAT.md#speciestsv) |
| its name in PR2, EUKARYOME, KSGP, SILVA, UNITE, MIDORI2 | `species.tsv` | `pr2`, `eukaryome`, `ksgp`, `silva`, `unite`, `midori2` (and `_match`) | [FORMAT: species.tsv](docs/FORMAT.md#speciestsv) |
| its Open Tree, GBIF, WoRMS, IRMNG, Index Fungorum id; UNITE SH; BOLD BIN | `crossrefs.tsv` | `reference`, `id` | [FORMAT: crossrefs.tsv](docs/FORMAT.md#crossrefstsv-format-5) |
| whether its genome is from type material | `species.tsv`, `genomes.tsv` | `type_material` | [FORMAT: genomes.tsv](docs/FORMAT.md#genomestsv) |
| species known from a transcriptome alone | `species.tsv` | `source` = `tsa` | [methods](docs/methods.md#the-barcode-gap-and-transcriptomes-since-2026-11-07) |
| its EUKARYOME lineage, complete, and a record's (labelled above species too) | `species.tsv`, `rrna/records.tsv`, `organelle/genes.tsv`; `taxonomy/eukaryome.tsv` | `eukaryome`, `eukaryome_lineage`, `eukaryome_match`, `rank` | [FORMAT: taxonomy/](docs/FORMAT.md#taxonomy) |
| species known from organelle genes alone (a RefSeq organelle genome) | `species.tsv` | `source` = `organelle` | [FORMAT: organelle/](docs/FORMAT.md#organelle) |
| **Genomes** | | | |
| a genome's size, contiguity, GC, masking, telomeres, sketch | `metadata/assembly.tsv.gz`, `metadata/sketches.zip` | | [FORMAT: metadata/](docs/FORMAT.md#metadata) |
| the group or clade whose expected BUSCOs a genome's tier is measured against | `genomes.tsv` | `expected_clade`, `expected_loci`, `complete_expected`, `tier` | [FORMAT: genomes.tsv](docs/FORMAT.md#genomestsv) |
| **Species left out or grouped** | | | |
| species left out (crosses, fusants, hybrid cultivars; isolates that are another species' twins) and why | `metadata/species_dropped.tsv` | `reason`, `twin_name`, `median_identity` | [FORMAT: metadata/](docs/FORMAT.md#metadata) |
| species whose copies are near-identical, and which to keep | `metadata/species_pairs.tsv` | `median_identity`, `reason`, `keep_name` | [FORMAT: metadata/](docs/FORMAT.md#metadata) |
| groups of species a profiler (protal) may call as one, one kept name each; the package keeps each species | `metadata/species_groups.tsv` | `group`, `kept_name`, `role` | [FORMAT: metadata/](docs/FORMAT.md#metadata) |
| contigs of a genome that are a bacterium's or an archaeon's (left out of protal's sketch): GTDB holds their DNA, or their marker genes cluster in one GTDB order | `metadata/prokaryote_contigs.tsv` | `accession`, `contig`, `flagged`, `rule`, `marker_order`, `release` | [FORMAT: metadata/](docs/FORMAT.md#metadata) |
| which screens searched each genome of protal's sketch | `metadata/prokaryote_screened.tsv` | `accession`, `kmer_screen`, `marker_screen` | [FORMAT: metadata/](docs/FORMAT.md#metadata) |

## Get Eukore

**Prebuilt releases**: none is published yet. Two full builds of NCBI's genomes of 2026-11 were made and evaluated:
Eukore 0.2.4, format 6 (2026-11-14) and Eukore 0.2.7, format 7 (2026-11-17, the one the numbers here are of); the
fixes each led to are in this repository, and the release will be built from them. Until it is published, build it yourself (below): a trial of
seven clades took about an hour on 6 cores, the full reference needs a cluster.

A release is published on Eukore's website (`website/`, PHP; the [website's README](website/README.md)): its
statistics (species by genome source and supergroup, the taxonomy as a tree, the marker categories) and its
downloads: the complete package, the marker genes with or without introns, the rRNA and organelle markers, the
sourmash sketches and each metadata table, all BGZF. The package stage writes both into `OUT/release/` from the
package it built (`--stage release` again, `--no_release` none).

## Use a package

The tables are plain TSV, read by any tool. With Eukore's own reader:

```python
from eukore import package, ncbi
pkg = "Eukore_2026.11"
print(package.check(pkg, deep=True) or "whole")           # every file against the manifest's size and MD5

species = package.read_table(pkg, "species.tsv")           # taxid, supergroup, group, lineages in NCBI, PR2, ...
loci = package.read_table(pkg, "busco/loci.tsv")           # each BUSCO's call rates, to choose loci by
copies = package.read_table(pkg, "busco/copies.tsv")       # each copy's call, checks and confidence
seqs = package.read_copies(pkg, "10248812at2759")          # {accession: the copy, introns and all}
cds = package.read_copies(pkg, "10248812at2759", "cds")    # {accession: its coding sequence}; "proteins" too
introns = package.read_table(pkg, "busco/introns.tsv")     # each intron's phase, class, U12 look, HMM site
v4 = [r for r in package.read_table(pkg, "rrna/regions.tsv") if r["region"] == "V4"]  # where each 18S's V4 lies
pcr = package.read_table(pkg, "organelle/amplicons.tsv")   # which records each barcode primer pair amplifies
ids = package.read_table(pkg, "crossrefs.tsv")             # GBIF, Open Tree, WoRMS, UNITE SH, BOLD BIN ids
tax = ncbi.Ncbi(f"{pkg}/taxonomy")                         # the NCBI taxonomy the package was built on
code = tax.code_of(5911, "mito")                           # a taxon's nuclear, "mito" or "plastid" genetic code
```

A typical use keeps the `high` and `medium` copies of the BUSCOs it chooses (by `busco/loci.tsv`'s call rates in the
groups it cares about, `call_<group>`; [docs/loci.md](docs/loci.md)) and masks, cuts or renames them to its own needs. protal's
database build does this with its own reader (`download_ref_data.py --eukdb Eukore_2026.11`): the 30 BUSCOs of its
euk30, KSGP names, copies fitted into 16 kb. A reader other than Eukore's should read the tables by their header, so
that new columns do not break it.

## Build Eukore

Eukore runs on Linux (or WSL) with a conda-style package manager; its tools are bioconda's.

```bash
git clone https://github.com/hildebra/Eukore.git && cd Eukore
micromamba create -f envs/eukore.yaml && micromamba activate eukore
python3 -m unittest discover -s tests -t tests            # ~140 tests with stand-in tools, seconds
```

A **trial** builds a few clades on one machine (here *Saccharomyces*, taxid 4930); its manifest marks it partial:

```bash
python3 eukore_build.py --build_dir work --out out --groups fungi --species 4930 -t 8
```

The **full reference** is built in three stages, the first where the network is, the rest on compute nodes:

```bash
python3 eukore_build.py --build_dir WORK --out OUT --stage fetch             # sources and genomes (~6.5 TB, pruned as it goes)
python3 eukore_build.py --build_dir WORK --out OUT --stage process -t 64 \
    [--memory_gb 200] [--local_tmp /local/disk]                              # each genome's genes and rRNA
python3 eukore_build.py --build_dir WORK --out OUT --stage package -t 64 \
    [--fcs_gx_db /dev/shm/gxdb/all] [--tiara .../bin/tiara]                  # checks, rRNA, labels, package, benchmarks,
                                                                             # the release (OUT/release/)
```

Every stage is resumable: a rerun does only what is not done. Optional tools: tiara (the windows around each copy
classified) and NCBI's FCS-GX with its ~470 GB database (contamination screen). Installation, options, resources and
outputs are in [docs/building.md](docs/building.md).

### How it works

1. **Genome set.** Per NCBI species, its best assembly: NCBI's contamination, misassembly and ANI flags excluded,
   FCS-GX's contaminated assemblies demoted, then RefSeq reference, representative, assembly level, contiguity; a
   TOGA2 assembly or a transcriptome where NCBI has no genome.
2. **BUSCO and marker calls.** miniprot aligns the 30 proteins of BUSCO's dataset nearest to the genome (and its
   ancestral variants) with the genome's genetic code; hmmsearch confirms each region against all BUSCO HMMs at
   BUSCO's cutoffs; the best copy is kept whole, its exons and introns annotated. A locus still missing is searched
   by its HMM in the genome's ORFs (the rescue pass); a gene cut by a skim's contigs is joined; the genome's own
   annotation gives the model where the HMM confirms it; the coding sequence shipped is checked against the protein
   confirmed.
3. **rRNA.** barrnap finds each genome's rRNA genes and ITSx the ITS borders (with the lineage's profiles); whole
   units are kept uncut. EUKARYOME's long reads and SSU set and ROD's operons are labelled by NCBI taxid and by
   EUKARYOME's tree, annotated alike, and audited (ends, flanks, vectors, chimeras).
4. **Organelle genes** (rRNA and 12 protein-coding or spacer genes) from RefSeq's organelle genomes, else from the
   assembly's organelle molecules (nhmmer, miniprot, barrnap); MIDORI2's SSU, COX1 and CYTB, screened for misnamed
   and chimeric records, of the species RefSeq does not cover.
5. **Assembly metadata.** One pass over each genome while it is on disk (`eukore/metadata.py`), and a sourmash
   sketch: what a user needs of the genome once the build has deleted it.
6. **Checks across species.** Each copy against the same gene of every other species (own-species agreement,
   identical copies, length outliers), an rRNA part screen for chimeras, each 18S against Rfam's eukaryote and
   prokaryote SSU models, tiara and FCS-GX on each copy's 50 kb window; each copy and record gets a confidence tier
   with its reasons, each genome a tier by its clade's expected BUSCOs.
7. **Package and benchmarks**, the manifest written last; then the release (the website's data and downloads).

<p align="center">
  <img src="docs/figures/overview.png" alt="Eukore: the build from its sources to the package, and what the package holds" width="860">
</p>

The figure (`docs/figures/overview.py`) describes Eukore 0.2.7 (format 7); its genome numbers and the counts that
head panel b (`--package`) are those of the build of 2026-11-17 (Eukore_2026.11, format 7), the references' those of
2026-11. Drawn with a newer package (`--package`; since 2026-12-23) it says that package's species, counts and format,
and the parts formats 8 to 10 added. The figure at the top of this page is its short form (`--slide`, 16:9, for a
presentation).

Details, and what was checked on real genomes, are in [docs/methods.md](docs/methods.md).

## Benchmarks

Each build measures its package ([docs/benchmarks.md](docs/benchmarks.md)): BUSCO completeness per genome and
supergroup; its calls against OrthoDB's own gene models of the same species; how far each marker tells species apart
(the identity of each copy's nearest other species, by the rank they share); rRNA operon completeness; naming in
PR2, EUKARYOME and KSGP; run time. The comparisons with other references (EukDetect2, MetaPhlAn 4, PR2), the read
benchmark and every figure, Figure 1 among them, run on a finished package from [benchmarks/](benchmarks/README.md);
so does (since 2026-11-12) what describes the package as a resource: its breadth at every rank, the markers one species
links, Eukore beside the other databases as collections of records, the checks' shares, the tree of the BUSCO proteins
against NCBI's taxonomy, the identity that parts taxa, and the changes from one release to the next.

On the build of 2026-11-17 (Eukore_2026.11: Eukore 0.2.7, format 7; not a release: built without tiara, VEuPathDB's
annotations and KSGP 5.2, and before the fixes its evaluation led to):

| benchmark | figure |
|---|---|
| species; with a genome; with rRNA records alone; with organelle genes alone | 328,262; 33,460; 50,667; 244,135 |
| species with an rRNA record; a whole operon; an organelle gene | 79,581; 31,294; 297,379 |
| median complete BUSCOs per genome | 98.4% (77.6% of genomes at 90% or more) |
| BUSCOs OrthoDB has a gene model of, called | 99.2% of 87,652 (831 species) |
| of those called, OrthoDB's gene model (5-mers ≥ 90% both ways) | 91.9% |
| the same, called without the species' own proteins | 99.1% called, 82.8% of them OrthoDB's gene model |
| calls laid on their genome's annotation (8,225 genomes) | introns exact 92.4%; coding bases' recall 94.5%, precision 96.7% |
| BUSCO and marker copies; `high`, `unverified`, `medium`, `low` | 4,114,253; 61.6%, 4.4%, 33.9%, 0.1% |
| BUSCO copies under 99% identical to their nearest congener | 62.4% of 2,440,007 |
| 18S copies under 99% identical to their nearest congener | 30.6% of 45,999 |
| COX1 copies under 99% identical to their nearest congener | 84.6% of 171,050 |
| rRNA records; operons with a whole 28S | 5,102,572; 95.1% of 2,645,832 |
| genome run (BUSCOs, rRNA), median | 1.1 min, 3 min per Gb of genome |

<p align="center">
  <img src="docs/benchmarks/figures/completeness.png" alt="BUSCO completeness per supergroup" width="860"><br>
  <img src="docs/benchmarks/figures/resolution.png" alt="Identity of each copy's nearest other species, by shared rank" width="860">
</p>

Among congeners the BUSCO genes tell species apart where the 18S cannot (62% of copies under 99% to their nearest
congener, against 31% of 18S). Completeness is uneven: animals, plants and fungi have a median of 97-99% of the
129 BUSCOs, Alveolata, Discoba and Metamonada 45-67%, where many of these genes are lost or too diverged for the
dataset's proteins to find; genomes are therefore judged by their clade's expected BUSCOs (`genomes.tsv`'s `tier`).
The two figures are that build's. All figures, what they show, and what was counted again on 2026-12-23:
[docs/benchmarks.md](docs/benchmarks.md#the-figures-here).

The comparisons and the read benchmark, run on that finished package on 18 November 2026
([benchmarks/](benchmarks/README.md); 10 other databases beside Eukore, simulated reads of 48 test genomes):

| benchmark | figure |
|---|---|
| genera, families, orders, classes, phyla with a BUSCO gene, of NCBI's with a genome (a genome of each was read) | 13,229 of 14,322; 3,695 of 3,945; 960 of 1,013; 260 of 274; 69 of 73 |
| species in Eukore and in none of the 10 other databases | 14,600 to 14,900 (15,384 as counted then, by EUKARYOME's long reads alone) |
| species with a genome's 18S named in none of PR2, SILVA, KSGP, EUKARYOME | 17,424 of 27,213 |
| the same: ITS in none of UNITE, EUKARYOME; operon in none of ROD, EUKARYOME; mitochondrial genes in no MIDORI2 | 15,015 of 22,901; 16,231 of 22,923; 4,706 of 10,581 |
| species another database holds that Eukore holds no record of (`missing.tsv`) | UNITE 36,427 of 58,038 (20,072 plants', 15,934 fungi's ITS); MIDORI2 14,600 of 295,550; PR2 843; KSGP 772; SILVA 650; EUKARYOME 119; EukDetect2 62 (placeholders such as *Piromyces* sp.) |
| other databases' records agreeing with Eukore's genomes | EUKARYOME 171,756 of 553,680 (2,062 another species'); MIDORI2 907,235 of 912,289 (4,412); PR2 31,020 of 38,615 (3,208 another species', 3,063 unlike: too many, some of them undecided by the code since 2026-12-23) |
| genomes NCBI or its reports flag; genetic codes that differ from NCBI's | 8.5%; 15 of 33,409 |
| NCBI's taxa that are one branch of the BUSCO tree (17,512 genomes) | genus 82.3%, family 76.3%, order 69.2%, class 72.4%, phylum 57.6% |
| reads, species in the reference: species recall; precision (EukDetect2's) | 44.7%; 98.5% (20.9%; 91.3%) |
| reads, species held out: genus recall; precision (EukDetect2's) | 56.8%; 97.1% (9.5%; 97.9%) |
| detection F1 at 1,000, 5,000, 20,000 reads: species; genus held out | Eukore 0.54, 0.37, 0.25; 0.52, 0.57, 0.40. EukDetect2 0.66, 0.54, 0.35; 0.41, 0.51, 0.51 |
| bacterial and archaeal reads placed in a eukaryote phylum, per million | Eukore 2,031; PR2, SILVA 44; EukDetect2, MetaPhlAn 4, UNITE 0 |

<p align="center">
  <img src="docs/benchmarks/figures/Fig1.png" alt="Figure 1: species per supergroup beside the other references; calls by distance to BUSCO's dataset; species told apart by marker; detection by depth" width="860">
</p>

The build read a genome of every genus, family, order, class and phylum NCBI has one of, and Eukore holds a BUSCO gene
of 92-95% of them; it holds a record of 328,027 species against the next largest database's 295,550 (MIDORI2). The
reads are simulated from Eukore's own loci, so the other references, which
hold other genes, are measured on ground that is not theirs: Eukore places 45% of its test genomes' marker reads at
the right species (EukDetect2 21%), but detects a sample's species less well than EukDetect2 (F1 0.54 against 0.66 at
1,000 reads, 0.25 against 0.35 at 20,000: more false species, 243 against 103 in 48 samples at 20,000 reads) and its
genus better when the species is held out at 1,000 and 5,000 reads. Its weak point in these reads is the rRNA:
bacterial and archaeal reads reach 2,031 per million in a eukaryote phylum, and every one of the 441 that Eukore's
rRNA records took (of 452 placed; the other 11 hit BUSCO copies) hit a record the package itself flags
`ssu_prokaryote` (a bacterium's or an organelle's SSU, found in a eukaryote's assembly) with low confidence: a
reference of the records of confidence medium or better would place 11 of 160,000 (69 per million, PR2's and SILVA's
44). Three of the 48 test genomes had no marker reads (contaminated or poor assemblies, whose copies the package
leaves out), and the host's reads (human chromosome 21: 5.9% placed, nearly all at the phylum, in the
BUSCO copies' introns: the exons-only reference places a tenth of them) are scored apart from the background. That
run's references held every record; since then the read benchmark leaves out the records of confidence `low` (the
package's typical use; `--read_low` keeps them), so its next numbers will differ from the table's.

## Documentation

| | |
|---|---|
| [docs/building.md](docs/building.md) | install, a trial, a full build on a cluster, options, resources, resuming, outputs |
| [docs/methods.md](docs/methods.md) | how the genomes are chosen and the genes, operons and organelle genes made and checked; since 0.2 the copies' genetics (proteins, introns, code check, duplication), the organelle genes' models and checks, the 18S regions and primers, the taxonomy and references, the barcode gap and transcriptomes |
| [docs/FORMAT.md](docs/FORMAT.md) | the package format, file by file and column by column ([every file](docs/FORMAT.md#every-file) at a glance; [what changed](docs/FORMAT.md#changes)) |
| [docs/benchmarks.md](docs/benchmarks.md) | what each of the build's benchmarks measures, how to run them |
| [benchmarks/README.md](benchmarks/README.md) | on a finished package: what it holds as a resource (breadth at every rank, linked markers, named lists), Eukore beside the other databases, the records' quality and the tree, the identity that parts taxa, the release among releases, the read benchmark and every figure |
| [docs/use_cases.md](docs/use_cases.md) | four short uses of a package: loci for a clade, a primer pair, a tree, a mapping reference |
| [docs/loci.md](docs/loci.md) | choosing BUSCOs for a use; the BUSCOs with prokaryote homologues; the classic markers (none is a BUSCO) |
| [docs/read_depth.md](docs/read_depth.md) | rDNA and organelle copies by read depth (`tools/rdna_depth.py`, a prototype) |

## Repository layout

| path | |
|---|---|
| `eukore_build.py` | the build (stages fetch, process, package) |
| `eukore/` | the package: `genomes.py` (genome set, one genome's run), `odb.py`, `loci.py` (BUSCO calls), `rrna.py`, `screen.py` (rRNA and its chimera screen), `organelle.py`, `qc.py` (checks across species), `quality.py` (NCBI's FCS-GX and ANI reports), `labels.py` (PR2, EUKARYOME, KSGP, SILVA, UNITE, MIDORI2; crossrefs), `refscreen.py` (the reference screen: MIDORI2's misnamed and chimeric records), `audit.py` and `chimeras.py` (the published reads' audit: ends, flanks, vectors, chimeras), `eukaryome.py` (EUKARYOME's taxonomy as one tree), `links.py` (PR2's and KSGP's records linked), `tiers.py` (each clade's expected BUSCOs, the genomes' tiers), `annotation.py` (the genomes' own gene models), `groups.py` (supergroups, groups), `gencode.py` (NCBI's genetic codes), `align.py` (hmmalign), `introns.py`, `codecheck.py` (genetic code check), `regions.py` (18S V1-V9, cmalign), `primers.py` (in-silico PCR), `intraspecific.py` (barcode gap), `markers.py` (Eukore's marker set: KOfam, Swiss-Prot, NCBI), `package.py` (write, read, check), `benchmarks.py`, `release.py` (the website's data and the downloads), `util.py` (BGZF, downloads, progress) |
| `data/` | the model species, curated rDNA units, the records of species without an assembly; since 0.2 `supergroups.tsv` (supergroups and groups), `primers.tsv` and `primer_pairs.tsv` (the in-silico PCR), `primer_references.fna` (their test records), `rrna_regions.tsv` (the 18S V-regions on yeast), `intraspecific_panel.tsv` (the barcode gap's species), `classic_markers.*`, `markers.tsv` (Eukore's marker loci: their KOfam targets and decoys) |
| `envs/` | the micromamba environments (`eukore.yaml`; `tiara.yaml`, tiara needing an older Python) |
| `tools/` | choosing loci: `rank_loci.py`, `eukaryote_panel.py`, `prokaryote_panel.py`, `prokaryote_separation.py`; `classic_markers.py` (classic markers among the BUSCOs), `primer_references.py` (the primers' test records), `organelle_models.py` (nhmmer against miniprot on RefSeq's exons), `validate_markers.py` (the marker loci against each species' own reference protein, held out), `screen_reference.py` (the reference screen on MIDORI2's files: KSGP's lists and the screened FASTA), (`eukore/run_report.py`, how a run went, is in every build's evaluation bundle: [building.md](docs/building.md#the-evaluation-bundle)) |
| `tests/` | unit and end-to-end tests with stand-in tools |
| `docs/` | documentation, the format, a trial's benchmark figures, the logo |
| `benchmarks/` | (since 2026-11-12) what a paper needs and the build does not: the comparisons with EukDetect2, MetaPhlAn 4 and PR2, the read benchmark, every figure (`eukore-bench-prep.sh`, `eukore-benchmark.sh`, `eukore-figures.sh`; `eukore_bench/`), in their own environment |
| `website/` | Eukore's website (PHP): home, statistics, downloads, tutorial, acknowledgements; it reads a build's `OUT/release/` |
| `LICENSE` | GPL-2.0 |

## Status and limitations

**Where it stands** (2026-11-17):
- **Version 0.2.7, package format 7.** Two full builds exist: Eukore 0.2.4, format 6 (2026-11-14: 33,664 genomes,
  none failed) and Eukore 0.2.7, format 7 (2026-11-17: 33,460 genomes, none failed, 6 not fetched; 328,262
  species; its final job 9 h 31 m). The second ran what came after the first:
  - *the first build's fixes* (2026-11-14): genome tiers by each clade's expected BUSCOs, a poor, partial or
    contaminated genome's copies left out; Eukore's own protist proteins as queries; a copy split across a skim's
    contigs joined; an 18S from a species' next assembly, transcriptomes' rRNA, a 10 Mb floor for transcriptomes;
    organelle genes on candidate contigs; MIDORI2 and UCSC GenArk's gene models fetched by the build;
  - *format 7* (2026-11-14): EUKARYOME's records the only published 18S (its SSU set beside its long reads), each
    audited at build time as KSGP 4.1-4.5 audit theirs (`rrna/audit.tsv`); PR2's and KSGP's records linked, not
    taken (`taxonomy/links.tsv`); EUKARYOME's reads labelled above species; the organelle genes of every species
    with a RefSeq organelle genome; every species', record's and gene's EUKARYOME lineage in one tree
    (`taxonomy/eukaryome.tsv`);
  - *2026-11-15*: MIDORI2's COX1 and CYTB beside its mitochondrial SSU, screened and filtered by protal's rules;
    EUKARYOME's tree free of homonyms (a genus name of another phylum is not a species' genus; an NCBI clade
    EUKARYOME names otherwise takes EUKARYOME's taxon). The organelle step was the 2026-11-17 build's longest (6 h 01 m):
    its search across species aligned long genes whole.
  Not yet run on a full build: the changes of 2026-11-17 (a copy's first 5,000 bases compared across species; the
  helpers at the search with the fewest parts left; the rRNA part screen's four parts at once); tiara, VEuPathDB's
  annotations (no key) and KSGP 5.2 were in neither build.
- **0.2.8, package format 8** (2026-11-28, not run on a full build yet): three fixes for false calls protal's training
  run (r226 v44) traced to the package: each copy's window screened against GTDB r226's species representatives (a
  copy on a contaminant's contig `low`, flagged `prokaryote`, its GTDB genome and taxon given:
  `prokaryote_screen.tsv`); the species pairs whose copies are near-identical across genera, with the genomes' ANI,
  what NCBI's, Open Tree's and EUKARYOME's taxonomies say and which to keep (`metadata/species_pairs.tsv`); and
  `--stage amend` (`tools/eukore.sh amend`), which gives a finished package of format 7 these files and protal's
  genome sketch in place, the genomes the prune deleted fetched again for the sketch.
- **0.2.9, package format 9** (2026-12-09, not run on a full build yet): five fixes from protal's first full
  benchmark (evalv0.1, on Eukore_2026.11): a clade below a group whose reference genomes hold under half of the
  group's expected BUSCOs takes its own set (`genomes.tsv`'s `expected_clade`; Fornicata's genomes, Giardia's among
  them, were all left out against Metamonada's set); crossed species (crosses, fusants, hybrid cultivars, two names
  joined by "/") left out of every source, and isolate-named species twinned with another species dropped, the
  same-species merge run first (`metadata/species_dropped.tsv`); groups of near-identical species with one kept name
  for protal (99% within a genus, 99.5% across genera of one family, over 100 loci; `metadata/species_groups.tsv`,
  the package's species not merged); and the prokaryote screen against GTDB r232's representatives beside r226's
  (r232's hashes read from YACHT's index on Zenodo, sourmash publishing none), with a check of whole contigs of the sketched genomes (`metadata/prokaryote_contigs.tsv`, those contigs left out
  of protal's sketch).
- **0.2.10** (2026-12-09, package format 9 unchanged, not run on a full build yet): a shorter final job, the
  package the same. protal's sketch and its contig screen are a job of their own (`--protal_job`,
  `tools/eukore.sh sketch`), started once the copies' checks are done and waited for before the prune, rather than
  made after every other step; the prune runs beside the reference labels, the intraspecific panel is read beside
  the rRNA and organelle steps, the prokaryote screen's index is made beside the metadata and the merge, and the
  reads of done genomes and organelle files those steps made one after another are made 16 at once. The BUSCO
  searches are ordered by their bases rather than their copies (a long gene's parts no longer last), a part held
  by a slow node is taken over by its size and dropped once the holder's hits are there, and the pass after the
  searches runs a locus a process (~20 minutes on one core before, without holding every hit). The 18S types are
  made 8 to 20 times faster (the same types), a group the checks share typed once, and the own-species checks'
  two phases run at once. The package's metadata is written beside its benchmarks, the MD5s taken meanwhile, and
  the benchmarks' BUSCO part, the other markers' six searches (now one check) and the tables of the package alone
  run at once.
- **0.2.11, package format 10** (2026-12-20, not run on a full build yet): the marker screen of protal's sketch
  genomes' contigs. Each contig of 1 kb to under 10 Mb is searched by DIAMOND blastx against GTDB r232's marker
  proteins (bac120 and ar53, one representative a genus); a contig whose marker genes cluster densely in one GTDB
  order is a prokaryote's and left out of protal's sketch, beside those a GTDB genome holds
  (`metadata/prokaryote_contigs.tsv`'s `rule`; which genomes were searched: `metadata/prokaryote_screened.tsv`). It
  finds symbionts of genera and families GTDB has not sampled, which share no k-mer with it: the sea pansy's
  Mycoplasmatales symbiont (20-21 of the 28 contigs protal found, 0.32 Mb; its marker genes 40-78% identical to
  GTDB's nearest genus), a Brevundimonas in an Acanthamoeba assembly (15-16 contigs, 1.3-1.4 Mb). It flagged nothing of the host in 26 animals,
  plants, protists, fungi and algae (diatoms, kinetoplastids, Blastocystis, ciliates, amoebae, brown algae), whose
  genes of bacterial origin match GTDB's markers too but scatter over many orders. The first build's search is
  ~5,600-11,100 core-hours (each genome's hits kept, a rebuild searching only new genomes); `--no_marker_screen`
  skips it. DIAMOND joins the build's environment.
- **0.2.12** (2026-12-23, package format 10 unchanged, not run on a full build yet): the fixes of an audit of the
  whole code. What a user of the package sees:
  - genomes: `fetched`, its source and URL are those of the file the calls were made from (a genome called from
    GenBank's file was given as RefSeq's once a RefSeq copy was listed); isoforms annotated under one gene are no
    longer joined into one model; a gap under 10 bases in an annotated coding sequence is a `frameshift`, no intron.
  - rRNA: an operon whose 28S region begins with its ITS2 says so (`its2_in_28s`); a chimeric read's kept part ends
    where another group's genomes fit better, whatever the identity.
  - organelles: genes of untitled contigs carry `candidate_contig` and are `medium` (some were `high`), and stay once
    the genome is pruned; molecules titled "mitochondrial DNA" are taken; the reference screen reads both strands.
  - prokaryotes: a plant's or an alga's plastid no longer makes contigs of its nucleus a bacterium's, and a contig a
    GTDB isolate holds is flagged though a copy on it is in two pieces (the marker rule's version 2).
  - protal's sketch is made again once all but 1% of its representatives are there; it was kept from the release
    before where one genome was gone. `amend` takes packages of format 7 alone.
  - benchmarks: genomes the package leaves out are no longer counted as missing every gene, nor reads labelled above
    a species as one; the comparison with other databases and the figures corrected; the manifest names the tools
    used, and the run report every input that was missing.

  The build itself: a worker killed, a file unreadable for a moment, a refused download or a dead job's lock no longer
  ends a long job or loses a genome unsaid.
- **0.2.13** (2026-12-24, package format 10 unchanged, not run on a full build yet): no species under a clade of its
  name alone. 28 species (Dothideomycetes sp. NU332, Chaetothyriales sp. BF4, ...; 14 of the genomes in protal's r226
  database) stood in a kingdom `_mitochondrion` that is no taxon but EUKARYOME's tag of its organelle reads, and 4 in a
  genus named after their order or phylum (Bicosoecida sp. CB-2014, ...); each is now in its genus or nearest NCBI
  clade. EUKARYOME's organelle records no longer add genera of their own to the tree
  ([methods.md](docs/methods.md)).
- **Changes by format**: [docs/FORMAT.md](docs/FORMAT.md#changes). Format 6 (2026-11-09) brought the four confidence
  tiers, checked coding sequences, a Duplicated locus' copy chosen by lineage, the owner of a shared sequence, the
  18S checked to be a nucleus'.

**Limitations:**
- Protist lineages are thin: 42 of the 129 BUSCOs are called in under 20% of Discoba's genomes, and a gene model
  made without a near relative's proteins is approximate (held out, 83% of calls are OrthoDB's gene model overall,
  under 50% in Alveolata and Amoebozoa).
- A third of the BUSCO copies are `medium` (a fragment, a contig's end, a duplicate, ...) and 4% `unverified` (no
  relative near enough to check them by, a third of them of a species alone in its family).
- MIDORI2's records are one gene of one specimen under GenBank's name: screened across orders, not within one.
- FCS-GX has been run with stand-ins only (its database is ~470 GB).
- The organelle genes have checks across species and a confidence tier since 0.2, measured on a trial without RefSeq's organelle release (assembly molecules alone). In assemblies, a protein-coding gene with introns takes miniprot's exons (median F1 0.96-0.99 against RefSeq's, against nhmmer's joined hits' 0.27-0.60), one without nhmmer's single hit ([methods.md](docs/methods.md)); a few splice sites stay off by some bases.
- The genetic code check judges only the stop codons and CTG, where seen often enough at conserved positions (CTG-clade yeasts avoid CTG: not judged); a transcriptome's BUSCO copies (TSA, a species without a genome) have no introns and are at most `medium`.
- The 28S's D domains are not given (no published coordinates on one reference found); none of the classic markers RPB1, RPB2, TEF1, TUB2 is a BUSCO ([docs/loci.md](docs/loci.md)): they are Eukore's own loci (`markers/`), validated on the trial's genomes against their species' own proteins only; a family marker's copy (actin, β-tubulin, HSP90, GAPDH, H3) is its best member, not one chosen ortholog.
- protal reads `call_<supergroup>` of format 4: format 5 has `call_<group>` (SAR split into Stramenopiles, Alveolata, Rhizaria, Telonemia).
- `genomes.tsv`'s rDNA copy numbers are those of the assembly, a lower bound (arrays collapse);
  `tools/rdna_depth.py` measures a genome's own from its reads, a prototype run on 10 genomes
  ([docs/read_depth.md](docs/read_depth.md)). The intergenic spacer, 5S arrays away from the unit and the 28S's
  introns are not taken.
- Four BUSCOs have prokaryote homologues (archaeal ribosome biogenesis, cytochrome c oxidase assembly; see
  [docs/loci.md](docs/loci.md)); whether to replace them in protal's euk30 is open.

## Sources and credits

Eukore is built from public data, each under its own terms; check them before redistributing a package:
- **sequences**: NCBI's GenBank and RefSeq assemblies and RefSeq's organelle genomes; INSDC's transcriptome
  assemblies (via ENA); TOGA2's vertebrate assemblies; EUKARYOME 2.1 (long reads, SSU set); the rRNA Operon Database
  (ROD) 1.2; MIDORI2 (SSU, COX1, CYTB); the records of species without an assembly from EukDetect2 (CC BY 4.0; Shih,
  Zhao, Pollard & Lind 2026), of EukProt;
- **models and proteins**: BUSCO's eukaryota_odb12 (OrthoDB 12.1); KEGG's KOfam profiles, Swiss-Prot's and NCBI's
  proteins (the marker loci); Rfam's SSU models; gene models of NCBI, VEuPathDB, Ensembl, TOGA2 and UCSC GenArk;
  NCBI's UniVec;
- **names and screens**: NCBI's taxonomy, FCS-GX and ANI reports; EUKARYOME's classification; PR2 5.1.1, KSGP, SILVA
  138.2 and UNITE 10.0 (names and record ids alone, no sequence); Open Tree of Life, GBIF, WoRMS, IRMNG, BOLD.

It runs miniprot, HMMER, barrnap, ITSx, vsearch, Infernal, minimap2 and sourmash, and optionally tiara and NCBI
FCS-GX: please cite them with Eukore.

Eukore started inside protal's repository (`EUKDBbuild/`, 2026-11-05) and keeps that history. Questions and bug
reports: [GitHub issues](https://github.com/hildebra/Eukore/issues).

## License

Eukore's code is licensed under the GNU General Public License, version 2.0 ([LICENSE](LICENSE)). The data a package
holds keep their sources' terms (above).
