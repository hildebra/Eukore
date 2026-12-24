# Eukore package format, version 10

Eukore is a standalone eukaryote reference. It holds every BUSCO gene of eukaryota_odb12 and the rDNA operons of every
eukaryote species with an NCBI genome, complete (genes with all their introns, operons uncut) and checked, and the
species' mitochondrial and plastid rRNA, mitochondrial COX1 and CYTB, and plastid rbcL, matK and tufA where NCBI has
them, and what the
build measured of each genome before deleting it (`metadata/`). Its taxonomy is NCBI's, tied to no
GTDB release; each species also carries its lineage in PR2, EUKARYOME and KSGP (`species.tsv`), the versions named in
the manifest. Each copy and record carries its checks, a confidence tier and the reasons for it, and the hints a user
needs to spot a chimera (contig ends, assembly gaps, the screens). A user of the package (protal's build) takes what
it needs (protal: the 30 BUSCOs of its euk30, chosen by `busco/loci.tsv`'s figures) and converts it: naming, length
limits, masking, record cuts. Paths below are relative to the package folder, `Eukore_<YYYY.MM>/`. A
`.gz` file is BGZF (blocked gzip, read by any gzip reader; since 2026-11-09). A
`.tsv` has a header line, tab-separated columns and no quoting. `-` means "none". Coordinates are 0-based, end
excluded, on the sequence as the package holds it, unless they are a contig's (1-based, inclusive).

Since format 5 (Eukore 0.2) it also holds the copies' coding sequences and proteins, their introns and the genomes'
genetic codes and duplication, more organelle genes with their checks, the 18S variable regions and in-silico PCR of
barcode primers, a two-level supergroup, three more references' lineages and other databases' ids, and a barcode gap
measured on a panel of species ([Changes](#changes)).

Since format 6 (Eukore 0.2.3, 2026-11-09) a confidence tier tells a sequence nothing could be checked against
(`unverified`) from one where something may be wrong (`medium`); the coding sequences are checked against the proteins
their HMMs confirmed; a Duplicated locus' copy is the one whose lineage fits; a sequence two clades' genomes share goes
to its owner; an 18S is checked to be a nucleus'; and each genome names what made its calls (`genome_record`).

Since format 7 (Eukore 0.2.6, 2026-11-14) the package is a user's (protal's) only source of eukaryote rRNA and names:
- EUKARYOME's records the only published 18S beside ROD's operons: its long reads and every record of its SSU set
  (GenBank's, genomes' and UNITE's 18S under EUKARYOME's labels), its organelle SSU as organelle genes; PR2's and
  KSGP's records are not taken, but linked to Eukore's with their labels (`taxonomy/links.tsv`);
- each published read audited as KSGP 4.1-4.5 audit their records, at build time ([rrna/](#rrna), `rrna/audit.tsv`):
  vectors, adapters, barcodes, telomere repeats, end runs and DNA beside its rRNA cut off; chimeras (KSGP 4.5's window
  screen for pieces of another phylum, KSGP 4.2's UCHIME check) cut to their own part or flagged, as are mislabels;
- EUKARYOME's reads labelled above species (a genus, family, order, ...), labelled at the rank their label reaches
  (`rank`);
- the organelle genes of every species with a RefSeq organelle genome, not only of the species with a genome: species
  of organelle genes alone (`species.tsv`'s `source` `organelle`);
- two taxonomies for everything: every species, record and organelle gene carries its NCBI lineage and its EUKARYOME
  lineage, complete down to its rank, in one EUKARYOME tree (`taxonomy/eukaryome.tsv`; [taxonomy/](#taxonomy)).

Since format 8 (Eukore 0.2.8, 2026-11-28) a user (protal) can tell three kinds of false call apart from what the
package says (protal's training run on simulated metagenomes, r226 v44, traced its eukaryote false positives to them):
- a copy that is a bacterium's: each BUSCO and marker copy's window (its contig, 50 kb either side) is screened against
  GTDB's species representatives (r226, their sourmash sketches); a copy whose window a GTDB genome holds is `low`,
  flagged `prokaryote`, its GTDB genome and taxon in `busco/copies.tsv`'s `prokaryote` and in
  [`prokaryote_screen.tsv`](#prokaryote_screentsv-format-8);
- one organism under two species names, a misnamed genome, two species too young for their copies to tell: the pairs
  of species whose copies are 98% alike or more at the median shared locus, across genera, with their genomes' ANI and
  what NCBI's, Open Tree's and EUKARYOME's taxonomies say of them, and which to keep
  ([`metadata/species_pairs.tsv`](#metadata));
- protal's genome sketch of the species ([`metadata/protal_sketch.bin`](#metadata), since 2026-11-19 with `--protal`)
  can be added to a finished package, as can the two tables above (`eukore_build.py --stage amend`: a package of format
  7 amended so holds format 8's files and columns, its manifest's `amended` says when).

Since format 9 (Eukore 0.2.9, 2026-12-09) five fixes from protal's first full benchmark (evalv0.1 on Eukore_2026.11):
- a genome's tier is measured against its clade's expected BUSCOs where its group's set does not fit the clade
  (`genomes.tsv`'s `expected_clade`): Fornicata's genomes, Giardia's among them, held 26-47% of Metamonada's set and
  were all `poor`, their copies left out;
- crossed species (crosses, fusants, hybrid cultivars, two names joined by `/`) are left out of every source, and an
  isolate-named species whose copies are another species' (98% alike or more over 64 shared loci) is dropped where the
  same-species merge did not merge it ([`metadata/species_dropped.tsv`](#metadata));
- groups of species a profiler cannot tell apart, one kept name each, for protal; the package's species are not merged
  ([`metadata/species_groups.tsv`](#metadata));
- the prokaryote screen holds GTDB's representatives of r232 beside r226's, and the sketched genomes' whole contigs
  are screened too: a contig a GTDB genome holds is left out of protal's sketch
  ([`metadata/prokaryote_contigs.tsv`](#metadata)).

Since format 10 (Eukore 0.2.11, 2026-12-20) the sketched genomes' contigs are screened by their marker proteins too: a
contig whose genes of GTDB's marker proteins cluster in one GTDB order is a prokaryote's, left out of protal's sketch
whole, though GTDB holds neither its species nor its genus (a symbiont of a new genus or family;
[`metadata/prokaryote_contigs.tsv`](#metadata)'s `rule`, the genomes screened in `metadata/prokaryote_screened.tsv`).

### Confidence tiers (format 6)

Every copy, record and organelle gene has one of four tiers, and its reasons in `flags` (comma-separated, those of the
worse tiers first):
- `high`: a check across species confirms it (its nearest copies of other species agree with its lineage to the
  family or deeper), and nothing says something may be wrong;
- `unverified`: nothing says something may be wrong, but its own-species check could not decide
  (`own_species_undecided`: no other species of its family near enough, often a protist lineage the package holds
  few species of; for a published read, no genome of its family; until 2026-11-10 a published read's was not made);
- `medium`: something may be wrong (a fragment, a duplicate, a short span, an assembly gap, a contig's end, a stop
  inside its protein, a sequence shared with another clade's genome whose owner is undecided, ...);
- `low`: a check calls it another organism's, or not the gene (a contaminant, a bacterium's or an organelle's SSU as
  an 18S, a marker's paralog).

Until format 6 there were three: `unverified` was `medium`, `own_species_undecided` one of its reasons. A user who
drops `low` and weighs `medium` weighs `unverified` as it sees fit: it is a lack of evidence, not evidence.

## Every file

| file | what it holds | format |
|---|---|---|
| [`manifest.json`](#manifestjson) | versions, inputs, counts, every file's size and MD5 | |
| [`taxonomy/`](#taxonomy) | NCBI's taxonomy cut to the package; nuclear, mitochondrial and plastid genetic codes; EUKARYOME's taxonomy as one tree, cut to the package (`eukaryome.tsv`); each rRNA record's PR2 and KSGP records and their labels (`links.tsv`) | codes: 5; eukaryome.tsv, links.tsv: 7 |
| [`species.tsv`](#speciestsv) | one row per species (of a genome, of rRNA records, of organelle genes alone): its genome, supergroup and group, NCBI lineage (and filled), its complete EUKARYOME lineage, lineages in PR2, KSGP, SILVA, UNITE, MIDORI2, type material | 4, more in 5 and 7 |
| [`crossrefs.tsv`](#crossrefstsv-format-5) | each species' ids in Open Tree, GBIF, WoRMS, IRMNG, Index Fungorum, UNITE (SH), BOLD (BIN) | 5 |
| [`reference_screen.tsv`](#reference_screentsv-optional) | the records of the MIDORI2 files the build was given that are another organism's gene, a chimera, another gene, or doubtful (optional) | |
| [`prokaryote_screen.tsv`](#prokaryote_screentsv-format-8) | the BUSCO and marker copies whose window (their contig, 50 kb either side) a GTDB genome shares k-mers with: the share, the GTDB genome, its taxonomy, whether flagged | 8 |
| [`genomes.tsv`](#genomestsv) | each genome: accession, flags, rRNA copies, genetic code and its check, duplication, introns, type material, genome record, copies another clade's | 4, more in 5 and 6 |
| [`copy_numbers.tsv.gz`](#copy_numberstsvgz-format-5) | each genome's copies of every BUSCO and marker locus, rRNA gene and unit, organelle molecule and gene; by reads where measured | 5 |
| [`busco/loci.tsv`](#busco) | each BUSCO's call rate, overall and per group, and over the genomes alone | 4 |
| [`busco/copies/`, `cds/`, `proteins/`](#busco) | each BUSCO's copies whole (introns and all), their coding sequences, their proteins | cds, proteins: 5 |
| [`busco/copies.tsv`](#busco) | each copy's call, checks, confidence, internal stops, duplicated copies' identity, coding sequence check, how it was chosen, its window a GTDB genome's | 4, more in 5, 6 and 8 |
| [`busco/features.tsv`](#busco) | each copy's exons, introns, frameshifts, masked runs, gaps | 4 |
| [`busco/introns.tsv`, `intron_sites.tsv`](#busco) | each intron's phase, splice sites, class, U12 look, place on the HMM; the sites shared across species | 5 |
| [`markers/`](#markers-format-5) | Eukore's own marker loci (RPB1, RPB2, EF-2, EF-1α, ...): the same files as `busco/`, for genes BUSCO cannot hold | 5 |
| [`rrna/records.tsv`, `records.fna.gz`](#rrna) | 18S spans and rDNA units of genomes and published long reads, since 7 EUKARYOME's published 18S, audited; their parts, checks, confidence, SSU model, rank, NCBI and EUKARYOME lineages, what the audit cut off | 4, more in 6 and 7 |
| [`rrna/prokaryote_ssu.tsv`, `prokaryote_ssu.fna.gz`](#rrna) | the records set apart: a bacterium's or an organelle's SSU found among a genome's 18S (`ssu_model` bacteria or archaea), as `records.tsv` | 7, since 2026-11-19 |
| [`rrna/audit.tsv`](#rrna) | each published record's audit findings: what was cut off and why, its chimera calls | 7 |
| [`rrna/regions.tsv`](#rrna) | each record's 18S V1-V5, V7-V9 | 5 |
| [`rrna/amplicons.tsv`](#rrna) | in-silico PCR of 10 18S, ITS and 28S primer pairs on each record | 5 |
| [`organelle/genes.tsv`, `genes.fna.gz`](#organelle) | mitochondrial and plastid rRNA and protein-coding genes, the trnH-psbA spacer, of every species with a RefSeq organelle genome or a genome; EUKARYOME's published mitochondrial SSU; their checks, confidence, NCBI and EUKARYOME lineages | 4, more in 5, 6 and 7 |
| [`organelle/cds.fna.gz`, `proteins.faa.gz`](#organelle) | the protein-coding genes' coding sequences and proteins by the organelle's code | 5 |
| [`organelle/amplicons.tsv`](#organelle) | in-silico PCR of 8 COI, rbcL, matK, psbA-trnH, 12S and 16S primer pairs | 5 |
| [`organelle/molecules.fna.gz`](#organelle) | the assemblies' organelle molecules, whole | 4 |
| [`intraspecific/`](#intraspecific-format-5) | the panel's further assemblies' copies, rRNA and organelle genes; the barcode gap | 5, more in 6 |
| [`metadata/`](#metadata) | each genome's measures (size, contiguity, GC, masking, telomeres, ...), tetranucleotides, sketches, NCBI's summary, codon evidence, protal's genome sketch, the isolate-named species merged into a named species and the pairs to review, the species pairs whose copies are near-identical, the species left out and why, protal's groups of species, the sketched genomes' contigs a GTDB genome holds or whose marker genes are a prokaryote's, the sketched genomes screened | codons: 5; protal's sketch: 7, since 2026-11-19; species_merges.tsv: 7, since 2026-11-20; species_pairs.tsv: 8; species_dropped.tsv, species_groups.tsv, prokaryote_contigs.tsv: 9; prokaryote_contigs.tsv's marker columns, prokaryote_screened.tsv: 10 |
| [`benchmarks/`](#benchmarks-optional) | the build's measures of the package | |

## manifest.json
`format` (10; a reader of 10 also takes 9, 8, 7, 6, 5 and 4), `version` (`YYYY.MM`), `eukore` (the version of Eukore that built it, e.g. `0.2.11`),
`steps` (since 2026-11-19: the version, `MAJOR.MINOR`, of each of the build's steps that keeps results for later
runs, `eukore/versions.py`; its kept results are of these MAJORs: [building.md](building.md#when-a-step-runs-again-the-steps-versions)), `built` (ISO time),
`inputs` (BUSCO's dataset and its date, the taxdump's MD5,
EUKARYOME's and ROD's versions, NCBI's assembly tables' MD5s, the `groups` built, the no-assembly records' MD5, RefSeq's
organelle release files' MD5s (`refseq_organelle`), NCBI's FCS-GX and ANI reports' MD5s (`ncbi_quality`), the 18S
references species.tsv's lineages come from (`references`: PR2's, EUKARYOME's, KSGP's version, file, MD5 and the
species and genera it names; since 2026-11-10 MIDORI2's further `files` and its `screen`: the screen's version, the
records screened and flagged, those called `misnamed`, `chimera`, `other_gene` and `weak`, and those `dropped`,
`cut` and for `review`), Eukore's marker set (`markers`, since 2026-11-07: `data/markers.tsv`'s, KOfam's
`ko_list`'s and the members table's MD5s, Swiss-Prot's release, NCBI's query scope and proteins fetched per marker, when
it was built, and per marker its kind, members, cutoff and members dropped as foreign; `null` without one), ENA's list
of TSA transcriptome sets (`tsa`, since 2026-11-07: its file, MD5, date fetched and sets; `null` without one or with
`--no_tsa`); since 2026-12-23 (format 10) `tools`, the tools the package stage looked for, each with its version
(`unknown` where it says none; `null` where it was not found or was turned off, its step then skipped), and
`keep_poor_genomes` (`true`: `--keep_poor_genomes`, the dropped tiers' copies kept and flagged); since format 7 `sources`
with EUKARYOME's SSU set's and UniVec's versions (`EUKARYOME_SSU`, `UniVec`),
the published records' audit (`audit`: its record, UniVec's version, the primers, whether nhmmer and barrnap's models
were there, and its counts: the ends' and flanks' cuts and flags, `ends_and_flanks`, the chimera screens' calls,
`chimeras`), the link files (`links`: PR2's and KSGP's version, file, MD5 and records linked) and EUKARYOME's taxonomy
(`eukaryome_taxonomy`: EUKARYOME's version, its classification table's file and MD5, the tree's taxa by where they come
from, `eukaryome` the table, `eukaryome_label` EUKARYOME's records' labels, `ncbi` NCBI's names added, and the NCBI
taxa by how they were placed); since 2026-11-19 `protal_sketch`, of the protal genome sketch
`metadata/protal_sketch.bin` (its `file`, the `protal` binary that made it and its `version`, its entries' options
`kmers`, `kmers_mb`, `kmers_exponent` (since 2026-11-20), `kmers_min` and `kmers_max` (0: no upper bound), its
`species` and `genomes`, the copies' `gene_spans` left out, since format 9 the `prokaryote_contigs` left out whole
([metadata/prokaryote_contigs.tsv](#metadata); absent where the contigs were not screened),
when it was `made` and its `state`: `made`, `reused` from an earlier run, or `stale`, a kept sketch of which more than
1% of the species' genomes were pruned since, `stale` saying why; `null` where the package holds none); since 2026-11-20 `species_merge`, the
same-species merge ([metadata/species_merges.tsv](#metadata)): its `state` (`made`; `off (--no_species_merge)`; `no
sketches (--no_sketches, or no sourmash)`, nothing compared nor merged), and where it was made its `table`, the
sketches' `k`, its thresholds `ani_min`, `share_min` and `hashes_min`, the `genera` compared, the `genomes` compared
and those `without_sketch`, the `pairs` compared and the table's rows by `rules`; since format 8
`prokaryote_screen` ([prokaryote_screen.tsv](#prokaryote_screentsv-format-8); `null` where the copies were not
screened): the index's `version`, the GTDB sketches' `source` (file, bytes, mtime; since format 9 a list of every
release's sketches and metadata files, each with its `release`; r232's sketches file is YACHT's database zip,
`gtdb-rs232-reps.k31_0.995_pretrained.zip`), `gtdb_release` (since format 9 a list: `["226.0",
"232.0"]`), `k`, `max_hash` (the sketches' scale), its `genomes` and `hashes` (since format 9 `genomes_by_release` and
`genomes_in_newer_release`, the genomes of both taken of r232's), the `common_hashes_dropped` (held across more than 3 phyla) and
`low_complexity_hashes`, its `rules` and its `counts`: the copies listed (`copies_screened_with_hits`), the copies,
species and genomes flagged, by locus set (`by_set`), by supergroup (`by_supergroup`: copies and species) and the GTDB
genera most often the source (`gtdb_genera`); `species_pairs` ([metadata/species_pairs.tsv](#metadata); `null`
without one): its `rules` (`record_min`, `pair_min`, `list_loci`, `same_id`, `loci_min`), the `pairs` listed, those
`same_species`, both `by_reason`, the `species_in_same_species_pairs` and the same_species pairs by supergroup;
since format 9 `species_dropped` ([metadata/species_dropped.tsv](#metadata)): the `species` left out, `by_reason`,
their `rrna_records` and `organelle_genes` left out, a few `examples` by reason, the twins' `twin_id` and `twin_loci`
and whether `isolate_twins` were `dropped` or kept; `species_groups` ([metadata/species_groups.tsv](#metadata); `null`
without species pairs): the `groups`, the `species` in them, the groups `across_genera`, its thresholds `genus_id`,
`cross_id`, `loci_min` and the `largest` groups; `prokaryote_contigs` ([metadata/prokaryote_contigs.tsv](#metadata);
`null` where protal's sketch genomes' contigs were not screened): its `table`, the `gtdb_release`s, the
`contigs_with_hits`, the `contigs` flagged, their `bases` and `genomes`, flagged `by_release`, the contigs a copy with
introns kept (`spliced_kept`) and the GTDB genera most often the source (`gtdb_genera`); since format 10 the contigs
flagged `by_rule` (`gtdb_kmers`, `markers`, `gtdb_kmers,markers`), `contigs_with_hits`, `by_release`, `gtdb_genera`
and `spliced_kept` the k-mer rule's alone, and `markers`, the marker screen's (`null` where it did not run): its `reference` (the GTDB `release`
of the marker proteins, its `genomes`, one a genus, `proteins` and `orders`), the `genomes_searched`,
`contigs_searched` and `bases_searched`, the `contigs` it flags (`also_kmers`: of them those the k-mer rule flags too),
their `bases` and `genomes`, `by_pass`, the GTDB `orders` most often taken, the contigs a copy with introns kept
(`spliced_kept`), its `table` (`metadata/prokaryote_screened.tsv`) and its `rules` (`version`, `length`, `whole`,
`least`, `density`, `per`, `resident`, `min_contig`, `max_contig`, DIAMOND's `search`);
`inputs.partial.species_clades` in a trial package limited to those clades, which a user
should not take for Eukore), `counts` (species, species with rRNA alone, genomes, copies and their
calls, rRNA records, organelle genes by organelle and gene, species with organelle genes, taxa, `busco_loci`, the
copies' and records' confidence tiers, `copy_unverified` (since 2026-11-10: per locus set the `unverified` copies and those
`alone_in_family`: of a species no other species of whose family, or genus where NCBI names no family, holds the
locus in the package), `labels`: per reference the species by how they matched; `metadata`: the rows of
`metadata/ncbi.tsv.gz`, the genomes, those described, sketched, the organelle molecules, and the genomes by
`genome_source` and `annotation_source`; since format 7 `species_organelle_only` and
`species_organelle_only_by_organelle`, the species of organelle genes alone; `rrna_sources` and `rrna_ranks`, the
records by source and by rank, each by confidence tier; `rrna_label_from`; `organelle_sources`, the organelle genes by
source and tier; `eukaryome_match`, the species by how their EUKARYOME lineage was found; `organelle_genes` by every
organelle the package holds, `nucleomorph` too; `species_rrna_only` the species of `source` `rrna`, until format 7
every species without a genome), `benchmarks` (the
headline figures of `benchmarks/summary.json`, where the build measured them), and `files`: every file of the package
with `[bytes, md5]`. The manifest is written last: a package without one is unfinished. A package amended in place
(`--stage amend`, since 2026-11-28) has `amended`, a list of its amendments: `when`, the `eukore` that made it, the
`format_before` and `what` (the files `added` and `changed`); its `format` is 8 from then on. Only a package of format 7 is amended (since 2026-12-23); a later one is written again.

## taxonomy/
NCBI's taxonomy, cut to every taxon on the package's lineages: `nodes.tsv` (taxid, parent, rank, gencode: NCBI's nuclear genetic code, the table a BUSCO copy translates by; mgcode and pgcode: its mitochondrial and plastid codes, which the organelle genes translate by, since 2026-11-07; pgcode is 11 where the taxdump has no plastid column), `names.tsv` (taxid,
name, class: scientific name or synonym), `merged.tsv` (old, new). `eukore.ncbi.Ncbi(folder)` reads it.

A taxid is NCBI's of the taxdump the manifest names (`inputs.taxdump_md5`). A taxid NCBI has merged into another since
is in `merged.tsv`: a user mapping older labels (or a later taxdump's) to the package goes through it.

`eukaryome.tsv` (format 7): EUKARYOME's taxonomy as one tree (`eukore/eukaryome.py`; its version in the manifest's
`inputs.eukaryome_taxonomy`), cut to every taxon on the package's EUKARYOME lineages, a row per taxon: `name`, `rank`
(`domain` for its root, Eukaryota; then superkingdom, kingdom, subkingdom, phylum, subphylum, class, order, family,
genus, species), `parent` and `parent_rank` (a name may stand at two ranks of one lineage, EUKARYOME's
`Tracheophyta;Tracheophyta`: a taxon is its rank and name), `source` (`eukaryome`: EUKARYOME's classification table;
`eukaryome_label`: a EUKARYOME record's label, a species or a family or genus the table lacks; `ncbi`: NCBI's name, of
a taxon EUKARYOME does not name), `ncbi_taxid` (the NCBI taxon a taxon NCBI's names
added stands for, else `-`). The tree is EUKARYOME's classification table made one tree:
- an empty rank is filled as EUKARYOME fills its own, with the nearest name above and the rank's abbreviation
  (`Chordata.subphy.incertae.sedis`, `Pezizomycotina.ord.incertae.sedis`; `Eukaryota.subdomain.incertae.sedis`, the
  superkingdom of lineages of none);
- every name is under one lineage: a name the table files under several parents takes the parent of most of its rows
  (Ascomycota under Dikarya); a name two kingdoms share (a homonym) is two taxa, the one of fewer rows written with its
  kingdom as EUKARYOME writes its own (`Lankesterella(Viridiplantae)`, which the table's kingdom-specific column gives
  where it has one); a name of two lineages within one kingdom is written with its parent (`Insecta(Arthropoda)`),
  and since 2026-11-15 a name below the subphylum the table files under two phyla of one kingdom, each borne out by
  the name's parent there (a taxon of that phylum by most of its rows), is two taxa, the one of fewer rows written
  with its parent (EUKARYOME 2.1's golden moles under Mammalia's `Alcyonacea(Mammalia)`, not the corals' order; the
  dinoflagellates' `Triadinium(Goniodomataceae)` beside the ciliates' `Triadinium(Alveolata)`; a name EUKARYOME
  writes with a bracket tagged on its name without it), while a row whose phylum alone is another (a column off,
  `Coniferophyta;Tracheophytina;Pinopsida`) is no taxon of its own; a family EUKARYOME writes with its order
  (`Chilodontidae.Seguenziida`, the gastropods' beside the fishes' Chilodontidae) is found by its name too;
  a row of the table a column off (EUKARYOME 2.1's `Metazoa;Arthropoda;Insecta;...` with Arthropoda as its subkingdom)
  is put back where its names stand in most rows; a genus the table names as its family (`Solanaceae;Solanaceae`) is
  no genus;
- EUKARYOME's reads' labels add their species (`Genus_epithet`) and the families and genera the table lacks; of
  several taxa of a label's name, the one sharing the most of the label's names (since 2026-11-15: its
  `Triadinium(Dinoflagellata)` the dinoflagellates');
- every NCBI taxon of the package is placed by name: by its species (`species`), one of NCBI's synonyms (`synonym`),
  its genus (`genus`: added under it by its NCBI name), its own name above species (`name`), else the deepest of its
  NCBI clades EUKARYOME holds (`upward`: since 2026-11-15 first the one EUKARYOME taxon of its rank the clade's
  species placed by their own name stand under, `Tree.learn`: NCBI's Copepoda is EUKARYOME's Hexanauplia, a taxon of
  under 1% of them a stray; a taxon of the clade's name below it before it, NCBI's phylum Microsporidia EUKARYOME's
  subphylum, not its Rozellomycota; a clade EUKARYOME splits, NCBI's Pinopsida into its Pinopsida and Cupressopsida,
  is not learned; else by NCBI's name, or by data/eukaryome_names.tsv's EUKARYOME name of a deep lineage,
  Stramenopiles as Straminipila; the ranks below it filled with NCBI's names, an empty one with EUKARYOME's
  placeholder), else under `Eukaryota.subdomain.incertae.sedis` (`none`). Of several taxa of a name, one whose kingdom
  holds the NCBI taxon's group (data/eukaryome_names.tsv's groups: a homonym of another kingdom is never taken), since
  2026-11-15 not one whose phylum, or class in NCBI's phylum but of another subphylum, is another than NCBI's where
  the tree holds NCBI's, NCBI's taxon stands not above it, and none of its names down to the genus is one of NCBI's
  lineage (a homonym within a kingdom, or a name EUKARYOME misfiles: the corals' genus Zebra is no golden mole's, an
  insect's genus no barnacle's; `Tree.conflicts`), then the one sharing the most names with NCBI's lineage. A genus
  EUKARYOME classifies otherwise within NCBI's taxon keeps EUKARYOME's place (Galdieria in Cyanidiophyta, under
  EUKARYOME's subkingdom Rhodophyta; Neocystis in Trebouxiophyceae, NCBI's Chlorophyceae, both Chlorophytina). So
  Eukore's lineages are EUKARYOME's: an NCBI taxon EUKARYOME splits stays split (NCBI's Streptophyta are EUKARYOME's
  Tracheophyta, Bryophyta, Marchantiophyta, ...), and no name stands on two lineages.

A EUKARYOME lineage, here and in `species.tsv`, `rrna/records.tsv` and `organelle/genes.tsv`, is the ten ranks
superkingdom;kingdom;subkingdom;phylum;subphylum;class;order;family;genus;species, complete down to the taxon's rank,
the ranks below it empty; a species as EUKARYOME writes it, `Saccharomyces_cerevisiae`.

`links.tsv` (format 7; `eukore/links.py`): each rRNA record's records in PR2 and KSGP, which Eukore no longer takes
records from: `record`, `accession` (its EUKARYOME id or INSDC accession, ROD's contig's), `reference` (`PR2`, `KSGP`),
`id` (the record's id there: PR2's `AB353770.1.1740_U`, KSGP's `EUK1194901`, `AB353770_dup1`, `x~AB353770`), `lineage`
(as that reference writes it). A record and reference's ids match by accession, without version, span or suffix; a
record has a row per counterpart and none without one. PR2's taxonomy is fetched, KSGP's is its served release's or
`--ksgp_tax`'s (protal's KSGP 5.2); their versions are the manifest's `inputs.links`.

## species.tsv
One row per NCBI species the package holds (since format 7 species alone: a record labelled above species is no row,
its taxon is in `taxonomy/`; until then a published read's genus was a row):

| column | |
|---|---|
| `taxid` | NCBI species taxid |
| `name` | NCBI scientific name |
| `representative` | the genome its copies come from (an accession of `genomes.tsv`); `-` for a species with rRNA records alone |
| `source` | `ncbi` (NCBI's genome of the species by Eukore's ranking), `model` (a model species' reference), `no_assembly` (records of a species NCBI has no assembly of), `toga2` (TOGA2's genome of a vertebrate species NCBI has no assembly of, accession `TOGA2_<assembly>`), `tsa` (format 5: an INSDC transcriptome of a species with no genome, its TSA set's accession; its copies flagged `transcript`), `rrna` (rRNA records alone), `organelle` (format 7: organelle genes alone, of its RefSeq organelle genome or a published record) |
| `loci` | BUSCO genes called in its genome |
| `rrna_records` | its records in `rrna/records.tsv` |
| `organelle_genes` | its records in `organelle/genes.tsv` |
| `supergroup` | its deep lineage (format 5; `data/supergroups.tsv`, its most specific NCBI clade there): `Obazoa`, `Amoebozoa`, `Archaeplastida`, `TSAR`, `Haptista`, `Cryptista`, `Discoba`, `Metamonada`, `CRuMs`, `Ancyromonadida`, `Malawimonadida`, `Hemimastigophora`, `Provora`, else `incertae sedis`. Until format 4 the finer groups below (SAR one of them, `Haptista` all of it) |
| `group` | the finer level (format 5) `busco/loci.tsv`'s call rates and the benchmarks split species by: `Vertebrata`, `Metazoa` (the other animals), `Fungi`, `other Opisthokonta`, `Apusozoa and Breviatea`, `Amoebozoa`, `Viridiplantae`, `Rhodophyta`, `Glaucophyta`, `other Archaeplastida`, `Stramenopiles`, `Alveolata`, `Rhizaria`, `Telonemia`, `other TSAR`, `Haptophyta`, `Centroplasthelida`, `other Haptista`, `Cryptophyceae`, `other Cryptista`, `Discoba`, `Metamonada`, `other eukaryotes` |
| `ncbi_lineage` | NCBI's names at domain;kingdom;phylum;class;order;family;genus;species (a rank NCBI does not name empty) |
| `ncbi_lineage_filled` | the same, an empty rank filled (format 5): with the next unranked NCBI clade below the rank above it (a protist's `Sar`, `Stramenopiles`, ...), shallowest first; where none is left, the name above with `_X` (PR2's way: `Nematoda_X`, `Nematoda_XX`) |
| `pr2`, `pr2_match` | its lineage in PR2 (domain;supergroup;division;subdivision;class;order;family;genus;species, as PR2 writes it: `Saccharomyces_cerevisiae`), and how it was found (below) |
| `eukaryome`, `eukaryome_match` | its lineage in EUKARYOME (superkingdom;kingdom;subkingdom;phylum;subphylum;class;order;family;genus;species: its classification table to the genus, its long reads' species). Since format 7 every species', complete, in EUKARYOME's one tree (`taxonomy/eukaryome.tsv`): a species EUKARYOME does not name has EUKARYOME's lineage down to the deepest rank EUKARYOME names (its genus, else its family, ...) and NCBI's names below; `eukaryome_match` says how: `species`, `synonym`, `genus`, `upward` (a clade above its genus), `none` (none of its clades; under `Eukaryota.subdomain.incertae.sedis`); since 2026-11-15 a species whose genus name EUKARYOME holds only in another phylum than NCBI's, or a class of another subphylum of NCBI's phylum (a homonym), is placed upward, and upward under its NCBI clade's EUKARYOME taxon ([taxonomy/](#taxonomy)); since 2026-12-24 also a species NCBI gives no genus whose name begins with a taxon above it (Chaetothyriales sp. BF4), whatever genus of that name EUKARYOME holds. Until format 7 the name match below (`-` where none) |
| `ksgp`, `ksgp_match` | its lineage in KSGP (`k__` .. `s__`, as KSGP writes it; its eukaryote nuclear records) |
| `silva`, `silva_match` | its lineage in SILVA's SSU Ref NR99 (138.2; format 5): its eukaryote records' path, of any depth, then the species (`Saccharomyces_cerevisiae`; the organism's first two words where they name one) |
| `unite`, `unite_match` | its lineage in UNITE's general release of all eukaryotes (10.0, 2025-02-19; `k__` .. `s__`; format 5); its species hypotheses are in `crossrefs.tsv` |
| `midori2`, `midori2_match` | its lineage in a MIDORI2 release (root;domain;phylum;class;order;family;genus;species; a rank MIDORI2 does not give empty), where the build was given its COI file or several of its genes' (`--midori2`; format 5): MIDORI2 names each record's NCBI taxid, so a species is found by it (`taxid`) before its name. Since 2026-11-10 a record the reference screen drops ([`reference_screen.tsv`](#reference_screentsv-optional): another organism's gene, another gene) names no species |
| `type_material` | NCBI's relation of its genome to the species' type material (`assembly from type material`, `assembly from synonym type material`, `assembly designated as neotype`, ...; `genomes.tsv`'s), `-` for none (format 5) |

A species is found in a reference by name: `species` (NCBI's scientific name), `synonym` (one of NCBI's synonyms, an
anamorph), `genus` (neither, but the reference names its genus: the lineage down to the genus, no species), `taxid` (MIDORI2's
own NCBI taxid of the species; format 5), `-` (none:
the lineage `-`). Names are compared without case, `_` as a space and a `(Fungi)` after a genus. A reference's records
of an organelle (PR2's `:plas`, `:mito`; KSGP's chloroplast, `plas` and `mito` names) and its names that name no species
(`sp.`, `Genus_X`, accessions, `?`) are not taken. A name a reference files under several lineages (a homonym of
another kingdom) takes the lineage that shares the most names with NCBI's lineage of the species, then the one of the
most records. The labels are a name match, not a placement: a user that names species by its own rules (protal's KSGP
rules) can compare its name with these. Until format 7 a row's taxid could be above species (a published read labelled
by its genus).

## crossrefs.tsv (format 5)
Each species' ids in other taxonomies and databases, one row per id: `taxid` (the species'), `reference`, `id`, `name`
(the name the reference gives it), `match` (how it was found):
- `OTT`: the Open Tree of Life's taxon (Open Tree Taxonomy 3.7.3), found by its NCBI taxid (`taxid`): no name matched.
- `GBIF`, `WoRMS`, `IRMNG`, `IndexFungorum`: the ids Open Tree gives the same taxon (`ott`): GBIF's backbone key, ...
- `UNITE`: UNITE's species hypotheses (SH codes) of the species' name or a synonym (`name`).
- `BOLD`: BOLD's BINs of the species' name or a synonym (`name`), where the build was given a BOLD data package
  (`--bold_tsv`; BOLD's bulk downloads need a login).

## reference_screen.tsv (optional)
Since 2026-11-10, where the build was given MIDORI2 files (`--midori2`) and has minimap2 and vsearch: the records of
those files the reference screen calls (`eukore/refscreen.py`; [methods.md](methods.md#the-reference-screen-since-2026-11-10)),
one row per record and gene file. A record with `action` `drop` names no species in `species.tsv`; the others do.
Since 2026-11-16 the screen screens one record of each species and gene (its longest of the gene's length, ACGT and,
of a coding gene, with a reading frame: [methods.md](methods.md)), so the table lists calls of those alone. A
reader takes a package with or without the table. `tools/screen_reference.py` writes the same calls as KSGP's lists
(`drop.tsv`, `trim.tsv`, `review.tsv`) and the files without the dropped records, for a user of MIDORI2 itself.

| column | meaning |
|---|---|
| `reference` | `MIDORI2` |
| `record` | the record's name in its file (`MG559732.1.<1.>690`: accession, version, span) |
| `gene` | its file's gene, by the organelle genes' names (`COX1`, `CYTB`, `SSU`, `LSU`, ...; `organelle/genes.tsv`'s) |
| `taxid`, `species_taxid` | the NCBI taxid MIDORI2 gives it; its species |
| `length` | its bases |
| `call` | `misnamed` (another clade's gene under its name: a contaminant, a misidentified specimen), `chimera` (a piece of another clade's gene in it), `other_gene` (another gene, whole or a piece), `weak` (doubtful: one of two records is misnamed and which is not told, or a piece that is not certain) |
| `action` | `drop` (left out), `trim` (cut to `keep_start`-`keep_end`: its own part), `review` (kept as it is) |
| `keep_start`, `keep_end` | the part kept of a cut record (1-based, inclusive), else `-` |
| `clade` | the clade its sequence is another's: NCBI's first rank of phylum, class and order at which it parts from the record's (`order Lepidoptera`); the other gene of an `other_gene` |
| `label_clade` | the record's own clade at that rank |
| `identity` | the identity (%) of its nearest record of that clade (or gene), over a window of 300 bases |
| `relatives`, `own_clade` | over the windows that clade claims: the mean identity of that clade's relatives (its second-best species under 97%), and of the record's own clade's nearest record; `-` for an `other_gene` |
| `windows` | its windows (300 bases every 50) by what they are: `foreign`, `undecided`, `own`, `gene`, `none` |
| `layout` | the stretches of windows in the record's order (`own:0-600 foreign:450-900`: 0-based starts and ends) |
| `targets` | the records nearest its foreign stretches (RefSeq's as `<accession>_<gene>`, else MIDORI2's names) |
| `reason` | the call in words |

## prokaryote_screen.tsv (format 8)
Since 2026-11-28 (where the build had GTDB's sketches, which the fetch stage downloads, and sourmash; or added by
`--stage amend`): every BUSCO and marker copy whose window (its contig 50 kb either side, as the genome's run kept it)
shares a k-mer of 31 with a genome of GTDB's species representatives (r226: 143,384 sketches, scaled 1,000; since
format 9 r232's too, 199,923 genomes, a genome of both releases once, from r232's sketch; r232's hashes are those
of sourmash sketches as YACHT's index of them on Zenodo holds them, sourmash publishing none), a row each
(`eukore/prokaryote_screen.py`). The window's k-mers are hashed as sourmash hashes them; a hash of a run of one to
six bases repeated, of fewer than 12 distinct triplets (`CAAA..A`), or held by GTDB genomes of more than 3 phyla
(conserved rRNA and tRNA k-mers) is no evidence; nor, since 2026-11-30, a hash of a copy's own span that copies of
species of more than 2 phyla hold (NCBI phylum; without one, the taxon two below Eukaryota): a conserved eukaryote gene's
k-mer that a GTDB genome holds as eukaryote DNA (the DB0.5 build flagged 143 species' histone H3 on one GTDB genome
by one such hash, 34 species' TEF1 on another); a contaminant contig's flanks count whatever eukaryotes hold them (the
copy is judged again without those hashes; `eukaryote_hashes`). Two genomes at ANI a share a^31 of their k-mers (95%: 0.20, 99%:
0.73); a eukaryote's gene and a prokaryote's homologue of it (50-70% alike, accepted since 2026-11-05) share none. A copy
is flagged (`flagged` t, `busco/copies.tsv`'s `prokaryote` given) where one GTDB genome holds 10% or more of its
window's hashes and 2 or more (the window is that genome's DNA, or its species', at 93% ANI or more over a whole window
of it), or, in a window of 4 hashes or fewer (a contig or transcript of a few kb), half of them. A flagged copy is of
one of two `kind`s: `contaminant` (`low`, flag `prokaryote`): the window is a bacterium's DNA in the eukaryote's
assembly; `eukaryote_in_gtdb` (`medium`, flag `prokaryote_mag`): the copy has introns, or its contig holds another
copy that has (never in a transcriptome, since 2026-11-30: a transcript's pieces are no introns), and the GTDB genome is not an isolate's (a MAG, a single cell's, an environmental sample's): the GTDB
genome holds the eukaryote's contig, binned with it, and the copy is the eukaryote's own gene (Nannochloris sp. RS's
contig QAXA01000085.1, with a 3-exon BUSCO, is in the MAG UBA4466). A reader that wants no copy a GTDB genome shares
leaves out both flags. Rows not flagged hold a few shared hashes (a short stretch of a bacterium's DNA in a eukaryote
contig, a transfer, an insertion; ~1% of a window's hashes): to look at, not acted on. A window of a few hundred bases
(a short transcript) holds no hash at this scale and cannot be screened.

| column | |
|---|---|
| `accession`, `species_taxid`, `set`, `locus` | the copy: its genome, species, locus set (`busco`, `markers`) and locus |
| `contig`, `window` | its contig and the window's span on it (1-based, inclusive) |
| `window_hashes` | the window's hashes (its k-mers under GTDB's sketches' max_hash: about one in 1,000) |
| `prokaryote_hashes` | of them, those any GTDB genome holds |
| `top_hashes`, `share` | those the GTDB genome holding most holds, and their share of `window_hashes` |
| `ani_estimate` | share^(1/31): the ANI of window and genome where the whole window is that genome's (a floor where part is a eukaryote's) |
| `copy_hashes`, `copy_top_hashes` | the copy's own span's hashes, and those the genome holds |
| `exons` | the copy's exons (`busco/copies.tsv`'s): a copy with introns in a GTDB genome is a eukaryote's gene that genome holds (a MAG binned with a eukaryote's contig: `gtdb_category`), not a bacterium's |
| `gtdb_accession`, `gtdb_taxonomy` | the GTDB genome holding most and its GTDB taxonomy (`d__Bacteria;...;s__Brucella melitensis`) |
| `gtdb_category` | its NCBI category: `isolate`, `derived from metagenome`, `derived from environmental sample`, `derived from single cell` |
| `flagged` | `t` where the copy is flagged, else `f` |
| `kind` | a flagged copy's: `contaminant` (`low`, `prokaryote`) or `eukaryote_in_gtdb` (`medium`, `prokaryote_mag`); `-` where not flagged |
| `eukaryote_hashes` | (since 2026-11-30) the copy's own hashes left out as eukaryote DNA: copies of species of more than 2 phyla hold them; the other columns count without them (`0`: none; the genome stays named where none is left) |

## genomes.tsv
The species' genomes and their other assemblies:

| column | |
|---|---|
| `accession` | GenBank accession; `EUK_<taxid>` for a species' no-assembly records |
| `fetched` | the assembly its calls were made from: the RefSeq copy where the genome had one when it was fetched (RefSeq screens eukaryote genomes for contamination); since 2026-12-23 by its sequences' names, until then the plan's |
| `species_taxid`, `taxid` | NCBI's |
| `organism`, `strain` | as NCBI names them |
| `level`, `genome_size`, `contigs`, `category` | the assembly's (`category`: isolate or derived from metagenome) |
| `flags` | NCBI's reasons it would not take the assembly into RefSeq (`excluded_from_refseq`), and NCBI's quality reports' (`FCS-GX: mostly foreign`, `FCS-GX: contaminated`, `ANI: failed`, `ANI: inconclusive`; see below), comma-separated |
| `ftp` | the assembly's folder on NCBI's FTP server |
| `source` | as `species.tsv`'s; `assembly` for a further assembly of the species (no copies), `intraspecific` for one the barcode gap's panel ran (its copies in `intraspecific/`; format 5), `merged` (since 2026-11-20) for the genome of an isolate-named species merged into this named species (below) |
| `representative` | `t` for the species' genome |
| `loci` | BUSCO genes called in it |
| `rrna_18s`, `rdna_units`, `rdna_complete`, `rdna_contigs` | its 18S spans, rDNA units (from the 18S to the 28S), units with a whole 28S, and the contigs holding units, as `rrna/` found them in the assembly: copies in the assembly, a lower bound of the copies in the genome (an rDNA array is usually collapsed in an assembly); `-` where its rRNA was not searched |
| `rdna_copies_reads`, `mt_copies_reads`, `pt_copies_reads` | optional (a package `tools/rdna_depth.py` has measured): rDNA units, mitochondrial and plastid genomes per haploid nuclear genome by its reads' depth (`depth.tsv`, rounded); `-` where not measured |
| `local` | the genome's file in the build's kept genomes (`genomes/<accession>.fna.gz` beside the package), `-` where it is not kept |
| `gencode` | NCBI's nuclear genetic code for its taxid, the table its BUSCO copies were called and are translated by (format 5) |
| `duplicated_share`, `dup_identity_median`, `duplication` | of its BUSCOs called (Single or Duplicated) the share Duplicated; the median `dup_identity` of those; `haplotypes` (15% or more Duplicated, their copies 99.5% alike or more: an assembly holding both haplotypes of a diploid, or a recent hybrid), `haplotigs` (since 2026-11-10: 15% or more Duplicated, 95% to under 99.5% alike, and a copy of them on a contig under a quarter of the Single copies' median contig far more often than a Single copy lies on one: an assembly not purged of the second haplotype of an outbred diploid; `wgd_or_polyploid` until then), `wgd_or_polyploid` (15% or more Duplicated, less alike than 99.5% and not `haplotigs`: a whole-genome duplication, a polyploid, an older hybrid, or two haplotypes of an outbred diploid assembled equally long, which identity and contig lengths do not tell from a recent polyploid), `low` (under 15%), `-` (under 20 BUSCOs called, or a genome run before 0.2). A heuristic: read it with the genome's size and the species' biology (format 5) |
| `introns`, `introns_per_kb_cds`, `median_intron_length` | its BUSCO copies' introns (`busco/introns.tsv`): their number, per kb of the copies' coding sequence, their median length (format 5) |
| `genome_record`, `foreign_copies`, `foreign_source` | what made its calls (Eukore's genome record, `genomes.GENOME_RECORD`: 1 for a run before 2026-11-09, 2 since, 3 since 2026-11-14 (split copies joined); a build runs a genome of an older one again unless `--reversion` keeps its calls); its copies another clade's (`own_species` f); the NCBI taxid of those clades' lowest common ancestor, `-` (format 6) |
| `expected_loci`, `complete_expected`, `tier` | (format 7; `eukore/tiers.py`) its group's expected BUSCOs (those found in half or more of the group's whole assemblies, at least 3 of them; else every BUSCO); its share of them Single or Duplicated; its tier: `genome`, `draft` (contigs under 5 kb on average), `transcriptome`, `poor` (under half its expected BUSCOs whole), `partial` (NCBI's partial genome, or small for its clade, holding under half its expected BUSCOs whole; since 2026-11-15, until then whatever it held), `contaminated` (one of NCBI's excluded assemblies, taken where every assembly of its species is: `flags` `excluded (the species' only assemblies)`, until 2026-11-15 `excluded, the species' only assemblies`, which the comma split and no genome was given this tier). The copies of a poor, partial or contaminated genome are left out of the package (`--keep_poor_genomes` keeps them, flagged `poor_genome`, low); a draft's are flagged `draft_genome` (medium). A genome with 10 or more copies another clade's has `foreign copies` among its `flags` |
| `type_material` | NCBI's relation of the assembly to its species' type material, as `species.tsv`'s, `-` for none (format 5) |
| `expected_clade` | (format 9, since 2026-12-09) the group or clade whose expected BUSCOs `expected_loci` counts: its group's (`data/supergroups.tsv`), `all` where the group has under 3 whole assemblies, or an NCBI clade below its group whose own whole assemblies (3 or more) hold under half of the set it would take: that clade's own set (its BUSCOs found in half or more of them, 10 at least), the deepest such clade's. Fornicata's (Giardia, Spironucleus) is one: its genomes held 26-47% of Metamonada's set, and all were `poor` until then; `-` for a genome not a representative |
| `gencode_check`, `gencode_codons`, `best_table` | its code checked against its BUSCO genes ([methods.md](methods.md)) on the codons nuclear codes are known to read otherwise (the stops TAA, TAG, TGA and CTG): `agrees`, `differs:<codon>><amino acid>,...` (NCBI's table reads them otherwise than the genes' conserved positions do; `<stop>>*` since 2026-11-11: a stop the table reads as an amino acid at 1% or less of that amino acid's other codons inside the copies, 200 or more: unused, a stop), `undecided` (too few codons at conserved positions); of those four, the ones seen at 10 conserved positions or more (a stop at 5: under its own reading it is at none; a stop not seen is a stop; a CTG not seen is not judged: CTG-clade yeasts avoid it), `-` for none; the NCBI table that fits them best (NCBI's own where it fits as well, a stop called unused read as a stop; `-` where undecided). Every codon's evidence is `metadata/codons.tsv.gz` (format 5) |

A species' genome is NCBI's best by Eukore's ranking: never one NCBI flags as contaminated, of an unverified source
organism, misassembled, chimeric or of low quality, nor one NCBI's FCS-GX screen finds 50% or more another organism's
(`FCS-GX: mostly foreign`) or that fails NCBI's ANI species check (`ANI: failed`; Saccharomycotina); another flagged
one, or a metagenome's, only without better (`FCS-GX: contaminated`: 1% or more contaminant, or 100 kb or more of
another eukaryote's sequence; `ANI: inconclusive`); then a RefSeq reference, then a representative genome; then the
better assembly level, one FCS-GX finds no contaminant in, the fewer contigs per megabase, the newer. FCS-GX's summary
is the fetched assembly's (its RefSeq copy where it has one).

Since 2026-11-20 an NCBI species named for an isolate (`Saccharomyces sp. M14`, `Blastocystis sp. NMH`) whose genome is
a named species' of its genus (95% ANI or more by the genomes' sourmash sketches, 70% of it or more held in the named
species' genome: [methods.md](methods.md#species-named-for-an-isolate-merged-since-2026-11-20)) is no species of the
package: its genome is a further genome of the named species, `species_taxid` the named species', `representative`
f, `source` `merged`, its own NCBI `taxid` and `organism` kept (its other assemblies, `source` `assembly`, with it). The
named species keeps its representative. The merged genome's copies stay in `busco/` and `markers/` under its own
accession (`busco/loci.tsv`'s figures count the species' representative alone), its rRNA records and organelle genes
are the named species' (their `species_taxid`; their `taxid`, NCBI's label, kept), and it has its rows in
`copy_numbers.tsv.gz` and `metadata/` as a species' genome has. `metadata/species_merges.tsv` lists each merge and the
pairs left to review (named species of one genome, hybrids).

## copy_numbers.tsv.gz (format 5)
Since 2026-11-08: every species' genome's copy numbers in one long table, a row per genome and element, for a reader
to pivot into a genome-by-element matrix. The same counts are in the files each element's own folder holds; this
table puts them side by side, with the zeros (a locus searched and not found).

| column | |
|---|---|
| `accession`, `species_taxid` | the genome (`genomes.tsv`'s; a species' genome only, not EukDetect2's records; since 2026-11-20 a genome merged into a named species too, under that species' taxid) |
| `set` | `busco`, `markers`, `rrna`, `mitochondrion`, `plastid` |
| `element` | a BUSCO or marker locus (each one the genome was searched for: a genome run before a locus was has no row of it); `rDNA_unit`, `18S`, `5.8S`, `28S`, `5S`; `molecules` (the assembly's sequences its FASTA titles name that organelle), an organelle gene (`organelle/genes.tsv`'s `gene`, of source `assembly`: found on the genome's own molecules); `genome` (by reads) |
| `copies` | basis `assembly`: a locus' complete copies (`copies.tsv`'s `copies`; 0 for a Fragmented or Missing one), the rRNA's (rDNA units; 18S spans alone or in units, and a unit's 18S shorter than an 18S span, at a contig's end, as partial; the units' 5.8S, 28S and inline 5S: 5S arrays apart from the units are not extracted), the organelle molecules, an organelle gene's copies on them (a plastid's inverted repeat: 2); basis `reads`: copies per haploid nuclear genome (`depth.tsv`'s `rdna_copies_reads`, `rdna_18s_copies`, `mt_copies_reads`, `pt_copies_reads`) |
| `partial` | a Fragmented locus' fragment (1), rDNA units and 28S without a whole 28S, a partial organelle gene; `-` by reads |
| `basis` | `assembly`; `transcripts` for a transcriptome (TSA: a locus' copies are its isoforms, not genes); `reads` (rows `tools/rdna_depth.py table --into_package` adds and replaces) |

Copies in an assembly are a lower bound of the genome's: an rDNA array collapses to a few units, haplotypes may be
collapsed or kept (`genomes.tsv`'s `duplication`), and a family marker's copies (actin, H3, ...) are those nearly as
alike to its queries as the best (miniprot's alignments of 95% of a query's best score, 10 of each): its gene
family's near members, not all of them. The manifest's `counts.copy_numbers` gives its rows per set.

## busco/
Every BUSCO gene of BUSCO's eukaryota_odb12 (129 at its 2026-05-22 release) called in every species' genome.
- `loci.tsv`: per BUSCO how widely the package's species hold it, for a user to choose its loci by:

| column | |
|---|---|
| `locus` | the BUSCO (an OrthoDB eukaryota id, `<group>at2759`) |
| `name` | OrthoDB's name of it |
| `cutoff`, `hmm_length` | BUSCO's score cutoff, the length of its HMM |
| `species` | species with a genome in the package searched for the locus (since 0.2.2: a genome run before a marker was added counts for it nowhere, not as one without it) |
| `called`, `duplicated`, `fragmented` | species whose genome holds it complete (Single or Duplicated); of them Duplicated; species with a fragment alone |
| `call_rate` | `called` over `species`: every record, transcriptomes too |
| `genomes`, `genome_call_rate` | since 2026-11-10: the species searched whose record is a genome assembly (not a transcriptome, `tsa`, nor EukDetect2's records, `no_assembly`), and the share of them holding the locus complete; `-` for none |
| `transcriptomes`, `transcriptome_call_rate` | since 2026-11-10: the species searched whose record is a transcriptome, and their share: a BUSCO a transcriptome misses is a gene not expressed, not one lost |
| `genome_call_<group>` | since 2026-11-10: `genome_call_rate` within each group that has such a species |
| `call_<group>` | the call rate within each group of the package's species (`species.tsv`'s `group`: Vertebrata, Metazoa, Fungi, Viridiplantae, Stramenopiles, Alveolata, Rhizaria, ...; until format 4 `call_<supergroup>` of its eleven supergroups, SAR one of them) |
| `median_length`, `median_cds_length`, `median_protein_length` | of its complete copies |

- `copies/<locus>.fna.gz`: one record per genome, `>accession`, the copy whole: the genome from the gene's first codon
  to its last codon, all introns, on the gene's strand, upper case, nothing masked.
- `cds/<locus>.fna.gz` (format 5): the same records' coding sequences: the exons joined, the bases of miniprot's
  frameshifts left out (`features.tsv`'s `frameshift`), the stop codon kept.
- `proteins/<locus>.faa.gz` (format 5): their proteins, translated by the genome's table (`genomes.tsv`'s `gencode`),
  the stop that ends them left out; an internal stop is `*` (`copies.tsv`'s `internal_stops`).
- `copies.tsv`: per copy how it was called and checked.

| column | |
|---|---|
| `accession`, `locus` | the copy |
| `status` | `Single` (one complete copy in the genome), `Duplicated` (several: the best is the copy), `Fragmented` (its HMM alignment covers less than 80% of the profile); the shipped model's: since 2026-11-10 a locus whose annotated or recovered model is complete is `Single` where miniprot's own was a fragment |
| `contig`, `contig_length`, `start`, `end`, `strand` | where it lies in the assembly (1-based, inclusive) |
| `length`, `cds_length`, `exons` | of the copy; of its coding sequence; its exons |
| `identity`, `coverage` | miniprot's identity and the share of the query protein aligned (of miniprot's own model also where `model` names an annotation: the annotated model is not aligned to the query) |
| `hmm_score`, `cutoff`, `hmm_coverage` | its translation's score against the locus' BUSCO HMM, BUSCO's cutoff, the share of the profile aligned; since genome record 4 (2026-11-15) over the share its query protein (a BUSCO dataset protein) aligns itself, at least 0.5, at most 1: `Single` and `Duplicated` mean 0.8 or more of it, as for the markers |
| `copies` | complete copies of the locus in the genome |
| `query` | the dataset protein that placed it (`<busco>_<taxid>_<id>`, or an ancestral variant; `<busco>_self` for the rescue pass' self protein) |
| `rescued` | `t` where the rescue pass called it (its HMM in the genome's six-frame ORFs placed it; [methods.md](methods.md)), `f`, or `-` for a genome run before 2026-11-06 |
| `model` | where its exons come from: the genome's own annotation, its translation confirmed by the HMM (`ncbi`, `veupathdb`, `ensembl` or `toga2`; [methods.md](methods.md)), `miniprot`, `joined` (since 2026-11-14, genome record 3: miniprot's alignments of pieces of the gene on several contigs of a fragmented assembly, which tile its protein in order and reach their contigs' ends, joined in that order with 100 N between two, a `join` feature; its `contig`, `start`, `end`, `strand` the best piece's), or `-` for a genome run before 2026-11-06 |
| `protein_length` | of its translation |
| `window_class` | tiara's class of the 50 kb around it (`eukarya`, `bacteria`, `archaea`, `organelle`, `unknown`), `-` where not classified |
| `fcs` | NCBI FCS-GX's call over the copy (`ACTION:division:top taxon`, its action `EXCLUDE`, `TRIM`, `FIX` or `REVIEW`), `-` for none or where not screened |
| `own_species` | `t`, `f` or `-`: its coding sequence's nearest copies of other species agree with its NCBI lineage to the family or deeper; or, at 90% or more, are known to part from it at the class or above (a phylum or class both name and differ in, else two groups; since format 6 two lineages that name no such rank to compare are not), its owner told (below): another clade's gene, a contaminant, a misidentified genome |
| `same_as` | the NCBI taxid of the lowest common ancestor of the species with a copy 99% identical to it, `-` for none; of those among its search's first 32 hits, so that where more species than that share the sequence the ancestor can be too narrow |
| `length_check` | `short`, `long` (its protein under 0.75 or over 1.33 times the median of its relatives', its 3 or more hits of other species; else under 0.5 or over 2 times its locus' median; until format 6 its locus' bottom or top 5%, a tenth of every locus whatever its lengths), `ok` |
| `contig_edge` | bases from the copy to its contig's nearer end: a copy at an end may be cut, or joined to another sequence |
| `gaps` | runs of 10 Ns or more in the copy (assembly gaps: a misjoin's mark) |
| `confidence`, `flags` | `high`, `unverified`, `medium` or `low` ([the tiers](#confidence-tiers-format-6); `unverified` since format 6), and why (comma-separated, `-` for none; below) |
| `internal_stops` | stop codons inside its protein by the genome's table (a pseudogene, a frameshift miniprot did not see, or a genetic code NCBI's table does not give: `genomes.tsv`'s `gencode_check`; format 5) |
| `dup_identity` | a Duplicated copy's nearest other complete copy in the genome: the identity of their coding sequences (vsearch, %), `<50` where none is 50% identical; `-` for a Single or Fragmented copy, or a genome run before 0.2 (format 5) |
| `cds_check` | its coding sequence (as `cds/` holds it) against the protein its HMM confirmed: `clean`; `recovered` (the best HMM score's alignment was not clean, another alignment of the gene, or one made again on its place, is and was confirmed: it is the copy); `stops` (a stop inside its translation); `mismatch` (its translation is not that protein: under 90% of its 5-mers in it); `-` for a genome of genome record 1 (format 6; [methods.md](methods.md)) |
| `cross` | the species of another clade whose genome holds this copy's sequence (90% or more): for a copy another clade's (`own_species` f), its source; for an undecided one, the other holder; else `-` (format 6) |
| `choice` | how the copy was chosen among a Duplicated locus' complete copies: `hmm` (the best HMM score's, as before format 6), `lineage` (another, whose own-species verdict fits its lineage where the best one's did not; format 6) |
| `prokaryote` | its window a GTDB genome's (format 8; [prokaryote_screen.tsv](#prokaryote_screentsv-format-8)): `share:top/window hashes:GTDB accession:GTDB species` (`0.73:73/100:RS_GCF_000007125.1:s__Brucella melitensis`: 73 of its window's 100 hashes that genome's), `-` for none, where not screened (the manifest's `inputs.prokaryote_screen` `null`) or for a copy chosen by `lineage` (its window was not the one screened); the flag says which kind: `prokaryote` (`low`, a contaminant's copy) or `prokaryote_mag` (`medium`, the eukaryote's own gene a GTDB MAG holds) |

A copy is `low` where a check calls it another organism's or not the locus: `own_species` (f), `prokaryote` (format 8:
its window a GTDB genome's), `fcs` (FCS-GX's EXCLUDE,
TRIM or FIX), `window_prokaryote` (tiara's bacteria or archaea), `paralog` (format 6: a marker copy whose best profile
is a decoy's, EFL called as EF-1a by a genome run before that decoy). It is `medium` where something may be wrong:
`fragmented`, `duplicated` (since 2026-11-10 not in a genome whose `duplication` is `haplotypes`, `haplotigs` or
`wgd_or_polyploid`: two copies are that genome's truth, its `status` and `copies` still say so), `rescued` (the rescue
pass': its span may fall short of the gene's ends), `joined` (its `model` joined: pieces on several contigs, their
order inferred; since 2026-11-14), `length_short` or
`length_long`, `gap`, `contig_edge` (under 1,000 bases), `window_organelle`, `fcs_review`, `transcript`, `prokaryote_mag`
(format 8: a GTDB MAG holds the eukaryote's gene), and since
format 6 `internal_stops`, `cds_mismatch` and `cross_shared` (its sequence held by another clade's genome too, and
neither clade's other species tell whose it is). It is `unverified` where none of these holds but `own_species` is `-`
(`own_species_undecided`; `medium` until format 6). Else `high`.

A sequence two clades' genomes hold goes to its owner (format 6; until then both copies were `f`, the true owner's
too): the clade whose other species hold it nearer; where neither holds it near, not the clade that holds the locus as
another sequence; else undecided (`cross`, `cross_shared`). A genome with 3 or more copies another clade's of one
phylum has its undecided copies shared with that phylum called `f` too (`genomes.tsv`'s `foreign_copies`).

- `features.tsv`: per copy its exons and introns, the assembly's soft-masked runs of 20 bases or more
  (`soft_masked`), its low-complexity runs (`low_complexity`: DUST's score over 20 in 64-base windows) and its
  assembly gaps (`gap`: runs of 10 Ns or more).

| column | |
|---|---|
| `accession`, `locus` | the copy |
| `kind` | `exon`, `intron`, `soft_masked`, `low_complexity`, `gap`, `frameshift` (bases inside an exon that miniprot's frameshift leaves out of the coding sequence; since 2026-11-06; since 2026-12-23 also a gap under 10 bases in an annotated model's CDS, until then an `intron`), `join` (the N between two pieces of a joined copy, `model` joined; since 2026-11-14) |
| `start`, `end` | on the copy |

A copy failing a check is kept and flagged, so that a user chooses.

- `introns.tsv` (format 5): every intron of the copies, with its place in the gene as its locus' HMM match state
  (each protein aligned to BUSCO's HMM by hmmalign), so that introns compare across species.

| column | |
|---|---|
| `accession`, `locus`, `intron` | the copy, the intron's number in it (from the gene's start) |
| `start`, `end`, `length` | on the copy, as `features.tsv`'s intron |
| `phase` | the coding bases before it, mod 3: 0 between codons, 1 or 2 inside one |
| `donor`, `acceptor`, `class` | its first and last two bases; `GT-AG` (the major spliceosome's), `GC-AG`, `AT-AC` (most minor-spliceosome introns), `other` |
| `u12` | `t` where it looks like a minor-spliceosome (U12) intron: its 5' end `[AG]TATCCTT` and a branch point `TCCTT[AG]A[CT]` 8 to 40 bases from its 3' end, one difference allowed in each; else `f` |
| `aa_position` | the protein residue it falls in or before (0-based) |
| `hmm_position` | that residue's match state on the locus' HMM, `-` where the residue is in an insert |
| `site` | its site of the locus (`intron_sites.tsv`): `<hmm_position>.<phase>` of the site's most common place; introns of one phase a match state apart are one site |

- `intron_sites.tsv` (format 5): per locus and site, how widely its genomes hold an intron there: `locus`, `site`,
  `hmm_position`, `phase`, `genomes` (holding one), `share` (of the genomes whose copy was aligned), `share_<group>`
  (within each group, as `loci.tsv`'s `call_<group>`).

## markers/ (format 5)
Eukore's own marker loci (`data/markers.tsv`, `eukore/markers.py`): classic phylogenetic and barcode genes that are not
BUSCOs, because OrthoDB groups each with its paralogs or lineages duplicated it ([loci.md](loci.md)). Two kinds:
- `clean`, an ortholog apart from its old paralogs: `RPB1` and `RPB2` (RNA polymerase II's two largest subunits),
  `EF2` (EF-2) and `TEF1` (EF-1α);
- `family`, a multigene family whose best copy is taken (its `Duplicated` is its nature, no `confidence` flag):
  `TUB2` (β-tubulin), `ACT` (actin), `HSP90` (cytosolic HSP90), `GAPDH` (glycolytic GAPDH) and `H3` (histone H3).

Each is defined by KEGG KOfam profiles of the ortholog and of its paralogs (decoys: RNA polymerases I, III, IV and V's
subunits for RPB1 and RPB2; the U5 snRNP GTPase, mitochondrial EF-G and RIA1 for EF-2; eRF3, HBS1 and EF-Tu for EF-1α;
α, γ, δ and ε tubulin for β-tubulin; the actin-related proteins ARP1 to ARP10 and the actin-likes for actin; GRP94 and
TRAP1 for HSP90, which also take the plastid's and mitochondrion's HSP90; the Calvin cycle's GAPA/B, the spermatogenic
and the NAD(P) GAPDHs for GAPDH; CENP-A for H3): a region whose best profile is a decoy's is not the marker. A copy's
`hmm_coverage` is read over its profile's span share (`hmm_spans`: KOfam's profiles are longer than the proteins they
model), so that `complete` means for a marker what it means for a BUSCO. Their copies are called as the BUSCOs' are,
in genomes (introns and all) and transcriptomes, and the folder holds the same files as `busco/`: `loci.tsv` (its
`name` the marker's, `cutoff` the set's), `copies/`, `cds/`, `proteins/<locus>.*.gz`, `copies.tsv`, `features.tsv`,
`introns.tsv`, `intron_sites.tsv`. `genomes.tsv`'s `loci` counts both sets, its `duplication` the BUSCOs alone; the
manifest's `counts.marker_loci` the markers.

## rrna/
- `records.fna.gz`: every record, `>record`, uncut.
- `prokaryote_ssu.tsv`, `prokaryote_ssu.fna.gz` (since 2026-11-19, format 7): the records whose 18S Rfam's bacterial or
  archaeal SSU model scores best (`ssu_model` `bacteria` or `archaea`: a contaminant's 16S on another contig of the
  assembly, a symbiont's in a transcriptome, an organelle's SSU on a contig not titled so), with `records.tsv`'s
  columns and flags (`ssu_prokaryote`, `low`). They are no species' record: not in `records.tsv`, `regions.tsv` or
  `amplicons.tsv`, nor counted in `species.tsv` (a species known by such a record alone is not in the package); the
  manifest counts them (`rrna_prokaryote_ssu`). Until then they stayed among the records, `low`.
- `records.tsv`:

| column | |
|---|---|
| `record` | its name: `<accession>_rDNA_<n>`, `<accession>_18S_<n>`, `EUK_<EUKARYOME id>`, `ROD_<variant id>`; since format 7 a record of EUKARYOME's SSU set `EUK_<its id>`: `EUK_EUK1194901`, `EUK_AB353770` (an INSDC accession), `EUK_GCA_000340665` (a genome's 18S, `_dup1` its next), `EUK_UDB014743` (UNITE's). Names are unique and stay while EUKARYOME keeps its ids |
| `kind` | `rDNA` (an operon) or `18S` (an 18S span alone) |
| `taxid`, `species_taxid` | NCBI's; a record labelled above species (format 7: a genus, family, order, ... and Eukaryota, 2759, for a lineage of EUKARYOME's own NCBI names none of) has its taxon's in both |
| `accession` | its genome; a published record's own INSDC accession (`AB353770`) or assembly where its source names one, not in `genomes.tsv`; `-` for a read without one. `source` tells: `genome` is the package's |
| `source` | `genome`, `curated_unit`, `EUKARYOME`, `ROD` |
| `regions` | `name:start-end,...` in order on the record, 0-based, the end excluded: `18S`, `ITS1`, `5.8S`, `ITS2`, `28S`; a region not found is absent (an ITS2 not found lies at the 28S' start: flag `its2_in_28s`, below). They run on from each other, without a gap, from the first's start to the last's end: the record's rRNA. A genome's record starts at 0 and ends at its last region's end. A published read may keep a few bases beside it (below): the bases of a primer before barrnap's 18S, up to 50 bases not searched again, the 10 bases and model positions kept beside a flank cut off, a flank flagged `flank`, or after a partial 28S the read's own 28S bases the model does not align. A published read's record is the read on its unit's strand (reverse-complemented where its unit lies on -), its regions on it. Until 2026-11-20 a unit's record held the 5S of the spacer beside it (within 3,000 bases after its 28S, else before its 18S) as a region, and the spacer between them in no region |
| `length` | of the record |
| `lsu_complete` | `t` where barrnap's 28S hit covers its whole model |
| `ambiguous`, `homopolymer` | the share of non-ACGT bases; the longest one-base run |
| `type` | its 99% 18S type within the species (`1`, `2`, ...) |
| `own_species` | `t`, `f`, or `-`: whether its nearest records of other sources agree with its NCBI lineage to the family or deeper (a genome's contaminant rDNA fails; a genome's copies searched as one per 99% type, so that its own do not fill the hits; its own assembly's records in another source, ROD's, are its own: format 6), `f` by the 18S' own rule (since 2026-11-10; until then `busco/copies.tsv`'s): 97% or more like species all of another class or phylum, its own clade's nearest record (the deepest of its family, order and class another record is of) 2 points or more under that, and the other clade's other species holding it nearer (or that species alone in its clade and its own clade holding nothing 90% like it); a lineage with no record of its class beside it only at 99.5% or more to another phylum's species whose clade holds it too. Of each species the best hit counts; the clades that tell the owner are searched alone where the first 32 hits held none; an 18S with introns is compared as its exons and as its span. A published read's (EUKARYOME's, ROD's; since 2026-11-10, until then `-`) against the genomes' records alone: its source's other reads, labelled by the same hand, vouch for nothing. A read labelled above the groups (Eukaryota, 2759; Opisthokonta) counts neither for nor against a species below its taxon, and that label alone makes it no other clade's (since 2026-12-23) |
| `screen` | the part screen's flags: `-`, or `part:rank,...`, each a part (`18S`, `junction`, `28S 5'`, `28S 3'`) whose nearest records of other genomes are another clade's at that rank (`kingdom` .. `family`). Since 2026-12-23 the `28S 5'` of a record flagged `its2_in_28s` is not screened, nor the kingdom of a read labelled above the kingdoms |
| `label_from` | how its taxid was found: `assembly`, `rod_taxid`, `eukaryome_name`, `eukaryome_genus`; since format 7 `eukaryome_upward` (by the deepest of its label's family, order, class, phylum, kingdom NCBI names, a EUKARYOME name of a deep lineage by data/eukaryome_names.tsv's NCBI name; else Eukaryota). A taxon not a eukaryote's (a genus a bacterium shares) is never taken |
| `contig`, `start`, `end`, `strand` | a genome's record: where it lies in the assembly (1-based, inclusive; the 18S span's, or the unit's from its first region to its last); `-` for a published read |
| `contig_edge` | a genome's record: bases to its contig's nearer end |
| `introns` | the 18S's introns on the record (`18S:start-end,...`: the gaps between barrnap's 18S pieces), `-` for none; the 18S region spans them |
| `gaps` | runs of 10 Ns or more in the record |
| `confidence`, `flags` | `high`, `unverified`, `medium` or `low`, and why (below) |
| `cross` | the species of another clade whose record holds its 18S: an `f`'s source; an undecided record's other holder where its own clade's nearest 18S is 2 points or more under it or the two are 99.5% alike (format 6; the 18S' own rule since 2026-11-10) |
| `ssu_model` | the SSU model of Rfam that scores its 18S best (cmsearch of the profile HMMs of RF01960 and RF02542, eukaryote, RF00177, bacteria, RF01959, archaea; a prokaryote model by 20 bits over the eukaryote's best): `eukarya`, `bacteria` or `archaea` (a bacterium's, a mitochondrion's or a plastid's SSU: `low`, and since 2026-11-19 in `prokaryote_ssu.tsv`, not here), `-` where none scored it or not measured (format 6) |
| `via` | format 7: the EUKARYOME file a published record comes from, `EUKARYOME_long` (its long reads) or `EUKARYOME_SSU` (its SSU set), else `-` |
| `source_label` | format 7: a published record's own label as EUKARYOME gives it (`k__..;g__Genus;s__epithet`, `unclassified` for an unnamed rank), else `-` |
| `telomere` | format 7: its longest run of a telomere repeat (6 units or more of TTAGGG, TTAGG, TTTAGGG, TTGGGG or TTTTGGGG, in any phase, on either strand), 0 for none |
| `rank` | format 7: the rank it is labelled at: its EUKARYOME lineage's deepest (`species`, `genus`, `family`, `order`, `class`, `phylum`, `kingdom`, ...); without EUKARYOME's taxonomy NCBI's |
| `ncbi_lineage` | format 7: its taxon's NCBI lineage, domain;kingdom;phylum;class;order;family;genus;species, filled as `species.tsv`'s `ncbi_lineage_filled`, down to its taxon's rank (the ranks below it empty) |
| `eukaryome_lineage`, `eukaryome_match` | format 7: its EUKARYOME lineage ([taxonomy/](#taxonomy)) and how it was found: its species' as `species.tsv`'s (`species`, `synonym`, `genus`, `upward`, `none`); of a record labelled above species its taxon's (`name`, `upward`, `none`), or its own label's where that reaches deeper (`label`: a EUKARYOME read of a genus or family NCBI does not name, labelled at the rank its label reaches) |
| `trimmed` | format 7: what the audit cut off a published record, `start-end of length: why; ...` (the part kept, 1-based in the record as published, on its rRNA's strand; each cut's side and why: `vector <UniVec id>`, `leader before primer <name>`, `telomere`, `Ns`, `homopolymer`, `flank_beyond`, `flank_gene`, `flank_joined`, `flank_insertion`, `flank_long` (since 2026-11-20), then a chimera's `window chimera: kept a-b`, `uchime chimera: kept a-b`), `-` for none |

A record is `low` where a check calls it another organism's or of bad sequence: `own_species` (f), `screen`,
`ambiguous` (over 0.5%), `homopolymer` (36 or longer), `ssu_prokaryote` (format 6: its 18S scored best by Rfam's
bacterial or archaeal SSU model, a bacterium's or an organelle's SSU), `too_long` (since 2026-11-13: its 18S over
10,000 bases, no one 18S: a run of 18S-like pieces chained into one, or a read whose regions were not found, taken
whole; none of its checks run, its `type`, `own_species`, `screen` and `ssu_model` `-`); since format 7 `telomere` (a
telomere repeat in its rRNA: an rRNA joined to a chromosome's end; one beside it is cut off) and the audit's
(below): `chimera` (a chimera not cut: an operon read, or its own part too short), `mislabel` (its 18S another
phylum's throughout), `vector` (a vector of 50 bases or more inside its rRNA), `no_rrna` (barrnap finds no rRNA in
it), `trim_short` (a cut would leave under 300 bases: not cut). It is `medium` where something may be wrong:
`gap`, `contig_edge` (under 1,000 bases), `lsu_partial` (an operon without a whole 28S), `genus_label` (a published read
labelled by its genus alone: its species not NCBI's), `higher_label` (format 7: labelled by a clade above its genus),
and the audit's `chimera_cut` (a chimera cut to its own part, that part the record), `chimera_weak` (one uncertain
window of another phylum, or a UCHIME call whose parts' genera meet or are unnamed), `chimera_recurrent` (5 or more
records of a lineage with the same piece: a trait of the lineage, KSGP 4.5's rule) and `flank` (more than 50 bases
beside its rRNA kept: the rRNA stops short, a divergent stretch or other DNA following) (format 7),
`cross_shared` (format 6). It is `unverified` where none of these holds but its
own-species check is undecided (`own_species_undecided`; `medium` until format 6; until 2026-11-10 every published
read's, its check not made). Else `high`.

One flag lowers no tier, so that a `high` record can hold it (since 2026-12-23): `its2_in_28s`, an operon with a 5.8S
and no `ITS2` region, its 28S starting at the 5.8S's end. Its sequence is right, its 28S' start is not: the ITS2 (some
200 bases) lies in the 28S region, where barrnap's 28S hit reached back over the 5.8S and ITSx did not find both
spacers. A lineage without an ITS2 (Microsporidia) has the flag too, its 28S starting there in truth. Take the 28S of
such a record without its first bases (its D1-D2) or find its start again. Of the 2026-11-17 build's operons 1.6% have
no ITS2 (42,223 of 2,645,832; of EUKARYOME's 7.0%).

An operon's spacers are its ITS1 and ITS2 (`regions`); the intergenic spacer between units is not taken (a unit runs
from its 18S to its 28S). A 5S in the spacer beside a unit (some fungi's and protists' repeats) is counted in
`copy_numbers.tsv` (`5S`) and is not in the record (since 2026-11-20: it is a gene of its own, transcribed apart,
often on the other strand); a 5S elsewhere in the genome (most animals' and plants' 5S arrays) is not searched.

A record that fails a check is kept and flagged, so that a user chooses.

Since format 7 the published records are EUKARYOME's alone beside ROD's operons: its long reads (but those it marks of
compromised quality) and every record of its SSU set but the 18S of a long read taken (`via` `EUKARYOME_SSU`:
EUKARYOME's own 18S of other studies, GenBank's 18S, its 18S of genomes and UNITE's, each under EUKARYOME's label),
labelled at the rank its label reaches (`rank`; EUKARYOME's reads labelled above their genus, left out until format 7,
`higher_label`). PR2's and KSGP's records are not taken: nearly all are EUKARYOME's under the same id or accession, and
`taxonomy/links.tsv` gives each record's.
An 18S read without its operon has its 18S as its region (`kind` `18S`, barrnap's longest 18S in it; until format 7 a
read without an operon had no region).

Each published read is audited before its checks (`eukore/audit.py`, `eukore/chimeras.py`; KSGP 4.1-4.5's audit of
its records, KSGP 5.2's README and KSGP 4.5's describing them): what lies beside its rRNA and is no rRNA is cut off
(`trimmed`), what is wrong inside it flagged.
- Its ends (on its rRNA's strand, its rRNA what barrnap places): a vector, adapter, linker or primer of NCBI's
  UniVec_Core or a long-read platform's adapter (PacBio's SMRTbell, Oxford Nanopore's), 25 bases or more matching
  exactly (25-mers of low complexity left out: UniVec's oligo-dT primers match any poly-A run), beside the rRNA or
  within 60 bases of an end: cut there; one of 50 bases or more inside the rRNA: `vector`. A barcode or an adapter
  before an rDNA primer of `data/primers.tsv` at a read's start (after one at its end), where those bases are no rRNA:
  cut, the primer kept (a gene-end primer's site is the 18S's own end, and most of EUKARYOME's records end there). A
  telomere repeat beside the rRNA, Ns at an end and a homopolymer of 12 or more there beside the rRNA (a poly-A tail):
  cut.
- Its flanks (KSGP 4.4's 18S gene check, 4.5's flank screen): a read with more than 50 bases beside its rRNA is searched
  again whole with barrnap's models (nhmmer, E 1e-3). Where its rRNA reaches its model's end on that side (within 60
  positions) the flank lies beyond the gene (an ETS, an IGS, an ITS after an 18S record's whole 18S, a leader) and is
  cut, 10 bases and the model positions its rRNA did not reach kept (`flank_beyond`); where the flank holds another rRNA
  gene or a reversed rRNA piece it is cut too (`flank_gene`, `flank_joined`: two parts joined, the longest kept); else
  (the rRNA stops short, other DNA following) the flank is kept, `flank` (KSGP 4.5 kept such a flank where a relative's
  rRNA goes on into it and cut it otherwise, a test Eukore does not make), but after an operon read's partial 28S,
  unflagged (its 28S going on to the primer site the read ends at). An 18S read whose flank holds its ITS's 5.8S or its
  28S is cut to its 18S (KSGP 4.4's rule; a long read whose operon barrnap did not make whole too). A read barrnap finds
  no rRNA in: `no_rrna`. A cut that would leave under 300 bases is not made (`trim_short`).
  Before these (since 2026-11-20): where nhmmer finds the rRNA going on into a flank past barrnap's end, the region
  grows to it (a stretch the model aligns weakly); where it goes on only after 500 bases or more than the model
  positions between (an insertion in the gene: Drosophila's R1/R2 retrotransposons in the 28S, 1.4-8.3 kb in ROD's
  units), the read is cut before the insertion (`flank_insertion`) and its 28S is partial (`lsu_complete` f). Until
  then such a read kept the insertion and the 28S's 3' part beyond it, past its last region. A flank kept where the
  rRNA stops short is cut where it is longer than twice the model positions the rRNA did not reach and 500
  (`flank_long`: more than the rest of the gene could be, an 18S read with kilobases of no rRNA after it; until then
  kept). A 5S beyond the 28S is another gene: cut off.
- Chimeras, pieces of another kingdom (KSGP 4.5's window screen, its 16S phylum the 18S's EUKARYOME kingdom: Fungi,
  Metazoa, Alveolata, Amoebozoa, ...; a kingdom's phyla are as alike in the 18S as a bacterial phylum's families in the
  16S): each read's 18S cut into 300-base windows every 150, mapped against the 18S of genomes (Eukore's own, ROD's,
  EUKARYOME's `GCA_` records; minimap2), each window counting for its best hit's kingdom (the read's label's, a
  genome's by its NCBI taxon placed in the tree) where that hit covers 75% of it at 95% or more; a read whose windows
  name two kingdoms, or another than its label's, is checked with windows every 50 against each kingdom alone (a
  window stands for a kingdom at 97% or more and 2 points above every other, another kingdom by a second genome's hit;
  a piece certain from two windows running or one at 99%, one uncertain window counting where 2 stand for its label's
  kingdom). A chimera of an 18S record is cut to its longest stretch of its own where 500 bases or more stay
  (`chimera_cut`; since 2026-12-23 no window that another kingdom fits 2 points or more better than its label's counts
  as its own, whatever its identity: until then a foreign part's stretches 95-97% like its genomes were kept)
  unless 5 or more such records share that stretch's start and reference (`chimera_recurrent`); else, and an operon
  read always, `chimera`. Windows of another kingdom over half of it and none of its own: `mislabel`
  (KSGP 4.5's relabel rule); over less (a conserved stretch of a lineage without a genome relative), or one uncertain
  window: `chimera_weak`; a label's kingdom a placeholder whose windows stand for one kingdom: no flag (`unplaced` in
  `audit.tsv`).
- Chimeras of two genera (KSGP 4.2's class Q, 4.3's parts): every distinct 18S of EUKARYOME's records but its genome
  18S screened against every distinct 18S, its own record left out (vsearch --uchime_ref --self; until 2026-11-15 a
  part's every query was left out of its database, so that records screened in one part could not be each other's
  parents); a call confirmed where each part (cut at UCHIME's
  crossover) is 95% or more like a record, the parts' best records name no genus in common and the whole is 2 points
  or more under its weaker part; cut to the part of its own genus (else family) where that holds 500 bases or more
  (`chimera_cut`), else `chimera`; where the parts' genera meet or are unnamed, `chimera_weak`.
The read's ends and flanks are audited with its regions, by the published batches (the process stage's array tasks,
across their nodes; WORK/published/regions.4.tsv; a read barrnap failed on, or without a line there, is left out and
counted in the log, since 2026-12-23 never taken as an 18S of its whole length), the window screen's first pass and
UCHIME's parts are searches the helper nodes share (`--qc_helpers`; WORK/qc/audit_window_screen, audit_uchime), the
rest runs on the final node. Each published record then gets the checks every record has (the own-species check
against the genomes' records, the part screen, the SSU model, ...).

- `audit.tsv` (format 7): one row a published record and finding: `record`, `check` (`ends`: its ends' and flanks'
  cuts; `window`: the window screen; `uchime`: UCHIME), `call` (the cuts' whys; `chimera`, `mislabel`, `weak`,
  `recurrent`, `unplaced`), `action` (`cut to start-end of length`, `flagged <flag>`, `-`), `evidence` (the windows'
  phyla and counts, the longest run of another phylum, its best identity and references; UCHIME's score, parents,
  crossover, the parts' and the whole's identities and genera). Flags without a cut (`no_rrna`, `vector`, `flank`,
  `trim_short`) are in `records.tsv`'s `flags` alone.

- `regions.tsv` (format 5): each record's 18S variable regions V1-V5 and V7-V9, as Hadziavdic et al. 2014 place them on
  *S. cerevisiae*'s 18S (Z75578; `data/rrna_regions.tsv`), carried to every record by Infernal's cmalign through Rfam's
  eukaryote SSU model (RF01960): `record`, `region`, `start`, `end` (on the record, 0-based, end excluded), `length`,
  `complete` (`t` where the record's 18S reaches both of the region's ends; a partial 18S holds a region in part). A
  record without an 18S has none. V6 is conserved in eukaryotes and is not given; the 28S's D domains are not given (no
  published coordinates of them on one reference were found; the D1-D2 barcode is the `NL1_NL4` amplicon).
- `amplicons.tsv` (format 5): in-silico PCR of the eukaryote barcode and amplicon-survey primers
  (`data/primers.tsv`, pairs in `data/primer_pairs.tsv`: 18S V4 `V4_TAReuk`, V9 `V9_1391F_EukB` and
  `V9_1380F_1510R`, `NS1_NS4`; ITS `ITS1F_ITS4`, `ITS3_ITS4`, `gITS7_ITS4`, `ITS86F_ITS4`; 28S `NL1_NL4`, `LR0R_LR5`)
  on every record:

| column | |
|---|---|
| `record`, `pair` | the record, the primer pair |
| `forward_start`, `forward_mismatches`, `forward_3prime` | where the forward primer matches best on the record (0-based), its mismatches (IUPAC; an N in the record matches nothing), those in its 3'-most 2 bases |
| `reverse_start`, `reverse_mismatches`, `reverse_3prime` | the reverse primer's, after the forward one (on the record's strand: its reverse complement's start) |
| `start`, `end`, `length` | the product, primers included (0-based, end excluded) |
| `amplifies` | `t` where each primer has 3 mismatches or fewer, none in its 3'-most 2 bases, and the product's length is in the pair's range; else `f`. The counts are given for a user's own rule |

## organelle/
Each species' mitochondrial rRNA, plastid rRNA, mitochondrial COX1 and (since 2026-11-07) CYTB (vertebrates' and
insects' barcode), and plastid rbcL and matK (land plants' core barcode; rbcL also algae's) and tufA (green algae's
barcode), and since format 5 mitochondrial COX3, nad1, nad5 and atp6 and plastid psbA, ycf1 and the trnH-psbA spacer
(land plants' barcode), where NCBI has them. Of each organelle, a
species' genes come from one source: its RefSeq organelle genome (the one with the most of these genes, then of the
species' own taxid, then the longest), else the organelle molecules of its own assembly (those NCBI's FASTA titles
name a mitochondrion, chloroplast, plastid or apicoplast; since 2026-11-10 also a kinetoplast, maxicircle,
minicircle, chromatophore or cyanelle; since 2026-12-23 also "mitochondrial DNA" or "mitochondrial genome"; since 2026-11-18 not one that is another species' RefSeq organelle genome, which
a RefSeq assembly can carry as its own: every `record` is under one species), else its candidate contigs
(`candidate_contig`). Since 2026-11-19 an assembly's molecule (`seqid`) is under one organelle: one its genome titles
an organelle is no candidate of the other, and a mitochondrion's candidate in a species that can hold a plastid needs
its COX1 or COX3 (a plastid's petB and petD were taken for a CYTB: [methods](methods.md#organelle-genes-are-made)).
Since format 7 the species are every species with a RefSeq organelle genome
(until then the species with a genome or rRNA records alone): a species of organelle genes alone is a row of
`species.tsv` (`source` `organelle`), its genes all those of its RefSeq genome (its rRNA, COX1, CYTB, ...). And
EUKARYOME's organelle SSU (its SSU set's `k___mitochondrion`, `k___plastid` and `k___nucleomorph` records, labelled
by their genus and species; `organelle` `nucleomorph` with `name` `18S`) are
published organelle records (one of a RefSeq organelle genome whose genes the package holds not again), each gene
`SSU`, `source` `EUKARYOME`, `seqid` its id, `start`, `end`, `strand`, `exons`, `copies` and `partial` `-`, checked as
every gene. And MIDORI2's mitochondrial SSU, COX1, CYTB and LSU (its srRNA, CO1, Cytb and lrRNA files among
`--midori2`'s; `eukore_build.midori2_published`, `organelle.midori2_records`; COX1 and CYTB since 2026-11-15, the LSU
since 2026-11-16: protal takes MIDORI2 from the package alone), by protal's rules for
its mitochondrial layer: of each named species whose mitochondrial genes no RefSeq genome gives, one record of each
gene, its longest the reference screen keeps (a record it cuts as its kept part, one it drops never, one it leaves for
review only where the species has no other, `medium`: `screen_weak`) of the gene's length (SSU 250-3,000 bases, COX1
300-2,400, CYTB 300-1,600, LSU 300-3,600) with at most 0.5% other bases than ACGT; a stretch MIDORI2 files under two
genes of a species (its srRNA and lrRNA) is taken once, as the first of SSU, COX1, CYTB, LSU; a COX1 or CYTB with a
stop in every frame of both
strands by the species' mitochondrial code is left out (a nuclear copy, a NUMT, or a pseudogene), one on the minus
strand is turned, and its coding sequence is the record from its open frame (`cds.fna.gz`, `proteins.faa.gz`); an SSU
or LSU is turned where an 8-mer model of the species' records of the gene taken reads it on the minus strand (KSGP
5.1's strand check);
`source` `MIDORI2`, `via` `MIDORI2_<GenBank release>`, `label_from` `midori2_taxid` (the NCBI taxid MIDORI2 gives),
`record` `MIDORI2_<gene>_<accession>` (until 2026-11-15 `MIDORI2_<accession>`, the SSU alone).
- `genes.fna.gz`: one record per gene, `>record`, the gene from its first base to its last on its strand, introns and
  all, upper case. A trans-spliced gene (a plant mitochondrion's nad1, nad5: exons on both strands or out of order;
  `trans_spliced` t) is its exons joined. The trnH-psbA record runs from trnH-GUG's first base, across the spacer, to
  200 bases into psbA's 3' end, so that the barcode's primers sit on it (`regions`).
- `cds.fna.gz`, `proteins.faa.gz` (format 5): the protein-coding genes' coding sequences (their exons joined) and
  proteins (translated by the species' organelle code: `taxonomy/nodes.tsv`'s `mgcode`, `pgcode`; since 2026-11-10 a
  RefSeq gene by its own `/transl_table` and from its `/codon_start`; the stop that ends
  them left out), where the exons are known: RefSeq's, miniprot's, or a gene of one exon (since 2026-11-15 a MIDORI2
  record's: from its open frame). nhmmer's hits joined are not
  a gene's exons (`flags` `exons_approximate`).
- `genes.tsv`:

| column | |
|---|---|
| `record` | its name: `<seqid>_<gene>` |
| `gene` | `SSU` (12S in animals' mitochondria, 9S in kinetoplastids' maxicircles, 16S in plastids, 18S in plants' mitochondria, ...), `LSU` (16S in animals' mitochondria, 12S in kinetoplastids' since 2026-11-10, 23S, 26S, ...), `5S`, `COX1`, `COX3`, `CYTB`, `nad1`, `nad5`, `atp6` (mitochondrion), `rbcL`, `matK`, `tufA`, `psbA`, `ycf1`, `trnH-psbA` (plastid) |
| `organelle` | `mitochondrion` (a kinetoplast too) or `plastid` (chloroplasts, apicoplasts, chromatophores, cyanelles and other plastids); since format 7 `nucleomorph` (a published nucleomorph 18S) |
| `taxid`, `species_taxid` | NCBI's |
| `source` | `refseq` (RefSeq's organelle genome, its annotated features) or `assembly` (the species' assembly: each gene by nhmmer with that gene of the 3 nearest RefSeq species, its exons joined; rRNA nhmmer misses by barrnap, `--kingdom mito` in animals' mitochondria, `bac` elsewhere) |
| `seqid` | the organelle sequence (RefSeq's accession, or the assembly's molecule) |
| `accession` | its assembly (`genomes.tsv`), `-` for RefSeq's |
| `start`, `end`, `strand` | on `seqid` (1-based, inclusive); `start` after `end` where the gene crosses a circular genome's origin |
| `length` | of the record |
| `exons` | RefSeq's feature's parts (a COX1's exons), or the nhmmer hits joined; 1 for barrnap's |
| `copies` | the gene's copies on the source (a plastid's inverted repeat: 2; since 2026-11-10 a RefSeq feature marked `/pseudo` is none): the record is a whole one before a partial one, then the longest, then the first (until 2026-11-10 the first), or barrnap's longest whole hit |
| `partial` | `t` where RefSeq marks the feature partial, barrnap's hit is partial, or nhmmer's hits cover under 80% of the query's exons |
| `ambiguous` | the share of non-ACGT bases |
| `name` | its common name (format 5): an animal mitochondrion's `12S` and `16S`, a land plant mitochondrion's `18S` and `26S`, a plastid's `16S` and `23S`, else the gene |
| `model` | where its exons come from (format 5): `refseq`, `miniprot` (the 3 nearest RefSeq species' proteins aligned by the organelle's code, where nhmmer joined several hits (a gene with introns) or, since 2026-11-10, its single hit is not the gene's coding sequence: it covers under 90% of its query, or holds more internal stops than miniprot's model; `--organelle_models`), `nhmmer`, `barrnap` |
| `parts` | its exons on `seqid` in the order transcribed, `start-end:strand,...` (format 5), `-` where not known (nhmmer's hits joined) |
| `trans_spliced` | `t` for a trans-spliced gene (its record its exons joined), else `f` (format 5) |
| `regions` | the trnH-psbA record's parts on it, `psbA3':0-200,spacer:200-...,trnH:...` (0-based, end excluded), else `-` (format 5) |
| `internal_stops` | stops inside a protein-coding gene's protein by the organelle's code: a NUMT, a pseudogene, RNA editing, or a code NCBI does not give (format 5) |
| `own_species`, `same_as`, `length_check` | as `busco/copies.tsv`'s, each gene of each organelle compared across species (its coding sequence where it has one, else its record; format 5) |
| `confidence`, `flags` | `low` (`own_species` f, `ambiguous` over 0.005), `medium` (format 7: `screen_weak`, a MIDORI2 record the reference screen left for review; `internal_stops`: RNA editing or a code NCBI does not give leaves stops in a working gene, `low` until format 6; `partial`, `length_short` or `length_long`, `trans_spliced`, `exons_approximate`, `cross_shared`; since 2026-11-15 `candidate_contig`: found on an assembly's contig no title names an organelle, nominated by its length and GC, kept only where the contig holds a protein-coding gene of the organelle (since 2026-11-19 a mitochondrion's in a species that can hold a plastid: its COX1 or COX3)), `unverified` (`own_species_undecided`: format 6, `medium` until then), else `high` (format 5) |
| `cross` | the species of another clade whose organelle holds its sequence (as `busco/copies.tsv`'s; format 6) |
| `via`, `source_label`, `label_from` | format 7: a published record's file (`EUKARYOME_SSU`, `MIDORI2_GB273`), its own label and how its taxid was found (`eukaryome_name`, `eukaryome_genus`, `eukaryome_upward`, as `rrna/records.tsv`'s; `midori2_taxid`); `refseq_taxid` or `assembly` for the others' |
| `rank`, `ncbi_lineage`, `eukaryome_lineage`, `eukaryome_match` | format 7: as `rrna/records.tsv`'s |

- `amplicons.tsv` (format 5): as `rrna/amplicons.tsv`, the organelle genes' primer pairs on their genes: COX1 `COI_Folmer` (LCO1490/HCO2198), `COI_Leray` (mlCOIintF/jgHCO2198); rbcL `rbcLa`; matK `matK_KIM`; `psbA-trnH`; an animal mitochondrion's 12S `MiFish-U`, `12S_V5` and 16S `16S_Palumbi`.
- `molecules.fna.gz` (since 2026-11-07): the organelle molecules of each species' genome as its assembly holds them
  (those its FASTA titles name a mitochondrion, chloroplast, plastid, apicoplast, or since 2026-11-10 a kinetoplast,
  maxicircle, minicircle, chromatophore or cyanelle, or since 2026-12-23 "mitochondrial DNA"; up to 15 Mb each), whole,
  `>accession|seqid organelle`, upper case: for organelle genes a later build or a user wants (the nad genes, a
  plastid's psbA), whatever source `genes.tsv` took. RefSeq's organelle genomes are not copied.

## metadata/
What the build measured of each species' genome (the assembly file it read: `genomes.tsv`'s `fetched`) while the file
was on disk, and NCBI's own summaries of the genomes (since 2026-11-07). A build given `--keep_gb` deletes most
genomes after: these stand for them. A genome done by a build before 2026-11-07 is described where its file was still
there; one without a row was not.

- `assembly.tsv.gz`: one row per species' genome (`representative` `t` of `genomes.tsv`; since 2026-11-20 also each
  genome merged into a named species, `source` `merged`): where it and its gene models came from, and what
  `eukore/metadata.py` measured in one pass over its FASTA (`-` where it was not described):

| column | |
|---|---|
| `accession`, `fetched` | the genome (`genomes.tsv`) and the assembly file read (its RefSeq copy where it has one) |
| `genome_source` | the database it was downloaded from: `NCBI RefSeq`, `NCBI GenBank`, `TOGA2 (<who assembled it>)` (TOGA2's own copy of an assembly outside NCBI: DNA Zoo, Bat1K, ...), `EukProt` (a species without an assembly: its records, data/no_assembly.fna.gz) |
| `genome_url` | the file downloaded, `-` for EukProt's records |
| `annotation_source` | the database of the gene models its BUSCO calls took (`busco/copies.tsv`'s `model`): `NCBI RefSeq`, `NCBI GenBank` (a submitter's), `VEuPathDB`, `Ensembl`, `TOGA2`; `-` for none (miniprot's models alone) |
| `md5`, `bytes` | of the file read, as NCBI served it (gzipped) |
| `sequences`, `length`, `longest` | its sequences, their bases, the longest |
| `acgt`, `n_bases`, `other_bases` | its A, C, G and T, its N, and its other IUPAC bases (either case) |
| `n50`, `l50`, `n90`, `l90` | of its sequences (scaffolds): the length the longest reach 50% (90%) of its bases at, and how many |
| `contigs`, `contig_n50`, `contig_l50` | its sequences split at its gaps |
| `gaps`, `gap_bases` | its runs of 10 Ns or more (NCBI's gaps) and their bases |
| `short_1kb`, `short_10kb` | the share of its bases in sequences under 1 kb, under 10 kb |
| `gc` | G and C over A, C, G and T |
| `gc_windows`, `gc_window_sd`, `gc_window_q05`, `gc_window_q95`, `gc_outlier_windows` | the GC of its 10 kb windows (each sequence's, from its start; its last one where it holds 5 kb of ACGT or more): their number, spread, 5% and 95% quantiles, and the share 0.10 or more from their median (another organism's contigs, isochores) |
| `masked` | the soft-masked (lower-case) share of its A, C, G and T: 0 where its submitter did not mask it, not where it holds no repeats |
| `cpg_oe` | CpG observed over expected (CG dinucleotides × ACGT / (C × G)): low in genomes with methylated CpG (vertebrates, plants) |
| `duplicate_sequences`, `duplicate_bases` | sequences identical to an earlier one (as written: the reverse complement is not compared), their bases |
| `telomere_motif`, `telomeric_ends`, `telomere_both` | the telomeric repeat most of its sequences' ends hold, of TTAGGG, TTTAGGG, TTTTAGGG, TTAGG, TTAGGC, TTGGGG and TTTTGGGG (an end: the outer 5 kb of a sequence of 10 kb or more; holding a motif: its copies on either strand cover 500 bases or more, the motif covering most; yeasts' irregular TG repeats are none of them), `-` for none; the ends holding it; the sequences holding it at both ends (whole chromosomes, telomere to telomere) |
| `mitochondrion_molecules`, `mitochondrion_length`, `mitochondrion_gc`; `plastid_...` | its organelle molecules (`organelle/molecules.fna.gz`): their number, bases, GC |
| `sketch` | `t` where `sketches.zip` holds its sketch |

- `tetranucleotides.tsv.gz`: one row per genome of `assembly.tsv.gz`: `accession`, then the count of each of the 136
  canonical tetranucleotides (a 4-mer and its reverse complement counted as the first of the two in ACGT order; 4-mers
  with another base than ACGT left out), in either case. Divided by the row's sum: the genome's composition, as binning
  and contamination screens compare it.
- `sketches.zip` (where sourmash was there): one sourmash FracMinHash signature per genome (`signatures/<accession>.sig.gz`,
  named by its accession; k 21 and 31, scaled 10,000, no abundances), a collection sourmash reads whole: `sourmash
  search`, `compare`, `gather` and ANI against any genome or metagenome sketched alike.
- `protal_sketch.bin` (since 2026-11-19, where the build was given `--protal`): protal's genome sketch of the package's
  species, made by protal's own `protal sketch` while the genomes were on disk, in protal's format. protal reads it,
  Eukore does not: protal's database builds merge it into their own sketch, so that its eukaryote part is made once
  per Eukore release. Per species 5,000 entries for a genome of 4 Mb (`--protal_sketch_kmers` for a genome of
  `--protal_sketch_mb` Mb), growing with its representative genome's size to the power 0.25
  (`--protal_sketch_exponent`; since 2026-11-20, 5,000 at 500 Mb in proportion, 1,000 to 100,000, before), at least
  5,000, with no upper bound: 6,600 for a genome of 12 Mb, 16,700 for 500 Mb, 26,200 for 3 Gb; windows of that
  genome that no other species' genome in the sketch holds, off its BUSCO and marker copies (each copy's span from
  first to last codon, introns and all, as `busco/copies.tsv` places it, Duplicated loci's other copies too, is left
  out: protal aligns those genes). Its keys are the representatives' accessions (`genomes.tsv`'s `accession`), which
  protal maps to its own species names. Its species are those of `genomes.tsv` whose representative genome was on
  disk, but a transcriptome (`source` `tsa`), EukProt's records (`no_assembly`) and a genome whose copies the package
  leaves out (tier poor, partial or contaminated, without `--keep_poor_genomes`); a species' further assemblies on
  disk (`source` `assembly` or `intraspecific`, and since 2026-11-20 `merged`: an isolate-named species' genome merged
  into it, under its key, never a species of its own whose windows the two would lose) keep their windows out of the
  other species' entries. The manifest's
  `inputs.protal_sketch` says what made it. For all eukaryotes (33,341 species) ~490 M entries, ~5.9 GB: protal's
  database build takes them all (up to 20 times its prokaryotes' entries a species). Not in the release's core: a download of its own (`Eukore_<version>_protal_sketch.bin`),
  as the sourmash sketches are; protal reads a package unpacked without it.
- `ncbi.tsv.gz`: NCBI's assembly_summary row (GenBank's and RefSeq's tables the build read; `inputs.assembly_tables`) of
  every assembly of `genomes.tsv` and of the RefSeq copy fetched: `genome` (its `genomes.tsv` accession), `fetched`
  (`t` for the assembly file Eukore read), then every column of NCBI's tables as NCBI names them (`assembly_accession`,
  `bioproject`, `biosample`, `refseq_category`, `asm_submitter`, `seq_rel_date`, `assembly_type`,
  `relation_to_type_material`, `genome_size_ungapped`, `gc_percent`, `replicon_count`, `scaffold_count`,
  `contig_count`, `annotation_provider`, `total_gene_count`, `protein_coding_gene_count`, ...; their meanings:
  NCBI's README_assembly_summary.txt).
- `codons.tsv.gz` (format 5): the evidence of `genomes.tsv`'s `gencode_check`, per genome and codon seen at a
  conserved position of its BUSCO genes: `accession`, `codon`, `table_aa` (NCBI's table's amino acid, `*` a stop),
  `inferred_aa` (the amino acid those positions favour), `n` (the positions), `llr` (how much more likely the inferred
  amino acid is than the table's: natural log; a stop's against a uniform background).
- `species_merges.tsv` (since 2026-11-20, where the build had the genomes' sourmash sketches and no
  `--no_species_merge`; `eukore/same_species.py`, [methods.md](methods.md#species-named-for-an-isolate-merged-since-2026-11-20)):
  the same-species merge's merges and the pairs it leaves to review, a row each. Within each genus the species'
  genomes are compared by their sketches (k 31): `containment` is the share of one genome's hashes the other holds,
  `ani` sourmash's max-containment ANI (the larger of the two containments to the power 1/31: the identity of what the
  two share), `share` the `from` genome's containment over the larger of the two (the share of it the other holds at
  that identity, 1 where it is wholly in it). A reader that names species (protal) takes `merged` rows as done (the
  package is already so), the others as notes.

| column | |
|---|---|
| `from_taxid`, `from_name`, `from_accession` | the species (NCBI's taxid and name) and its genome compared |
| `to_taxid`, `to_name`, `to_accession` | the species it is merged into or set beside, and its genome; for a hybrid its nearer parent |
| `ani`, `containment`, `share` | of `from`'s genome in `to`'s, as above |
| `rule` | `merged` (an isolate-named species, `<Genus> sp. <isolate>`, whose genome is 95% ANI or more to a named species' and 70% or more of it held there: merged into it, `genomes.tsv`'s `source` `merged`); to review, nothing changed: `review: named pair` (two named species of one genome), `review: hybrid` (a species named a hybrid, `Saccharomyces x bayanus`, or a genome holding two species of its genus wholly that are not one species, itself in neither: Saccharomyces pastorianus; kept a species, never a merge target), `review: isolate pair` (two isolate-named species of one genome, not both merged: of no named species, or one merged and the other, near it, not near enough the named species itself), `review: partial` (an isolate 95% or more to a named species but under 70% of its genome held there), `review: target left out` (a merge undone: the named species' genome not done, or its copies left out, tier poor, partial or contaminated) |
| `other_taxid`, `other_name` | a hybrid's other parent, `-` |
| `note` | the other parent's figures; the other named species a merged isolate also fits; which of an isolate pair merged; why a merge was undone; `-` |

- `species_pairs.tsv` (format 8, since 2026-11-28; `eukore/species_pairs.py`, unless `--no_species_pairs`): the pairs
  of species whose BUSCO and marker copies are near-identical, across every genus, a row each (GTDB's species clusters
  in spirit). The checks across species (`busco/copies.tsv`'s `own_species`: each locus' copies searched against every
  other species', vsearch, the first 32 hits of 70% or more) give each copy's identity to its nearest copies of other
  species; a pair's identity at a locus is the best of their copies' (a species' merged genomes with it), its
  `median_identity` the lower median over the loci both hold a copy of (`loci_shared`; a shared locus without an
  identity of 98% or more counted under it). Listed: a median of 98% or more over 5 shared loci or more, and a pair a
  taxonomy names one species with 5 loci or more 98% alike whatever its median (Hypomyces perniciosus and Mycogone
  perniciosa: one Open Tree taxon, 96% ANI apart, 58 of 129 loci 98% alike);
  `same_species` t at 99% or more over 20 or more, or where a taxonomy names the two one species. BUSCO identity cannot
  tell one species from two young ones (in the
  2026-11-17 build's barcode gap, a species' own assemblies are 99.6% alike at the median species, a quarter of
  species under 98.9%, and the nearest congener is 99% alike or more for 45 of 123 species): `reason` and `taxonomy`
  say which a pair is, the genomes' `ani` and shares whether one holds the other.

| column | |
|---|---|
| `taxid_a`, `name_a`, `accession_a`, `taxid_b`, `name_b`, `accession_b` | the two species (`taxid_a` the lower), NCBI's names, their representative genomes |
| `shared_rank` | the deepest rank their NCBI lineages share: `genus`, `family`, `order`, `class`, `phylum`, `none` |
| `loci_shared`, `loci_98`, `loci_99` | the loci both hold a copy of; those 98% and 99% alike or more |
| `median_identity` | the lower median of the shared loci's identities (%, vsearch's, of the coding sequences' first 5,000 bases); `-` for a pair a taxonomy alone lists, its median under 98% (`loci_98` says how many loci reach it) |
| `same_species` | `t` at 99% or more over 20 shared loci or more, or where a taxonomy names the two one species (`reason` `synonym`), else `f` |
| `ani`, `share_a`, `share_b` | the genomes' sourmash ANI (max-containment, k 31) and the share of each genome the other holds at it (1: wholly), `-` without both sketches |
| `reason` | `synonym` (a taxonomy names the two one species: NCBI's synonyms, Open Tree's one taxon or synonym, EUKARYOME's one species), `congeners` (one NCBI genus: one species under two names, or two young species), `genus_synonym` (two genera a taxonomy links, a species of one filed under the other in NCBI's synonyms, or one epithet in both names: a stage-name pair, a species moved), `hybrid_or_polyploid` (one genome holds the other whole, share 0.7 or more, and is half or less in it: a parent of a hybrid or allopolyploid, or a partial assembly), `cross_genus` (two genera nothing links: a misnamed genome, or a synonym no taxonomy holds) |
| `taxonomy` | what the taxonomies say, `;`-separated (`Open Tree: one taxon, Hypomyces perniciosus (ott5317052)`, `NCBI: genera Drepanopeziza and Marssonina linked by synonyms`, `one epithet (perniciosus, perniciosa)`), `-` for nothing |
| `keep_accession`, `keep_name` | the representative to keep and the name to merge under: the species a taxonomy accepts (the one naming the other a synonym; Open Tree's name), else a named species over an isolate's (`<Genus> sp. <isolate>`), type material, the better tier, more loci, the older taxid |
| `note` | why that one is kept, and a word on `cross_genus` and `hybrid_or_polyploid` pairs; since format 9 `kept by its group (species_groups.tsv)` where the two are of one group of `species_groups.tsv`, `keep` then that group's kept species |

- `species_dropped.tsv` (format 9, since 2026-12-09; `eukore/dropped.py`,
  [methods.md](methods.md#species-left-out-crossed-species-and-isolate-twins)): the species the package
  leaves out, a row each, and why. A crossed species is left out of every source (the genome set: NCBI's, the model
  species', EukProt's, TOGA2's, the TSA's; the rRNA records; the organelle genes); an isolate twin is dropped in the
  checks across species, after its copies were searched, with its rRNA records, organelle genes, further assemblies and
  protal sketch. A named hybrid species (`Fragaria x ananassa`) and an isolate-named species in no twin pair stay.

| column | |
|---|---|
| `taxid`, `name` | the species (NCBI's) |
| `reason` | crossed (ncbi.crossed's kinds): `cross` (two names crossed, `Bos indicus x Bos taurus`), `fusant` (`Saccharomyces cerevisiae/Schizosaccharomyces pombe fusant`), `hybrid_name` (`Rosa hybrid cultivar`, `Malus hybrid rootstock`), `two_names` (two names joined by `/`: `Leishmania cf. guyanensis/panamensis`); twins: `isolate_twin` (an isolate-named species, `<Genus> sp. <isolate>`, 98% alike or more at the median over 64 shared loci or more to a named species, that the same-species merge did not merge into it), `isolate_group` (an isolate twinned only with other isolates: twinned with the group's kept one, which has the better genome by Eukore's ranking) |
| `genome_sources` | the sources of genomes that held a crossed species: `ncbi`, `toga2`, `tsa`, `no_assembly` (`,`-separated), `-` |
| `accession` | a dropped twin's genome, `-` |
| `rrna_records`, `organelle_genes` | its rRNA records and organelle genes left out |
| `twin_taxid`, `twin_name`, `median_identity`, `loci_shared` | a twin's nearest twin kept in the package (`species_pairs.tsv`'s measure), `-` |
| `note` | `-`, or a word on the twin |

- `species_groups.tsv` (format 9, since 2026-12-09; `eukore/species_groups.py`, unless `--no_species_pairs`): groups of
  species whose copies are so alike that a profiler of reads cannot tell them (cattle: Bos taurus, B. indicus,
  B. gaurus, B. frontalis, Bison bonasus), one kept name a group, for protal, which files a group's members' reads under
  its kept species. The package does not merge them: each species stays as NCBI names it. Two species of
  `species_pairs.tsv` are linked at a `median_identity` of 99% or more within a genus, 99.5% or more across genera of one
  family (never across families), over 100 shared loci or more, neither a crossed species nor an isolate's name. A
  group is a star: its members each linked to its kept species itself (never through a chain), the species taken in
  the kept order: a model species (`data/model_species.tsv`), a RefSeq genome, not a named hybrid (`Genus x epithet`:
  a member, never the kept name), type material, the better tier, more loci, the older taxid. Of Eukore_2026.11's pairs
  (protal's copy), 1,928 groups of 3,946 species, 166 across genera.

| column | |
|---|---|
| `group`, `kept_taxid`, `kept_name` | the group (its kept species' taxid) and its kept species |
| `taxid`, `name` | the species of the row |
| `role` | `kept` (the group's kept species, its first row) or `member` |
| `median_identity`, `loci_shared`, `shared_rank` | a member's pair with the kept species (`species_pairs.tsv`'s), `-` for the kept one |
| `kept_by` | on the kept row, why it is kept over the member next in the order: `a model species`, `a RefSeq genome`, `not a named hybrid`, `type material`, `the better tier`, `more loci`, `the older taxid`; `-` on a member's |

- `prokaryote_contigs.tsv` (format 9, since 2026-12-09; the marker rule's rows and columns since format 10,
  2026-12-20; `eukore/prokaryote_screen.py`'s `screen_all_contigs` and `eukore/prokaryote_markers.py`, with
  `--protal`): every contig of protal's sketch genomes (each species' representative and its further assemblies on
  disk) that shares a k-mer with a GTDB species representative of r226 or r232, and every contig the marker rule takes,
  a row each. A contig either rule flags is left out of protal's sketch whole (`gene_positions.tsv`'s locus
  `prokaryote_contig`, its span 1 to its length): protal's own prokaryotes lack r232's genomes and every lineage GTDB
  has not sampled, so a bacterium's contig in a eukaryote's assembly reached protal under the eukaryote's name.
  - The k-mer rule (`rule` `gtdb_kmers`; the prokaryote screen's index): a contig is hashed and judged as a copy's
    window is ([prokaryote_screen.tsv](#prokaryote_screentsv-format-8)): flagged where one GTDB genome holds 10% or
    more of its hashes and 2 or more (half of 4 or fewer), low-complexity k-mers no evidence. It finds a bacterium of
    a GTDB species or genus: 10% of k-mers of 31 is about 93% ANI over the whole contig.
  - The marker rule (`rule` `markers`, since format 10; its version is `prokaryote_screened.tsv`'s `marker_screen`):
    each contig of 1 kb to under 10 Mb, the molecules whose FASTA titles name an organelle left out, is searched by
    DIAMOND blastx (`-F 15 --range-culling --max-target-seqs 1 --evalue 1e-10`, default sensitivity) against GTDB
    r232's bac120 and ar53 marker proteins of one species representative a genus. Only hits of 60 amino acids or more
    count; a hit is whole where it covers 80% of its protein or more. Pass 1: a contig is a prokaryote's where one GTDB
    order holds 2 or more of its whole hits, at least half of them, and 1 or more a 100 kb of contig. Pass 2: also a
    contig whose whole hits all fall in one order that pass 1 found on 2 or more of the genome's contigs, where its whole
    hits are at least half of its hits (a symbiont's short contigs, a marker or two each); since 2026-12-23 (version 2) no order of Cyanobacteriia, the plastids' class, opens pass 2, nor do contigs with a copy with introns. The contigs the organelle
    pass found an organelle's genes on are left out of the rule. It finds a symbiont of a new genus or family, whose
    DNA shares no k-mer with GTDB (the sea pansy *Renilla reniformis*' Mycoplasmatales symbiont, its markers 40-78%
    identical to GTDB's nearest genus): the host's own genes of bacterial origin (Hsp70, EF-Tu, ribosomal proteins)
    match GTDB's markers too, often whole, but scatter over many orders ([methods.md](methods.md)). A contig of 10 Mb
    or more is not searched: a prokaryote's ~120 markers cannot reach the rule's density there.
  - A contig holding a BUSCO or marker copy with introns is the eukaryote's own (a GTDB MAG holding it is binned with
    the eukaryote), flagged by neither rule, unless the GTDB genome holding it by the k-mer rule is an isolate's (since 2026-12-23): then both rules judge it as any other, as `prokaryote_screen.tsv` calls its copies contaminants. The copies stay as they are: a flagged contig's copies are judged by their
    windows (`prokaryote_screen.tsv`).

| column | |
|---|---|
| `accession`, `contig` | the genome and its contig (the FASTA's name, first word) |
| `length` | the contig's bases |
| `hashes`, `prokaryote_hashes`, `top_hashes` | its hashes (sourmash's, k 31, scaled 1,000), those the GTDB index holds, those the GTDB genome holding most of them holds; since format 10 on a row of the marker rule's alone (no hash in GTDB) `hashes` `-`, the others `0` (`-` where the k-mer rule did not run) |
| `share`, `ani_estimate` | `top_hashes` / `hashes`, and the ANI that share means over the whole contig (share^(1/31)); on a row of the marker rule's alone `0.0` (`-` where the k-mer rule did not run) |
| `gtdb_accession`, `gtdb_taxonomy`, `gtdb_category`, `release` | that GTDB genome, its GTDB taxonomy, its NCBI category (`derived from metagenome`: a MAG), the GTDB release whose sketch it is (`232.0`, `226.0`: a genome of both is r232's); `-` on a row of the marker rule's alone |
| `flagged` | `t`: a prokaryote's contig (by `rule`), left out of protal's sketch; `f`: a few shared hashes, or a copy with introns on it (`spliced`) |
| `spliced` | `t`: the contig holds a copy with introns: flagged only where a GTDB isolate holds it |
| `rule` | since format 10: the rules that flag the contig, comma-separated: `gtdb_kmers`, `markers` or `gtdb_kmers,markers`; `-` where it is not flagged |
| `marker_order` | since format 10: the GTDB order the marker rule takes the contig for (`o__Mycoplasmatales`); `-` where the rule does not take it |
| `marker_hits`, `marker_whole` | since format 10: the contig's hits of 60 amino acids or more, and the whole hits of `marker_order` among them; `-` as `marker_order` |
| `marker_pass` | since format 10: `1` or `2`, the rule's pass that takes it; `-` as `marker_order`. Filled too where a copy with introns keeps the contig (`spliced` `t`, `flagged` `f`) |

- `prokaryote_screened.tsv` (format 10, since 2026-12-20; `eukore/prokaryote_markers.py`): each of protal's sketch
  genomes, a row: which screens searched it, so that a reader tells a genome without a flagged contig from one not
  screened (protal skips its own screen of a genome the marker screen searched).

| column | |
|---|---|
| `accession` | the genome |
| `kmer_screen` | `t`: the k-mer rule ran over the sketch genomes (a genome it could not read is said in the build's log); `f`: it did not |
| `marker_screen` | the marker rule's version (`2` since 2026-12-23, `1` before) where the marker screen searched the genome; `-` where it did not (no DIAMOND, no GTDB marker files, `--no_marker_screen`, or its search failed) |
| `marker_release` | the GTDB release of the marker proteins (`232.0`); `-` as `marker_screen` |
| `contigs_searched`, `bases_searched` | the genome's contigs of 1 kb to under 10 Mb searched, and their bases; `-` as `marker_screen` |
| `flagged_kmers`, `flagged_markers` | the contigs each rule flags (a contig both flag counts in both); `-` where that screen did not run |

## intraspecific/ (format 5)
The barcode gap: for a panel of well-sampled species (`data/intraspecific_panel.tsv`, 40 species), further assemblies
of each (`--intraspecific`, at most 3: other BioSamples, strains and isolates; `genomes.tsv` lists them with source
`intraspecific`, `representative` f) are run as the species' genome is, so that each marker's variation within the
species is set beside its distance to the nearest other species ([methods.md](methods.md)).
- `copies.tsv`: the further assemblies' BUSCO calls (`accession`, `species_taxid`, `locus`, `status`, `contig`,
  `start`, `end`, `strand`, `length`, `cds_length`, `exons`, `hmm_score`, `hmm_coverage`, `copies`, `dup_identity`, as
  `busco/copies.tsv`'s); `copies.fna.gz`: their copies whole, `>accession|locus`.
- `rrna.fna.gz`, `organelle.fna.gz`: their rRNA records (`>accession_kind_n`) and organelle genes (`>accession|gene`).
- `barcode_gap.tsv`: per marker (each BUSCO by its id, `18S`, `ITS`, each organelle gene; `mito_SSU`, `plas_LSU`, ...
  for the organelles' rRNA) and panel species:

| column | |
|---|---|
| `marker`, `species_taxid`, `name`, `group` | the marker and the species |
| `assemblies` | the species' assemblies holding the marker (its genome and its further ones) |
| `intra_min`, `intra_median` | the identity of their copies to each other (vsearch, `--iddef 2`, %): the least alike pair, the median pair. Since 2026-11-10 over the pairs vsearch aligns over 80% of both copies, a pair's identity the lower of its two directions; a pair it does not report is left out and counted (`pairs_left_out`), `-` where none is measured (until then such a pair read as 50) |
| `inter_max` | the identity of the species' genome's copy to its nearest copy of another species in the package (a BUSCO's: its check's, `qc.check`), `-` where none is 50% alike |
| `gap`, `resolved` | `intra_min - inter_max`; `t` where above 0 (its assemblies nearer to each other than to any other species) and its nearest other species is a congener (format 6: a gap to a farther relative says nothing of its congeners), `f` where not above 0, `-` where not measured or no congener is nearest |
| `inter_rank` | the deepest rank its nearest other species shares with it (`genus` .. `phylum`, `none`), `-` where not known (format 6). Pairs are aligned over 80% of their query at least (format 6), of both sequences since 2026-11-10 |
| `pairs_left_out` | the pairs of its assemblies' copies not measured (no alignment over 80% of both: a partial copy, or a pair under 50% alike), left out of `intra_min` and `intra_median` (last column, since 2026-11-10) |

## benchmarks/ (optional)
How complete, right and discriminating the package is, measured by the build (`eukore/benchmarks.py`; absent with
`--no_benchmarks`). docs/benchmarks.md describes each table. Since 2026-11-12 the build writes no `reads.tsv`,
`detection.tsv` or `figures/`, and `breadth.tsv` and `overlap.tsv` no other reference's: benchmarks/ makes them from a
finished package, into a folder of its own (benchmarks/README.md). A benchmark whose inputs the build lacked (BUSCO's dataset, vsearch) is left out, and
`summary.json`'s `left_out` says why. A reader needs none of them.

| file | one row per |
|---|---|
| `completeness.tsv` | species' genome: its BUSCOs Single, Duplicated, Fragmented, Missing, `complete` (Single and Duplicated over the BUSCOs searched, Missing included; species without an assembly left out; a genome of a dropped `tier`, whose copies the package leaves out, has every BUSCO Missing and `complete` 0: its own share is `complete_expected`), its copies' confidence tiers, its assembly's level, size and contigs, its rRNA counts |
| `orthodb.tsv` | BUSCO of a species BUSCO's dataset holds a protein of (since 2026-12-23 not one whose genome's `tier` is dropped: its BUSCOs were all `missed`): Eukore's `status`; `recall` and `precision`, the shares of OrthoDB's protein's 5-mers in the call's translation and the reverse; `guided` (`t` where the call's query was that species' own protein); `verdict`: `concordant` (both 0.9 or more), `similar` (both 0.5 or more), `discordant`, `missed`; `held_out_status`, `held_out_query`, `held_out_recall`, `held_out_precision`, `held_out_verdict`: the same for the species' BUSCOs called again without its own proteins (`-` where the build made no such calls); `held_out_place` (`same`: on the package call's contig and overlapping it, `elsewhere`, or `-` where either is not called or the held-out calls predate their places) and `held_out_span` (the two spans' intersection over union); `held_out_rescued` (`t` where the rescue pass made the held-out call) |
| `resolution.tsv` | marker (a BUSCO; `BUSCO (all)`; `18S`, each species' best record's; a marker locus; since 2026-11-14 also `ITS` (ITS1 to ITS2) and `28S D1-D2` (the 28S' first 900 bases) of each species' best whole operon, and `COX1`, `rbcL` and `matK`, its longest whole coding sequence; since 2026-12-23 no ITS or 28S of a record labelled above species, no 28S of one flagged `its2_in_28s`) and `shared_rank` (the rank a copy shares with its nearest copy of another species: `genus` .. `phylum`, `none`; `all`; `unmatched`: none 70% identical): `copies`, those `under_97` and `under_99` identical, the identity's quantiles (`q05` .. `q95`) |
| `resolution_hist.tsv` | (since 2026-11-12) `resolution.tsv`'s identities themselves: per marker, the copy's species' group (`supergroup`, since 2026-11-15: each copy counted once, in its group's rows; a table before has no such column), `shared_rank` and step of 0.5 points (`identity`: the step's lower bound; `-` for `unmatched`), the `copies`; benchmarks/ works the identity that parts two ranks out of it, of all species and of each group's (`thresholds.tsv`) |
| `rrna.tsv` | rRNA source and kind: records, median length, records holding each region, a whole 28S, an 18S intron, each confidence tier |
| `labels.tsv` | supergroup (and `all`) and reference: its species by how they were named (`taxid`, `species`, `synonym`, `genus`, `upward`, `none`: `species.tsv`'s `<reference>_match`) |
| `markers.tsv` | (since 2026-11-07) Eukore marker locus and species whose protein UniProt has in the marker set: the call's `status`, the UniProt protein nearest it (`reference`), their shared 5-mers' `recall` and `precision` and the `verdict`, as `orthodb.tsv`'s; circular in part (the species' own protein was a query); no genome of a dropped `tier` since 2026-12-23 |
| `primers.tsv` | primer pair and supergroup (and `all`): the species with a record the pair runs on, those with one it amplifies, their share (`amplicons.tsv`; format 5); since 2026-11-17 `with_sites`, the species whose record holds both primers' sites, and `share_of_sites`, those amplified of them (a published barcode cut at its primers holds neither) |
| `runtime.tsv` | genome timed (run since 2026-11-06): its size, bytes, BUSCOs searched, threads, seconds |
| `stages.tsv` | step of the package stage: its seconds |
| `selection.tsv` | supergroup and fate: NCBI's taxa with a GenBank assembly by what became of them (`chosen`, `chosen, flagged`, `model species`, `no assembly (records)`, `merged into a named species` (since 2026-11-20: an isolate-named species, `metadata/species_merges.tsv`), `every assembly excluded`, `placeholder`, `hybrid`, `not a species`, `no download`) |
| `selection_taxa.tsv` | (since 2026-11-12) NCBI taxon with a GenBank assembly: its `taxid`, `name`, `rank`, `supergroup` (its group) and `fate` (`selection.tsv`'s), NCBI's `assemblies` of it and the `reasons`: a chosen genome's flags, or the flags that excluded an excluded taxon's assemblies, each with its assemblies where more than one (`contaminated:2`), `; ` between them. The list `selection.tsv` counts: for a reader looking a species up, the published list of the genomes left out and why, and the breadth at every rank (benchmarks/'s `breadth_ranks.tsv`) |
| `breadth.tsv` | supergroup (and `all`): NCBI's species with an assembly, Eukore's (with a genome; with rRNA alone), another reference's (`compared`: `-` in a package since 2026-11-12; benchmarks/'s comparisons fill them), and the two's overlap |
| `genes.tsv` | species' genome: the rank it shares with the nearest other species of BUSCO's dataset (`odb_nearest`), whether it is in the dataset itself (`odb_self`), its copies' exon and intron bases |
| `annotation.tsv` | copy of a genome with its own annotation (since 2026-12-23 not of a dropped `tier`; NCBI's, RefSeq's or a submitter's; else Ensembl's; else TOGA2's): the annotated transcript sharing most coding bases with miniprot's model of it (also where the copy took the annotation's model, `model` the source), both's exons and introns, those exact, the coding bases each holds and shares; `source`, the annotation's (`ncbi`, `ensembl`, `toga2`, ..; last column, since 2026-11-10: until then left out of this table, though the build had it) |
| `flags.tsv` | supergroup, confidence and flags (as `busco/copies.tsv` writes them): copies |
| `rrna_regions.tsv` | supergroup, source and region: records holding it, its length's quantiles; the organelle genes as source `mitochondrion` or `plastid` and region the gene (`organelle/genes.tsv`, those not partial; a COX1 with its introns) |
| `organelle.tsv` | supergroup and organelle gene: species, and those with the gene |
| `overlap.tsv` | supergroup (and `all`) and database (PR2, EUKARYOME (its long reads and, since 2026-12-23, its SSU set) and KSGP by their species names; ROD by its taxids; BUSCO's OrthoDB dataset; the other references: benchmarks/'s, since 2026-11-12): its NCBI species, those in Eukore too (any record), Eukore's alone, the database's alone |
| `database_species.tsv` | (since 2026-11-12) database of `overlap.tsv` and NCBI species it holds (`species_taxid`), in Eukore or not: the sets `overlap.tsv` counts two by two, from which benchmarks/ counts the species several databases share (`upset.tsv`) |
| `rrna_copies.tsv` | each species' genome: its assembly level and contigs, its 18S spans, rDNA units and whole units as extracted (an assembly collapses a tandem array: the copies assembled, not the genome's) |
| `reads.tsv` | (until 2026-11-12; since, benchmarks/'s) test genome (or background genome), reference (`Eukore`, `Eukore exons`, `Eukore 18S`, each `--read_compare` one), mode (`in`: its species in the reference; `held_out`: left out; `novel`: its whole order left out, since format 6), reads (`marker`: from its markers' loci; `genome`: from anywhere): reads simulated, assigned, and per rank (`species` .. `phylum`) correct and wrong (a prokaryote background read: wrong at every rank its assignment reaches; a eukaryote background read, the host's, format 6: right on its own lineage); `congeners`: the package's other species of its genus; `censored` (last column, since 2026-11-10; 0 in mode `in`): the unassigned reads whose alignment list was full (minimap2's 50 secondary alignments) of records left out in that mode, so that a hit to a kept record may have been cut off: the wrong assignments of `held_out` and `novel` are a lower bound by up to these |
| `detection.tsv` | (until 2026-11-12; since, benchmarks/'s) each test genome as a sample (its first `depth` reads from anywhere in it, 1,000, 5,000 and 20,000, and as many background reads), per reference and mode: the rank scored (`species` with its species in the reference, `genus` held out, `class` novel), whether the reference holds it (`in_reference`: the species; held out, another of its genus; novel, another order of its class), the reads placed to its right taxon (`true_reads`), `detected` (3 reads or more, and 1% or more of the sample's reads placed at that rank) and the other taxa detected (`false_taxa`; a eukaryote background's own taxon, the host truly in the sample, is none: format 6) |
| `holdout.tsv` | (format 6) per BUSCO dataset species' genome and level (`species`: its own proteins left out of the queries; `genus`, `family`, `order`: every dataset species of its genus, family, order too): `left_out` (dataset species left out), `nearest` (the rank its lineage shares with the nearest dataset species kept: `genus` .. `phylum`, `none`), the BUSCOs OrthoDB holds of it (`loci`), `called`, their verdicts against OrthoDB's gene model (`concordant`, `similar`, `discordant`, `missed`), those on the package call's gene (`same_gene`) and sharing 90% of its span (`span_90`) |
| `composition.tsv` | (since 2026-11-10) supergroup (and `all`): the package's species, those with a genome (or a transcriptome, or records: a representative) and with rRNA records alone, their genomes' median share of complete BUSCOs (`complete_median`) and the share at 90% or more (`complete_90`), the species with an rRNA record, a whole operon (`rrna/records.tsv`'s `rDNA`) and an organelle gene |
| `summary.json` | the headline figures; since 2026-11-10 also `composition` (its `all` row), `orthodb.reach` (the clade hold-out's levels pooled by the rank shared with the nearest dataset species kept: called, on the same gene, OrthoDB's gene model), `annotation.by_source` and `by_distance`, `resolution.<marker>.congeners` (the copies whose nearest other species is a congener), `reads.<reference>.censored` (per mode, the genome reads censored) |
| `summary.md` | (since 2026-11-10) the headline figures as Markdown tables, `composition.tsv` the second |
| `figures/` | (2026-11-10 to 2026-11-12; since, benchmarks/'s `eukore-figures.sh`) the figures (`eukore/figures.py`): `Fig1.png`, the overview (breadth, the calls' reach from BUSCO's dataset, the markers' resolution, read detection), then one per benchmark; `index.md` captions each and names its tables; `summary.md` as above |

## depth.tsv (optional)
Copy numbers by read depth, written into a package by `tools/rdna_depth.py table --into_package` ([read_depth.md](read_depth.md)); the manifest's `inputs.read_depth` names the tool, the date and the genomes measured. Since 2026-11-08 the tool also writes them into `copy_numbers.tsv.gz` (basis `reads`) where the package has it. One row per
representative genome it was asked for. A genome's sequencing reads (one ENA run, a sample of its reads) are mapped to
its rDNA units, its single-copy BUSCOs and its species' organelle genes; a copy number is a depth over the
single-copy BUSCOs' median depth. Both alleles of a diploid map to a single-copy gene: the numbers are per haploid
nuclear genome. The assembly's own counts (rDNA units found in it) are a lower bound: an assembly collapses an rDNA
array.

| column | |
|---|---|
| `accession`, `species_taxid` | the genome |
| `runs` | the ENA run its reads come from |
| `run_source` | how the run was found: `manual` (Eukore's `data/depth_runs.tsv`), `biosample` (the assembly's BioSample's), `bioproject` (its BioProject's, of its taxid or species), `strain` (its species' at ENA with the assembly's strain, isolate, cultivar or ecotype), `none` |
| `platform`, `preset` | the run's (`ILLUMINA`, `PACBIO_SMRT`, `OXFORD_NANOPORE`) and minimap2's preset (`sr`, `map-hifi`, `map-pb`, `map-ont`) |
| `reads`, `read_length` | reads mapped from, and the mean length of those that aligned |
| `rdna_units_ref`, `rdna_ref_source` | the rDNA units mapped to (`rrna/records.tsv`'s records, one per 18S type), from the genome itself (`genome`) or the species' published operons (`published`) |
| `sc_loci`, `sc_depth`, `sc_spread` | the single-copy BUSCOs measured (Single, confidence not low, no assembly gap), the median of their exons' mean depths (since 2026-11-10; until then of the whole copies', introns and all: a young repeat in the introns of many BUSCOs raised it, and lowered every copy number divided by it), and their interquartile range over that median |
| `rdna_depth` | the rDNA units' depths summed (each the median over its 18S, 5.8S and 28S) |
| `rdna_copies_reads` | `rdna_depth` over `sc_depth`: rDNA units per haploid genome |
| `rdna_18s_copies` | the same over the 18S alone |
| `mt_genes`, `mt_copies_reads`; `pt_genes`, `pt_copies_reads` | the species' mitochondrial (plastid) records of `organelle/` measured, and the median of their depths over `sc_depth`: mitochondrial (plastid) genomes per haploid nuclear genome, in the tissue sequenced |
| `flags` | `-`, or: `low_depth` (`sc_depth` under 3), `few_loci` (under 10), `spread` (`sc_spread` over 0.5), `uneven` (over a quarter of the BUSCOs under a fifth of their mean: reads of a few regions), `no_rdna_unit`, `no_single_copy`, `mt_at_rich`, `pt_at_rich` (the organelle's records 75% AT or more: short-read libraries cover them poorly, the number too low); `no_runs`, `not_measured`, `not_staged` for a genome without numbers; `exons_over_gene` (since 2026-11-10: the exons' depth over 1.25 times the whole copies': reads of processed pseudogenes, `sc_depth` too high) |

All values `-` where not measured. A number is one library's: libraries of one strain differed by up to 30% (README).

## genomes/ (beside the package, optional)
The eukaryote genomes the build kept, up to its `--keep_gb` where given, else all (`<accession>.fna.gz`, as NCBI serves
them). `genomes.tsv`'s
`local` column names them. A user simulating eukaryotes, or a host, takes them from here instead of downloading them.

## Changes
- 1 (2026-11-05): first format (EukDetect1's and EukDetect2's copies, placed copies of model and RefSeq species).
- 2 (2026-11-05): Eukore's own locus calls in NCBI's genomes (BUSCO's eukaryota_odb12, miniprot, hmmsearch); one genome
  a species; `busco/copies.tsv` with the calls and checks; `features.tsv` without `method`, `protein`, `identity` and
  `coverage` (in `copies.tsv`), with `soft_masked` and `low_complexity`; copies unmasked; `genomes.tsv` with `fetched`
  and `flags`; `species.tsv`'s `source` in place of `sources`, and species with rRNA alone.
- 3 (2026-11-05): `organelle/` (mitochondrial and plastid rRNA, mitochondrial COX1); `species.tsv`'s
  `organelle_genes`; the manifest's `inputs.refseq_organelle` and organelle counts.
- 4 (2026-11-05): every BUSCO gene of the dataset, not the 30 of euk30 (the user picks its loci); `euk30/` renamed
  `busco/`; `busco/loci.tsv` of each BUSCO's calls over the package's species, in place of the euk30 loci table;
  `taxonomy/nodes.tsv`'s `gencode`; `species.tsv`'s `supergroup`, `ncbi_lineage` and
  PR2, EUKARYOME and KSGP lineages; `genomes.tsv`'s rRNA counts; `busco/copies.tsv`'s `contig_edge`, `gaps`,
  `confidence` and `flags`; `features.tsv`'s `gap`; `rrna/records.tsv`'s `contig`, `start`, `end`, `strand`,
  `contig_edge`, `introns`, `gaps`, `confidence` and `flags`; the manifest's `inputs.references`. EUKARYOME's records
  are labelled by their species (its `s__` is the epithet alone: until 4 every one was labelled by its genus).
  Since 2026-11-06, still format 4: the reference renamed Eukore (was EUKDB), its folder `Eukore_<version>/` (was
  `EUKDB_<version>/`); the manifest's `eukore`, the version of Eukore that built it; `benchmarks/` and the manifest's
  `benchmarks`, the build's measures of the package (a reader of format 4 needs neither). Since 2026-11-07, still
  format 4: `organelle/genes.tsv`'s mitochondrial `CYTB` and plastid `rbcL`, `matK` and `tufA`; `organelle/molecules.fna.gz`; `metadata/` and the
  manifest's `counts.metadata` (a reader of format 4 needs none of them).
- 5 (2026-11-07, Eukore 0.2): `taxonomy/nodes.tsv`'s `mgcode` and `pgcode`; translations by every NCBI table
  (until 5 the nuclear tables 1, 6, 10, 12, 15 and 26-31 alone; another read as the standard code); `busco/cds/`,
  `busco/proteins/`, `busco/introns.tsv`, `busco/intron_sites.tsv`, `metadata/codons.tsv.gz`; `busco/copies.tsv`'s
  `internal_stops` and `dup_identity`; `genomes.tsv`'s `gencode`, `duplicated_share`, `dup_identity_median`,
  `duplication`, `introns`, `introns_per_kb_cds`, `median_intron_length`, `gencode_check` and `best_table`;
  `organelle/`'s COX3, nad1, nad5, atp6, psbA, ycf1 and trnH-psbA, trans-spliced genes (until 5 left out),
  `cds.fna.gz` and `proteins.faa.gz`, `genes.tsv`'s `name`, `model`, `parts`, `trans_spliced`, `regions`,
  `internal_stops`, `own_species`, `same_as`, `length_check`, `confidence` and `flags`;
  `rrna/regions.tsv` (the 18S variable regions), `rrna/amplicons.tsv` and `organelle/amplicons.tsv` (in-silico PCR),
  `benchmarks/primers.tsv`; `species.tsv`'s `supergroup` regrouped (the deep lineages: Obazoa, TSAR, ...), its new `group`
  (the finer level, SAR split) and `busco/loci.tsv`'s `call_<group>` in place of `call_<supergroup>`;
  `species.tsv`'s `ncbi_lineage_filled`, SILVA's, UNITE's and MIDORI2's lineages (`taxid`: MIDORI2's match by NCBI taxid) and
  `type_material`; `genomes.tsv`'s `type_material`; `crossrefs.tsv`; `intraspecific/` (the barcode gap); species of source
  `tsa` (a transcriptome; `copies.tsv`'s flag `transcript`). A reader that chose loci by format 4's `call_<supergroup>`
  (protal's euk30 choice) reads `call_<group>`.
  Since 2026-11-08, still format 5: `copy_numbers.tsv.gz` (every genome's copy numbers of its loci, rRNA and
  organelles in one table; the manifest's `counts.copy_numbers`), and `inputs.markers` and `inputs.tsa`.
  Since 2026-11-09, still format 5: every `.gz` file is BGZF (htslib's blocked gzip, at level 9; until then gzip's
  own stream, level 6). A gzip reader reads it as before; `bgzip -d -@` decompresses it on many threads and
  `samtools faidx` indexes a FASTA. The release beside the package (`OUT/release/`, eukore/release.py: the website's
  data and the downloads) is no part of the package.
- 6 (2026-11-09, Eukore 0.2.3): the confidence tier `unverified` (nothing against a sequence, its own-species check
  undecided: until 6 `medium`), in every `confidence` column and the manifest's counts, `benchmarks/completeness.tsv`'s
  and `rrna.tsv`'s `unverified`; `busco/copies.tsv`'s (and `markers/`') `cds_check`, `cross` and `choice`, and its flags
  `internal_stops`, `cds_mismatch`, `cross_shared`, `paralog`; `length_check` against the copy's relatives (until 6 its
  locus' outer 5%); `own_species` with the owner of a shared sequence told and unnamed ranks no longer another clade;
  `genomes.tsv`'s `genome_record`, `foreign_copies` and `foreign_source`; `rrna/records.tsv`'s `cross` and `ssu_model`
  and its flags `ssu_prokaryote` and `cross_shared`; `organelle/genes.tsv`'s `cross`, its `internal_stops` `medium`
  (until 6 `low`); `intraspecific/barcode_gap.tsv`'s `inter_rank`, `resolved` `t` against a congener alone. A reader
  of format 5 reads format 6 but for the tier `unverified`, which it may read as `medium`.
- 7 (2026-11-14, Eukore 0.2.6): EUKARYOME's SSU set's records (its 18S of other studies, GenBank's, genomes' and
  UNITE's) beside its long reads in `rrna/records.tsv`, its mitochondrial SSU in `organelle/genes.tsv` (until 7
  EUKARYOME's mitochondrial, plastid and nucleomorph long reads named by an NCBI genus or species were nuclear operon
  reads of `rrna/records.tsv`; its bacterial and archaeal SSU and pseudogenes are left out); an 18S read's 18S its
  region; every published read audited (KSGP 4.1-4.5's checks: its ends and flanks cut, chimeras cut or flagged;
  `rrna/audit.tsv`); `taxonomy/links.tsv`, each record's PR2 and KSGP records (no source of records); EUKARYOME's reads
  labelled above their genus (until 7 left out); the organelle genes of every species with a RefSeq organelle genome,
  species of organelle genes alone (`species.tsv`'s `source` `organelle`; until 7 the species of a genome or rRNA
  records alone); `taxonomy/eukaryome.tsv`, EUKARYOME's taxonomy as one tree; `species.tsv`'s `eukaryome` complete for
  every species, its `eukaryome_match` `upward` and `none`; `species.tsv` of species alone (until 7 a published read's
  genus was a row); `rrna/records.tsv`'s `via`, `source_label`, `telomere`, `rank`, `ncbi_lineage`, `eukaryome_lineage`,
  `eukaryome_match` and `trimmed`, its `label_from` `eukaryome_upward`, its flags `telomere`, `chimera`, `mislabel`,
  `vector`, `no_rrna`, `trim_short` (low), `higher_label`, `chimera_cut`, `chimera_weak`, `chimera_recurrent` and
  `flank` (medium); `organelle/genes.tsv`'s `via`, `source_label`, `label_from`, `rank`, `ncbi_lineage`,
  `eukaryome_lineage`, `eukaryome_match`, its sources `EUKARYOME` and `MIDORI2` (one mitochondrial SSU a species without
  a RefSeq mitochondrial genome, screened), its flag `screen_weak` (medium); the manifest's `inputs.audit`,
  `inputs.links`, `inputs.eukaryome_taxonomy`, `inputs.sources`' `EUKARYOME_SSU` and `UniVec`, and counts by source,
  rank and tier; `benchmarks/labels.tsv`'s `upward`. EUKARYOME's classification table is read for the values its
  formulas saved (until 7 some 40 subkingdoms were the formulas' text, `=B31533&U31532`, in `species.tsv`'s
  `eukaryome`). A reader of format 6 reads format 7 but for `species.tsv`'s rows of source `organelle` (no rRNA, no
  genome) and records labelled above species.
  Merged with the same day's fixes of the first full build (run1-fixes, split-join): `genomes.tsv`'s `expected_loci`,
  `complete_expected` and `tier` (`eukore/tiers.py`), a poor, partial or contaminated genome's copies left out
  (`--keep_poor_genomes`: kept, `poor_genome`, low), a draft's flagged `draft_genome` (medium), a genome of 10 or more
  copies another clade's flagged `foreign copies`; the 18S of a species whose genome holds none taken from its next
  assembly (its donor, `WORK/rrna_donors/`) and the rRNA of transcriptomes; organelle genes of an assembly's candidate
  contigs where it titles no molecule an organelle; `species.tsv`'s `midori2` from MIDORI2's newest release, fetched
  (`--no_midori2`: none), whose srRNA file gives the mitochondrial SSU above; a BUSCO copy split across a skim's contigs
  joined into one (`genome_record` 3: a genome of an older record is run again).
  Since 2026-11-15, the same format: `organelle/genes.tsv`'s MIDORI2 records of COX1 and CYTB too (one each a species
  without a RefSeq mitochondrial genome, protal's rules, with their coding sequences and proteins), every MIDORI2
  record `MIDORI2_<gene>_<accession>` (until then `MIDORI2_<accession>`), an SSU on the minus strand turned (since
  2026-11-16, the same format: MIDORI2's LSU too, protal's fourth mitochondrial gene, and a stretch filed under two
  genes of a species taken once); in
  EUKARYOME's tree a name filed under two phyla of one kingdom, each borne out by its parent, is two taxa (a second
  taxon of a bracketed name tagged on its name without the bracket), a family written with its order is found
  by its name, a genus name of another phylum, or a class of another subphylum of NCBI's phylum, sharing none of
  NCBI's names (a homonym) is not a species' genus, and
  a species placed upward goes under its NCBI clade's EUKARYOME taxon, learned from the clade's species, and a
  label's name of several taxa is the one sharing the most of the label's names ([taxonomy/](#taxonomy)).
  Since 2026-11-15 (the pipeline audit, `docs/claude/pipeline-audit-2026-11-15.md`), the same format: a BUSCO copy
  complete against its query protein's own HMM coverage (`hmm_coverage` over it; `genome_record` 4: a genome of an
  older record is run again); the genome tier `contaminated` given (its flag `excluded (the species' only
  assemblies)`, without a comma), `partial` only under half the expected BUSCOs; a dropped genome counted nowhere in
  `busco/loci.tsv`'s call rates nor `copy_numbers.tsv.gz`; a bare `<taxon> sp.` above the genus a placeholder, no
  species; a species' assembly under 30% of its unflagged assemblies' median size left out, NCBI's reference genome
  never; the space between a joined copy's pieces no intron; an organelle gene read along its molecule spanning its
  first base to its last (a long intron was taken for the origin), a candidate contig's genes kept only beside a
  coding gene and flagged `candidate_contig`; EUKARYOME's clades learned before the published reads are placed; a
  reference's genus lineage of another deep lineage (Stramenopiles, Alveolata, Rhizaria, ...) no species' match; the
  window screen's references 3 distinct 18S a genome, an assembly's copies one genome; the manifest's
  `inputs.queries` (Eukore's own query proteins: the set, and how many genomes took which).
  Since 2026-11-19, the same format: a record whose 18S Rfam's bacterial or archaeal SSU model scores best
  (`ssu_prokaryote`) is set apart in `rrna/prokaryote_ssu.tsv` and `.fna.gz` (`records.tsv`'s columns), out of
  `records.*`, `regions.tsv`, `amplicons.tsv` and the species' counts (a species known by such a record alone is no
  row); the manifest's `counts.rrna_prokaryote_ssu`. A reader of `records.tsv` needs no change. And
  `organelle/genes.tsv`'s assembly molecule is under one organelle: a molecule the genome titles an organelle is no
  candidate contig of the other (*Galdieria partita*'s chloroplast `AP025529.1` gave its mitochondrion a CYTB, its
  petB and petD, and its SSU and LSU, one record name twice), and a mitochondrion's candidate in a species that can
  hold a plastid needs its COX1 or COX3 (an untitled plastome was filed as a mitochondrion). Assemblies of such
  species with candidate contigs are searched again (their search key's `one_organelle1`).
  Since 2026-11-20, the same format: the same-species merge ([genomes.tsv](#genomestsv)): an isolate-named species
  whose genome is a named species' of its genus is filed under that species, its genome `genomes.tsv`'s `source`
  `merged`, `representative` f, its copies still in `busco/` and `markers/` under its accession (the first genomes
  other than a species' representative whose copies are there), its records and organelle genes the named species';
  `metadata/species_merges.tsv` and the manifest's `inputs.species_merge`; `assembly.tsv.gz`, `copy_numbers.tsv.gz`
  and the protal sketch take a merged genome as a species' genome is taken (the sketch as the named species' further
  genome). A reader that maps a copy's accession to its species by `genomes.tsv` needs no change; one that takes
  every copy of `busco/` as a species' representative's takes `representative` t alone.
  Also since 2026-11-20: `rrna/records.tsv`'s `regions` run on without a gap from the record's rRNA's start to its
  end: a genome's unit is its 18S to its 28S, the 5S of the spacer beside it no longer a region of it (57 of the
  2026.11-013 package's 157 genome units held one, 1-2 kb of spacer before it in no region); a published read whose
  rRNA nhmmer finds going on past barrnap's end has its region grown to it, and one whose 28S holds an insertion
  (Drosophila's R1/R2) is cut before it (`trimmed`'s `flank_insertion`; 106 of that package's ROD units ended 3-5 kb
  past their last region), a flank longer than the rest of its gene could be is cut (`flank_long`). `regions` are
  0-based, the end excluded, as they were.
- 8 (2026-11-28, Eukore 0.2.8): `busco/copies.tsv`'s and `markers/copies.tsv`'s `prokaryote` (the copy's window a GTDB
  genome's: `low`, flag `prokaryote`) and `prokaryote_screen.tsv`, the copies' prokaryote screen against GTDB's species
  representatives; `metadata/species_pairs.tsv`, the species pairs whose copies are near-identical across genera, with
  the genomes' ANI, what NCBI's, Open Tree's and EUKARYOME's taxonomies say and which to keep; the manifest's
  `inputs.prokaryote_screen` and `inputs.species_pairs`, and `amended` in a package amended in place (`--stage
  amend`: a finished package of format 7 given these files and columns and, with `--protal`, protal's genome sketch).
  A reader of format 7 needs no change: the new column is the last of `copies.tsv`, the new files are new. Why: protal's
  training run (r226 v44) traced 16-19% of its eukaryote false positives to bacterial reads on copies that were a
  contaminant's, and 43-48% to reads of one species aligning to a near-identical species of another genus.
- 9 (2026-12-09, Eukore 0.2.9): `genomes.tsv`'s `expected_clade` (a clade below a group whose whole assemblies hold
  under half the group's expected BUSCOs takes its own set: Fornicata's genomes, Giardia's among them, no longer all
  `poor`); crossed species (crosses, fusants, hybrid cultivars, two names joined by `/`) left out of every source, and
  isolate-named species twinned with another species dropped (`metadata/species_dropped.tsv`; `genomes.py`'s fate
  `dropped: an isolate's twin`); protal's groups of near-identical species, one kept name each
  (`metadata/species_groups.tsv`), `species_pairs.tsv`'s `keep` following them; the prokaryote screen against GTDB
  r232's representatives beside r226's and the sketched genomes' contigs a GTDB genome holds
  (`metadata/prokaryote_contigs.tsv`, left out of protal's sketch); the manifest's `inputs.species_dropped` and
  `inputs.species_groups`. A reader of format 8 needs no change: the new column is the last of `genomes.tsv`, the
  new files are new. Why: protal's benchmark evalv0.1 (r226 v47) found no Giardia in the package, false calls of
  "Saccharomyces sp. M14" (S. cerevisiae's twin, 99.6%) in all 18 D6331 libraries, cattle reads split over seven
  names, and ~10 eukaryotes a sample called on samples of r232 bacteria absent from r226.
- 10 (2026-12-20, Eukore 0.2.11): the marker screen of protal's sketch genomes' contigs: `metadata/prokaryote_contigs.tsv`
  lists the contigs whose genes of GTDB r232's marker proteins cluster in one GTDB order too (DIAMOND blastx, one
  representative a genus), flagged and left out of protal's sketch, and gains `rule`, `marker_order`, `marker_hits`,
  `marker_whole` and `marker_pass`; a row of the marker rule's alone has `hashes` `-`; `metadata/prokaryote_screened.tsv`
  says which screens searched each sketch genome; the manifest's `inputs.prokaryote_contigs` gains `by_rule` and
  `markers`. A reader of format 9 needs no change: the new columns are the last of `prokaryote_contigs.tsv`, the new
  file is new, and `accession`, `contig` and `flagged` mean what they did. Why: protal (2026-12-20) found the sea
  pansy *Renilla reniformis*' (GCA_900177555.1) Mycoplasmatales symbiont, its marker genes 40-78% identical to GTDB's
  nearest genus, kept in the sketch by the k-mer rule, and its simulations of the host alone gave false bacterial
  lines (near:Bacteria 0.52, Bacilli 0.19).
  Since 2026-12-23 (Eukore 0.2.12), still format 10 (no package was built with it before): `genomes.tsv`'s `fetched`
  by the called file's own sequence names; `busco/features.tsv`'s `frameshift` for a gap under 10 bases in an annotated
  model; `organelle/genes.tsv`'s flag `candidate_contig` (medium), documented since 2026-11-15 but never written; the
  marker screen's rule version 2 (`metadata/prokaryote_screened.tsv`'s `marker_screen`); the manifest's `inputs.tools`
  and `inputs.keep_poor_genomes`; `taxonomy/` holds `rrna/prokaryote_ssu.tsv`'s taxa too; `benchmarks/`'s ITS and 28S D1-D2
  resolution without the records labelled above species, its `orthodb.tsv`, `markers.tsv` and `annotation.tsv`
  without the genomes of a dropped tier; `rrna/records.tsv`'s flag `its2_in_28s`, which lowers no tier (the ITS2 in
  the 28S region; such a record has no 28S D1-D2 in the resolution); a chimera cut without its foreign part's variable
  stretches; reads labelled Eukaryota or Opisthokonta alone another clade's for no fungus or animal beside them.
  Since 2026-12-24 (Eukore 0.2.13), still format 10: no lineage holds `_mitochondrion`, `_plastid` or another of
  EUKARYOME's tags as a taxon; an organelle record's EUKARYOME label is placed by the ranks the tree holds, and one of
  none of them nowhere (its lineage is then its NCBI taxon's). 39 of the release 2026.11's 328,261 species change
  lineage: 28 leave the kingdom `_mitochondrion`, 4 a genus of their order's or phylum's name, and 7 lose the
  `(Fungi)` or `(Viridiplantae)` that told them from a homonym there (`Cryptococcus_neoformans`).
- 2026-11-10, no new format (optional): `reference_screen.tsv` and the manifest's `inputs.references.MIDORI2.screen`
  (and `files`), where the build was given MIDORI2 files; `species.tsv`'s `midori2` no longer names a species by a
  record the screen drops. MIDORI2's later header layout (GB273's: a tab, every NCBI rank as `rank_Name_taxid`) is
  read: until then such a file named no species (every `midori2` `-`). `rrna/records.tsv`'s `own_species` of a
  published read (EUKARYOME's, ROD's) is made, against the genomes' records (until then `-`, the read `unverified`
  at best), and an 18S relative under 90% no longer weighs for a clade. The 18S' `own_species` has its own rule (a lone
  lineage's 18S undecided, a 2-point margin to its own clade, the clades searched alone), an 18S with introns is
  compared as its exons too, an ITS1 of up to 4,500 bases is a unit's (3,000 until then), and a unit keeps the 5S
  after its 28S.
- 2026-11-06, no new format (optional, added to a built package): `depth.tsv`, `genomes.tsv`'s `rdna_copies_reads`,
  `mt_copies_reads` and `pt_copies_reads`, the manifest's `inputs.read_depth` (`tools/rdna_depth.py`). A reader
  takes a package with or without them.
