"""Species left out of the package, and why (since 2026-12-09, format 9; protal's benchmark evalv0.1 of Eukore_2026.11):
metadata/species_dropped.tsv, a row a species.

Crossed species (ncbi.crossed's kinds: cross, fusant, hybrid_name, two_names): a cross between two named species
("Bos indicus x Bos taurus", TOGA2's), a fusant ("Saccharomyces cerevisiae/Schizosaccharomyces pombe fusant"), a hybrid
cultivar or rootstock, or two names joined by "/". Their genomes hold both parents' copies, their records are one
parent's or the other's, and protal's reads of either parent split onto them. They are left out of every source: the
genome set (genomes.py: NCBI's, the model species', EukProt's, TOGA2's, the TSA's; until 2026-12-09 NCBI's crosses
alone), the rRNA records and the organelle genes (Dropped.records). A named hybrid species (Fragaria x ananassa) stays.

Isolate twins (twins): an isolate-named species (ncbi.ISOLATE: "<Genus> sp. <isolate>") whose copies are those of
another species of the package. A twin is a pair of species whose BUSCO and marker copies are TWIN_ID% alike or more at
the median over TWIN_LOCI shared loci or more (species_pairs.py's measure; protal's eukaryote_twins.tsv). In evalv0.1
"Saccharomyces sp. M14", S. cerevisiae's twin at 99.6%, was called in all 18 D6331 libraries while S. cerevisiae was
missed in 27 of 27 of them in a host's reads.
- isolate_twin: an isolate twinned with a named species. The same-species merge (same_species.py) merges such an
  isolate into the named species where their genomes' sketches say one species (it is then no species of its own, and
  no twin); one it did not merge is dropped, the named species kept.
- isolate_group: isolates twinned only with each other (Blastocystis' subtype isolates, Ostreococcus' bins). The best
  genome (genomes.rank) is kept, each isolate twinned with a kept one dropped, the best of the rest kept, and so on:
  never a whole group.
An isolate-named species in no twin pair stays. The twins are decided in the checks across species (qc.check's drop,
after the searches, before the verdicts and lengths): their copies leave the package and the other species' checks,
and the build leaves out their rRNA records, organelle genes, further assemblies and protal sketch.
"""

import collections
import threading

from . import ncbi as ncbi_mod

TABLE = "metadata/species_dropped.tsv"
COLUMNS = ("taxid", "name", "reason", "genome_sources", "accession", "rrna_records", "organelle_genes", "twin_taxid",
           "twin_name", "median_identity", "loci_shared", "note")
CROSSED_KINDS = tuple(k for k, _p in ncbi_mod.CROSSED)
ISOLATE_TWIN = "isolate_twin"
ISOLATE_GROUP = "isolate_group"
REASONS = CROSSED_KINDS + (ISOLATE_TWIN, ISOLATE_GROUP)
TWIN_ID = 98.0   # a twin's median identity at least (protal's eukaryote_twins.tsv)
TWIN_LOCI = 64   # over so many shared loci at least
FATE = "dropped: an isolate's twin"  # genomes.fates' (the selection funnel) of a dropped twin; a crossed one's "hybrid"


def isolate_named(name):
    return bool(ncbi_mod.ISOLATE.match(name or ""))


def crossed_species(ncbi, assemblies=(), toga2=(), tsa=(), no_assembly=None, inside=None):
    """The crossed species each source of genomes held -> {species taxid: [sources]} (ncbi, toga2, tsa, no_assembly)."""
    out, seen = collections.defaultdict(set), {}

    def see(taxid, source):
        try:
            taxid = int(taxid)
        except (TypeError, ValueError):
            return
        if taxid not in seen:
            sp = ncbi.species_of(taxid)
            seen[taxid] = sp if ncbi.is_crossed(sp) and (not inside or inside(sp)) else None
        if seen[taxid] is not None:
            out[seen[taxid]].add(source)
    for r in assemblies:
        see(r.get("species_taxid"), "ncbi")
    for r in toga2:
        see(r.get("species_taxid"), "toga2")
    for r in tsa:
        see(r.get("tax_id"), "tsa")
    for _acc, (sp, _path, _organism) in sorted((no_assembly or {}).items()):
        see(sp, "no_assembly")
    return {sp: sorted(s) for sp, s in out.items()}


def twin_pairs(identities, loci_of):
    """Identities.pairs() and {species: set of loci} -> {species: {other: (median identity, shared loci)}} of the twins
    (TWIN_ID over TWIN_LOCI)."""
    from .species_pairs import median_low  # noqa: PLC0415
    out = collections.defaultdict(dict)
    for (a, b), ids in identities.items():
        shared = max(len(loci_of.get(a, set()) & loci_of.get(b, set())), len(ids))
        if shared < TWIN_LOCI:
            continue
        med = median_low(ids, shared)
        if med is None or med < TWIN_ID:
            continue
        out[int(a)][int(b)] = out[int(b)][int(a)] = (round(float(med), 1), shared)
    return out


def twins(identities, loci_of, name_of, rank_of):
    """The isolate twins to drop (module docstring) -> [rows]. identities, loci_of: twin_pairs'; name_of: taxid ->
    NCBI name; rank_of: taxid -> its genome's sort key (genomes.rank's: lower is better)."""
    pairs = twin_pairs(identities, loci_of)
    isolate = {sp: isolate_named(name_of(sp)) for sp in pairs}
    rows, gone = [], set()

    def row(sp, reason, twin, note):
        m, s = pairs[sp][twin]
        rows.append(dict(taxid=sp, name=name_of(sp), reason=reason, twin_taxid=twin, twin_name=name_of(twin),
                         median_identity=m, loci_shared=s, note=note))
        gone.add(sp)

    def nearest(sp, among):
        return max(among, key=lambda o: (pairs[sp][o], -o))
    for sp in sorted(pairs):
        named = [o for o in pairs[sp] if not isolate[o]]
        if isolate[sp] and named:
            row(sp, ISOLATE_TWIN, nearest(sp, named),
                "the same-species merge did not merge it" + (f"; {len(named)} named twins" if len(named) > 1 else ""))
    kept = set()
    for sp in sorted((s for s in pairs if isolate[s] and s not in gone), key=lambda s: (rank_of(s), s)):
        with_kept = [o for o in pairs[sp] if o in kept]
        if with_kept:
            row(sp, ISOLATE_GROUP, nearest(sp, with_kept), "its group's better genome kept")
        else:
            kept.add(sp)
    return rows


class Dropped:
    """The species dropped (rows {taxid: COLUMNS dict}); crossed: crossed_species' (the plan's genome sources)."""

    def __init__(self, ncbi, crossed=None):
        self.ncbi = ncbi
        self.rows = {}
        self._crossed = {}
        self._lock = threading.Lock()
        for sp, sources in sorted((crossed or {}).items()):
            self._row(sp, ncbi.is_crossed(sp) or "cross")["genome_sources"] = ",".join(sources)

    def __contains__(self, taxid):
        return int(taxid) in self.rows

    def __bool__(self):
        return bool(self.rows)

    @property
    def species(self):
        return set(self.rows)

    def _row(self, sp, reason):
        sp = int(sp)
        if sp not in self.rows:
            self.rows[sp] = dict(taxid=sp, name=self.ncbi.name.get(sp, str(sp)), reason=reason, genome_sources="-",
                                 accession="-", rrna_records=0, organelle_genes=0, twin_taxid="-", twin_name="-",
                                 median_identity="-", loci_shared="-", note="-")
        return self.rows[sp]

    def crossed(self, taxid):
        """ncbi.is_crossed, kept per taxid."""
        taxid = int(taxid)
        if taxid not in self._crossed:
            self._crossed[taxid] = self.ncbi.is_crossed(taxid)
        return self._crossed[taxid]

    def add_twins(self, rows, accession_of=None):
        """twins' rows, the dropped species' genomes' accessions by accession_of (taxid -> accession) where given."""
        for r in rows:
            row = self._row(r["taxid"], r["reason"])
            row.update({k: v for k, v in r.items() if k in COLUMNS and k != "taxid"})
            if accession_of:
                row["accession"] = accession_of(int(r["taxid"])) or "-"

    def records(self, records, column):
        """Records [(name, sequence, row)] (rRNA records: column rrna_records; organelle genes: organelle_genes) ->
        those of a species neither dropped nor crossed; the others counted in their species' rows."""
        out, left = [], collections.Counter()
        for item in records:
            sp = item[2].get("species_taxid")
            if sp not in (None, "", "-") and (int(sp) in self.rows or self.crossed(sp)):
                left[int(sp)] += 1
                continue
            out.append(item)
        with self._lock:  # the rRNA and organelle steps run at once
            for sp, n in left.items():
                self._row(sp, self.crossed(sp) or "-")[column] += n
        return out

    def jobs(self, jobs):
        """{accession: job} -> those of a species not dropped."""
        return {a: j for a, j in jobs.items() if int(j["species_taxid"]) not in self.rows}

    def table(self):
        order = {r: i for i, r in enumerate(REASONS)}
        return sorted(self.rows.values(), key=lambda r: (order.get(r["reason"], len(order)), r["name"], r["taxid"]))

    def summary(self, examples=3):
        """The manifest's counts: species by reason, records and organelle genes left out, a few names of each."""
        by = collections.defaultdict(list)
        for r in self.table():
            by[r["reason"]].append(r)
        return dict(species=len(self.rows), by_reason={k: len(v) for k, v in by.items()},
                    rrna_records=sum(r["rrna_records"] for r in self.rows.values()),
                    organelle_genes=sum(r["organelle_genes"] for r in self.rows.values()),
                    examples={k: [r["name"] + (f" (twin of {r['twin_name']}, {r['median_identity']}%)"
                                               if r["twin_taxid"] != "-" else "") for r in v[:examples]]
                              for k, v in by.items()})
