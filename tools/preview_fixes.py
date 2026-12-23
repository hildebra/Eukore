#!/usr/bin/env python3
"""What Eukore 0.2.9's fixes (format 9, 2026-12-09) would change in a finished package of format 7 or 8, before a
rebuild: run on the cluster against the package and its WORK (the done genomes' calls), no genome needed.

    python3 tools/preview_fixes.py OUT/Eukore_2026.11 WORK [-t THREADS] [-o preview.tsv]

It says:
- tiers (tiers.clade_sets): the genomes whose tier changes with a clade's own expected set, by clade, Fornicata's
  (Giardia's) among them; the done genomes' loci.tsv are read for every representative (the package holds no copy of a
  poor genome);
- crossed species (ncbi.crossed): the package's species a crossed name, by kind and by what the package holds of them;
- isolate twins (dropped.twins) on the package's metadata/species_pairs.tsv (format 8): those dropped as a named
  species' twin (same genus: the same-species merge may merge them instead; it did not run on 2026.11) and of the
  isolates twinned only with each other;
- protal's species groups (species_groups.groups) on the same pairs: groups, species, across genera, the largest.
-o writes every changed genome, crossed species, twin and group member as rows (what, taxid, name, detail).
"""

import argparse
import collections
import csv
import multiprocessing
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from eukore import dropped, genomes, groups, ncbi as ncbi_mod, package, species_groups, tiers  # noqa: E402

csv.field_size_limit(1 << 30)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def statuses_of(args):
    work, acc = args
    try:
        return acc, {r["locus"]: r["status"] for r in package.done_table(work, acc, "loci.tsv")}
    except (OSError, KeyError, ValueError):
        return acc, None


def preview_tiers(pkg, work, ncbi, threads, out, say):
    rows = [g for g in read_tsv(os.path.join(pkg, "genomes.tsv")) if g["representative"] == "t"
            and g.get("source") not in ("rrna", "organelle")]
    busco = {r["locus"] for r in read_tsv(os.path.join(pkg, "busco", "loci.tsv"))}
    with multiprocessing.Pool(threads) as pool:
        got = dict(pool.imap_unordered(statuses_of, [(work, g["accession"]) for g in rows], chunksize=64))
    missing = [a for a, s in got.items() if s is None]
    reps = {g["accession"]: dict(g) for g in rows if got.get(g["accession"]) is not None}
    statuses = {a: {lo: s for lo, s in got[a].items() if lo in busco} for a in reps}
    group_of = {a: groups.group_of(ncbi, int(g["species_taxid"])) for a, g in reps.items()}
    clades_of = {a: groups.below_group(ncbi, int(g["species_taxid"])) for a, g in reps.items()}
    before = {a: dict(g) for a, g in reps.items()}
    tiers.assign(before, statuses, group_of, busco)
    sets = tiers.assign(reps, statuses, group_of, busco, clades_of, ncbi.name.get)
    own = sorted(k for k in sets if k not in set(group_of.values()) and k != tiers.ALL)
    say(f"tiers: {len(reps):,} representatives read ({len(missing):,} without a done loci.tsv); clades with a set of "
        f"their own: {len(own)}" + (f" ({', '.join(f'{c} ({len(sets[c])} BUSCOs)' for c in own[:20])})" if own else ""))
    changed = collections.Counter()
    by_clade = collections.defaultdict(list)
    for a, g in reps.items():
        old, new = before[a]["tier"], g["tier"]
        if old != new:
            changed[(old, new)] += 1
            by_clade[g["expected_clade"]].append(f"{g['organism']} ({old} -> {new}, {before[a]['complete_expected']} "
                                                 f"-> {g['complete_expected']})")
            out.append(("tier", g["species_taxid"], g["organism"], f"{a}: {old} -> {new}, {g['expected_clade']}"))
    say(f"tiers: {sum(changed.values()):,} genomes change tier: {dict(changed)}")
    for clade, names in sorted(by_clade.items(), key=lambda kv: -len(kv[1])):
        say(f"  {clade}: {len(names)}, e.g. {'; '.join(names[:4])}")
    giardia = [g for g in reps.values() if g["organism"].startswith(("Giardia", "Spironucleus"))]
    for g in giardia:
        say(f"  {g['organism']} ({g['accession']}): {before[g['accession']]['tier']} -> {g['tier']}, "
            f"{g['complete_expected']} of {g['expected_loci']} ({g['expected_clade']})")


def preview_crossed(pkg, ncbi, out, say):
    kinds = collections.defaultdict(list)
    for r in read_tsv(os.path.join(pkg, "species.tsv")):
        kind = ncbi_mod.crossed(r["name"])
        if kind:
            kinds[(kind, r.get("source", "-"))].append(r["name"])
            out.append(("crossed", r["taxid"], r["name"], f"{kind}, source {r.get('source', '-')}"))
    say(f"crossed species: {sum(map(len, kinds.values())):,} of the package's species left out")
    for (kind, source), names in sorted(kinds.items(), key=lambda kv: -len(kv[1])):
        say(f"  {kind}, {source}: {len(names)}, e.g. {'; '.join(names[:3])}")


def preview_pairs(pkg, ncbi, out, say):
    path = os.path.join(pkg, "metadata", "species_pairs.tsv")
    if not os.path.isfile(path):
        say(f"isolate twins, groups: no {path} (format 8's): not previewed")
        return
    pairs = read_tsv(path)
    gen = {int(g["species_taxid"]): g for g in read_tsv(os.path.join(pkg, "genomes.tsv"))
           if g["representative"] == "t"}
    import numpy as np  # noqa: PLC0415
    ids = {}
    for r in pairs:
        if r["median_identity"] not in ("-", ""):
            ids[(int(r["taxid_a"]), int(r["taxid_b"]))] = np.full(int(r["loci_shared"]), float(r["median_identity"]))
    names = {int(r[f"taxid_{k}"]): r[f"name_{k}"] for r in pairs for k in "ab"}

    def rank_of(sp):
        g = gen.get(sp, {})
        return genomes.rank(dict(accession=g.get("accession", "~"), flags=[f for f in (g.get("flags") or "-").split(",")
                                                                            if f != "-"],
                                 size=int(g.get("genome_size") or 0) if str(g.get("genome_size", "")).isdigit() else 0,
                                 contigs=int(g["contigs"]) if str(g.get("contigs", "")).isdigit() else None,
                                 level=g.get("level"), refseq_category=g.get("category")))
    rows = dropped.twins(ids, {}, lambda sp: names.get(sp, str(sp)), rank_of)
    same_genus = [r for r in rows if r["reason"] == dropped.ISOLATE_TWIN
                  and r["name"].split()[0] == str(r["twin_name"]).split()[0]]
    by = collections.Counter(r["reason"] for r in rows)
    say(f"isolate twins: {len(rows):,} dropped ({dict(by)}); of the {by[dropped.ISOLATE_TWIN]:,} twins of a named "
        f"species {len(same_genus):,} are of its genus (the same-species merge may merge them instead)")
    for reason in (dropped.ISOLATE_TWIN, dropped.ISOLATE_GROUP):
        ex = [f"{r['name']} ({r['median_identity']}% to {r['twin_name']})" for r in rows if r["reason"] == reason][:5]
        say(f"  {reason}: e.g. {'; '.join(ex)}")
    for r in rows:
        out.append(("twin", r["taxid"], r["name"], f"{r['reason']}: {r['median_identity']}% over {r['loci_shared']} "
                                                   f"to {r['twin_name']}"))
    gone = {r["taxid"] for r in rows}
    info = {sp: dict(accession=g["accession"], fetched=g.get("fetched"), tier=g.get("tier"),
                     type_material=g.get("type_material"), loci=g.get("loci")) for sp, g in gen.items()}
    model = set()
    with open(os.path.join(os.path.dirname(HERE), "data", "model_species.tsv")) as fh:
        for r in csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"):
            if str(r.get("ncbi_taxid", "")).isdigit():
                model.add(ncbi.species_of(int(r["ncbi_taxid"])))
    kept_pairs = [r for r in pairs if int(r["taxid_a"]) not in gone and int(r["taxid_b"]) not in gone]
    group_rows = species_groups.groups(kept_pairs, info, model)
    s = species_groups.summary(group_rows)
    say(f"protal's species groups: {s['groups']:,} groups of {s['species']:,} species, {s['across_genera']:,} across "
        f"genera; largest {', '.join(s['largest'])}")
    by_group = collections.defaultdict(list)
    for r in group_rows:
        by_group[r["kept_name"]].append(r["name"])
        out.append(("group", r["taxid"], r["name"], f"{r['role']} of {r['kept_name']}"))
    for kept in ("Bos taurus", "Sus scrofa", "Saccharomyces cerevisiae", "Homo sapiens", "Canis lupus"):
        if kept in by_group:
            say(f"  {kept}: {', '.join(by_group[kept][1:])}")


def preview_isoforms(pkg, out, say):
    """The genomes with annotated models that hold a gene's isoforms in one, their shared bases twice (GFFs of genes
    without mRNA lines; annotation.isoforms reads them apart since 2026-12-23): benchmarks/annotation.tsv's rows that
    share more bases with miniprot's model than it has. They keep them until their gene models are made again: with
    `annotation` "-" in a genome's done.json (genomes.write_summary) the next fetch and process stages do that alone."""
    by = collections.Counter()
    with open(os.path.join(pkg, "benchmarks", "annotation.tsv"), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if int(r["shared_bases"]) > int(r["bases"]):
                by[(r["accession"], r["species_taxid"])] += 1
    say(f"isoforms in one model: {sum(by.values()):,} copies' annotated genes in {len(by):,} genomes")
    out += [("isoforms", taxid, acc, f"{n} loci") for (acc, taxid), n in by.most_common()]


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("package", help="a finished package, OUT/Eukore_<version>")
    p.add_argument("work", help="its WORK (WORK/done)")
    p.add_argument("-t", "--threads", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    p.add_argument("-o", "--out", help="a TSV of every change (what, taxid, name, detail)")
    opts = p.parse_args()
    ncbi = ncbi_mod.Ncbi(os.path.join(opts.package, "taxonomy"))
    out = []
    preview_tiers(opts.package, opts.work, ncbi, opts.threads, out, print)
    preview_crossed(opts.package, ncbi, out, print)
    preview_pairs(opts.package, ncbi, out, print)
    preview_isoforms(opts.package, out, print)
    if opts.out:
        with open(opts.out, "w", newline="\n") as fh:
            fh.write("what\ttaxid\tname\tdetail\n")
            fh.writelines("\t".join(map(str, r)) + "\n" for r in out)
        print(f"{len(out):,} rows: {opts.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
