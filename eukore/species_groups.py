"""Groups of species protal files as one (since 2026-12-09, format 9; protal's benchmark evalv0.1):
metadata/species_groups.tsv, one kept name a group.

Why: species_pairs.tsv's `keep` is decided pair by pair and contradicts itself (Bos taurus vs B. gaurus kept gaurus,
vs B. frontalis kept taurus, vs Bison bonasus kept Bison), and protal held only twins out of training: cattle reads
split over B. taurus, B. indicus, B. gaurus, B. javanicus, B. frontalis and Bison, pig reads over Sus scrofa,
S. cebifrons and Phacochoerus. These are species (or one species under several names) whose BUSCO and marker copies
cannot tell them apart at protal's resolution.

The rule (the user's choice of 2026-12-09, "rule A"): two species of species_pairs.tsv are linked where their median
identity is GENUS_ID% or more within a genus, CROSS_ID% or more across genera of one family (never across families),
over LOCI_MIN shared loci or more, neither of them a crossed species (ncbi.crossed, left out of the package since
2026-12-09) nor an isolate's name (an isolate twinned so closely was dropped: dropped.py). Groups are stars: the
species are taken in the kept order (below), and each one not yet in a group forms a group with its linked species not
yet in one; a member is linked to its group's kept species itself, never through a chain (a chain of 99% links would
join species far apart). A named hybrid species ("Genus x epithet") may be a member, never the kept name.
The kept name, by: a model species (data/model_species.tsv), a RefSeq genome (GCF_), not a named hybrid, type
material, the better tier, more loci, the older taxid. species_pairs.tsv's `keep` follows the groups (a pair within a
group keeps its kept species, its note says so).

In the 2026.11 package (protal's eukaryote_twins.tsv): 1,928 groups of 3,946 species, 166 of them across genera (Bison
and Bos; Phacochoerus, Sus and Babyrousa at 99.1-99.6%).

The package's species are not merged: the table is for protal, which files a group's members' reads under its kept
species in its own conversion. A user of the package sees each species as NCBI names it (its pairs in
species_pairs.tsv); a merge is the same-species merge's (same_species.py), for an isolate whose genome is a named
species' (an error of naming).
"""

import collections

from . import ncbi as ncbi_mod
from .species_pairs import TIER_ORDER

GENUS_ID = 99.0   # within a genus: median identity at least
CROSS_ID = 99.5   # across genera of one family
LOCI_MIN = 100    # over so many shared loci at least
RANKS = {"genus": GENUS_ID, "family": CROSS_ID}  # species_pairs' shared_rank -> the identity needed
TABLE = "metadata/species_groups.tsv"
COLUMNS = ("group", "kept_taxid", "kept_name", "taxid", "name", "role", "median_identity", "loci_shared",
           "shared_rank", "kept_by")
NOTE = "kept by its group (species_groups.tsv)"


def named_hybrid(name):
    from .same_species import hybrid_named  # noqa: PLC0415
    return hybrid_named(name)


def member(name):
    """Whether a species may be in a group: not crossed, not an isolate's name."""
    return not ncbi_mod.crossed(name) and not ncbi_mod.ISOLATE.match(name or "")


def kept_key(sp, name, info, model):
    """The kept order's key of a species (lower is kept first) -> (key, the words of each place)."""
    i = info.get(sp, {})
    return (sp not in model, not str(i.get("fetched") or i.get("accession") or "").startswith("GCF_"),
            named_hybrid(name), (i.get("type_material") or "-") in ("-", ""), TIER_ORDER.get(i.get("tier"), 3),
            -int(i.get("loci") or 0), sp)


WHYS = ("a model species", "a RefSeq genome", "not a named hybrid", "type material", "the better tier", "more loci",
        "the older taxid")


def groups(pair_rows, info, model=()):
    """species_pairs' rows (taxid_a, name_a, taxid_b, name_b, median_identity, loci_shared, shared_rank) -> the
    table's rows (COLUMNS), a group's kept species first. info: {species taxid: dict(accession, fetched, tier,
    type_material, loci)} of the representatives; model: the model species' taxids."""
    model = set(model)
    links, names = collections.defaultdict(dict), {}
    for r in pair_rows:
        a, b = int(r["taxid_a"]), int(r["taxid_b"])
        names[a], names[b] = r["name_a"], r["name_b"]
        need = RANKS.get(r.get("shared_rank"))
        if need is None or r.get("median_identity") in (None, "", "-") or int(r["loci_shared"]) < LOCI_MIN:
            continue
        m = float(r["median_identity"])
        if m < need or not member(names[a]) or not member(names[b]):
            continue
        links[a][b] = links[b][a] = (m, int(r["loci_shared"]), r["shared_rank"])
    keys = {sp: kept_key(sp, names[sp], info, model) for sp in links}
    out, done = [], set()
    for hub in sorted(links, key=keys.get):
        if hub in done or named_hybrid(names[hub]):
            continue
        members = sorted((t for t in links[hub] if t not in done), key=keys.get)
        if not members:
            continue
        done.update([hub, *members])
        # why the kept one: the first place where it beats the member next in the order
        why = next((w for w, x, y in zip(WHYS, keys[hub], keys[members[0]]) if x != y), WHYS[-1])
        common = dict(group=hub, kept_taxid=hub, kept_name=names[hub])
        out.append(dict(common, taxid=hub, name=names[hub], role="kept", median_identity="-", loci_shared="-",
                        shared_rank="-", kept_by=why))
        for t in members:
            m, n, rank = links[hub][t]
            out.append(dict(common, taxid=t, name=names[t], role="member", median_identity=m, loci_shared=n,
                            shared_rank=rank, kept_by="-"))
    return out


def harmonize(pair_rows, group_rows, info):
    """species_pairs' rows whose two species are of one group: `keep` that group's kept species (in place)."""
    group_of = {int(r["taxid"]): r for r in group_rows}
    for r in pair_rows:
        ga, gb = group_of.get(int(r["taxid_a"])), group_of.get(int(r["taxid_b"]))
        if ga is None or gb is None or ga["group"] != gb["group"]:
            continue
        kept = int(ga["kept_taxid"])
        r["keep_accession"] = info.get(kept, {}).get("accession", "-")
        r["keep_name"] = ga["kept_name"]
        r["note"] = NOTE if r.get("note") in (None, "", "-") else f"{NOTE}; {r['note']}"
    return pair_rows


def summary(rows):
    """The manifest's counts: groups, species in them, groups across genera, the largest groups."""
    by = collections.defaultdict(list)
    for r in rows:
        by[r["group"]].append(r)
    across = [g for g, v in by.items() if len({str(x["name"]).split()[0] for x in v}) > 1]
    largest = sorted(by.values(), key=lambda v: (-len(v), v[0]["kept_name"]))[:5]
    return dict(groups=len(by), species=len(rows), across_genera=len(across), genus_id=GENUS_ID, cross_id=CROSS_ID,
                loci_min=LOCI_MIN, largest=[f"{v[0]['kept_name']} ({len(v)})" for v in largest])
