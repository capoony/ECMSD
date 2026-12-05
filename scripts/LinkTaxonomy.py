"""Assign the reads of the ECMSD PAF to the credible references and write the taxonomic summary.

Only references marked credible in the evidence table (assess_references.py) that pass the coverage
threshold are reported. A read is assigned to every credible reference it is compatible with (any
equally best-scoring alignment in the PAF); a read compatible with several is split between them in
the proportion of their discriminatory reads (column Weight). No assignment to a higher taxonomic level.
"""
# Author: Martin Kapun
import argparse
import functools
import sys
from collections import defaultdict as d

from common import load_names, opener, ref_taxid

parents = {}
rank_dict = {}
names = {}

RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "genus", "species", "subspecies"]
RANK_INDEX = {rank: i for i, rank in enumerate(RANKS)}


@functools.lru_cache(maxsize=None)
def taxon_trace(node):
    """Trace the taxonomic path from a node to the root."""
    rank = []
    name_path = []
    while True:
        rank.append(rank_dict[node])
        name_path.append(names.get(node, ""))

        if node == '1':
            break

        if node in parents:
            node = parents[node]
        else:
            sys.exit(f"{node}\tSomething may be wrong!")

    return "|".join(reversed(rank)), "|".join(reversed(name_path))


def load_coverage(coverage_file, threshold):
    """
    Loads the coverage file and returns a set of taxIDs whose percentage of
    covered reference positions meets or exceeds the given threshold.

    The coverage file is expected to have columns:
        reference  ref_length  mean_coverage  std_coverage  pct_covered
    The reference name is the taxID itself.
    Threshold is a percentage value (0-100).
    """
    passing = set()
    with open(coverage_file, "r") as fh:
        next(fh)  # skip header
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            ref_name = parts[0]
            try:
                pct_covered = float(parts[4])
            except ValueError:
                continue
            if pct_covered >= threshold:
                passing.add(ref_name)
    return passing


def fallback_label(name_path, chosen_rank):
    """
    Pick the label for `chosen_rank` out of a 9-element name_path (domain..subspecies,
    "NA" where unresolved). Most references are only resolved to species level, so
    where the requested rank is "NA" walk up to the next coarser rank that is
    populated rather than labelling them all "Unknown".
    """
    idx = RANK_INDEX[chosen_rank]
    label = name_path[idx]
    while label == "NA" and idx > 0:
        idx -= 1
        label = name_path[idx]
    if label == "NA":
        label = "Unknown"
    return label


def load_taxonomy(nodes_path, names_path):
    """Fill the module-level parents, rank_dict and names from NCBI nodes.dmp and names.dmp."""
    print("Loading taxonomy data from nodes.dmp and names.dmp ...")
    with opener(nodes_path, "rt", "latin-1") as node:
        for line in node:
            its = [x.replace("\t", "") for x in line.rstrip().split("|")]
            parents[its[0]] = its[1]
            rank_dict[its[0]] = its[2]

    print("Loading names data from names.dmp ...")
    names.update(load_names(names_path))


def load_evidence(path):
    """References marked credible in the table written by assess_references.py.
    Returns a dict: reference -> number of discriminatory reads."""
    credible = {}
    with open(path, "r") as fh:
        header = next(fh).rstrip("\n").split("\t")
        try:
            i_ref, i_ok = header.index("reference"), header.index("credible")
            i_disc = header.index("discriminatory_reads")
        except ValueError:
            sys.exit(f"{path} is not a reference evidence table written by assess_references.py")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > max(i_ref, i_ok, i_disc) and parts[i_ok] == "yes":
                credible[parts[i_ref]] = int(parts[i_disc])
    return credible


def split_weights(members, credible):
    """Share of one read per reference: 1 for a single reference; for several credible
    references, their discriminatory reads / the sum over all of them (equal shares if
    the sum is 0). Returns a dict: reference -> weight."""
    if len(members) == 1:
        return {members[0]: 1.0}
    disc = [credible[r] for r in members]
    total = sum(disc)
    if total == 0:
        return {r: 1.0 / len(members) for r in members}
    return {r: n / total for r, n in zip(members, disc)}


def load_compatible_hits(paf_path, min_mapq):
    """Per read: (query length, MAPQ of its first alignment) and the distinct references of all
    its compatible (equally best-scoring) alignments, as written by select_best_alignments.py.
    A read is kept when the best MAPQ of its alignments reaches min_mapq. Only these two fields
    are kept, not the whole PAF line, so that memory stays small for deep samples.
    Returns a dict: read_name -> ((length, mapq), [reference, ...])."""
    reads = {}
    with opener(paf_path) as fh:
        for line in fh:
            fields = line.rstrip().split("\t")
            if len(fields) < 12:
                continue
            mapq = int(fields[11])
            entry = reads.get(fields[0])
            if entry is None:
                reads[fields[0]] = [(fields[1], fields[11]), [fields[5]], mapq]
            else:
                if fields[5] not in entry[1]:
                    entry[1].append(fields[5])
                entry[2] = max(entry[2], mapq)
    return {read: (e[0], e[1]) for read, e in reads.items() if e[2] >= min_mapq}


def assign_reads(a, credible, passing_taxids, export):
    """Write one Weight row per read and credible reference to `export`. Returns
    (read count per unit, reads per reference of each unit, per-unit labels, assignment counts)."""
    # unit: what credibility, assignment and splitting count; the taxid of the reference
    # when references of one taxid are grouped, else the reference itself
    unit = ref_taxid if a.GroupByTaxid else (lambda r: r)
    compatible = load_compatible_hits(a.PAF, a.MapQuality)
    print(f"PAF loaded: {len(compatible)} reads passed MQ filter.")

    ref_read_counts = d(int)
    member_counts = d(lambda: d(int))   # unit -> reference -> reads, to name a unit's best reference
    labels = {}                         # unit -> (taxid, name, species, subspecies)
    path_cache = {}
    n_assigned = n_shared = n_unassigned = 0

    def name_path_of(taxId):
        if taxId not in path_cache:
            node_path, name_path_str = taxon_trace(taxId)
            rank_name = dict(zip(node_path.split("|"), name_path_str.split("|")))
            path_cache[taxId] = [rank_name.get(rank, "NA") for rank in RANKS]
        return path_cache[taxId]

    for seqId, ((length, mapq), refs) in compatible.items():
        units = []
        for r in refs:
            u = unit(r)
            member_counts[u][r] += 1
            if u not in units:
                units.append(u)
        members = [u for u in units if u in passing_taxids and ref_taxid(u) in names]
        if not members:
            n_unassigned += 1
            continue
        # A read compatible with several credible references is split between them in the
        # proportion of their discriminatory reads; only credible references are ever
        # reported, never a higher taxonomic level
        if len(members) > 1:
            n_shared += 1
        n_assigned += 1
        for ref, weight in split_weights(members, credible).items():
            Tax = "\t".join(["_".join(x.split()) for x in name_path_of(ref_taxid(ref))])
            export.write(f"{seqId}\t{ref_taxid(ref)}\t{length}\t{mapq}\t{Tax}\t{weight:.6g}\n")

        for ref_name in members:
            ref_read_counts[ref_name] += 1
            if ref_name not in labels:
                ref_path = name_path_of(ref_taxid(ref_name))
                label = fallback_label(ref_path, a.TaxonomicHierarchy)
                labels[ref_name] = (ref_taxid(ref_name), "_".join(label.split()),
                                    "_".join((ref_path[7] if ref_path[7] != "NA" else "Unknown sp").split()),
                                    "_".join(ref_path[8].split()))
    print(f"Reads assigned: {n_assigned}, of which {n_shared} are compatible with several credible "
          f"references and were split between them in proportion to their discriminatory reads; "
          f"reads without a credible reference: {n_unassigned}")
    return ref_read_counts, member_counts, labels


def write_ref_summary(path, ref_read_counts, member_counts, labels, group_by_taxid):
    """Ranked reference summary for plotting."""
    with open(path, "wt") as ref_out:
        ref_out.write("ref_name\ttaxid\ttaxon_name\tspecies_name\tsubspecies_name\tread_count\n")
        for ref_name, count in sorted(ref_read_counts.items(), key=lambda x: -x[1]):
            # a grouped unit is shown by its reference with the most reads (a PAF target name)
            shown = max(member_counts[ref_name].items(), key=lambda x: (x[1], x[0]))[0] \
                if group_by_taxid else ref_name
            ref_out.write("\t".join((shown,) + labels[ref_name] + (str(count),)) + "\n")


def run(a):
    if a.TaxonomicHierarchy not in RANK_INDEX:
        sys.exit(f"Unknown rank '{a.TaxonomicHierarchy}'. Choose from: {', '.join(RANKS)}")
    load_taxonomy(a.Nodes, a.Names)

    passing_taxids = load_coverage(a.Coverage, float(a.CovThreshold))
    if a.GroupByTaxid:
        passing_taxids = {ref_taxid(r) for r in passing_taxids}
    print(f"References passing coverage threshold (>= {a.CovThreshold}% of reference covered): {len(passing_taxids)}")
    credible = load_evidence(a.Evidence)
    passing_taxids &= set(credible)
    print(f"References with credible discriminatory evidence: {len(credible)}; "
          f"passing the coverage threshold as well: {len(passing_taxids)}")

    print("Loading PAF alignments...")
    with open(a.output + ".txt", "wt") as export:
        export.write("SeqID\tTaxID\tLength\tMappingQuality\t" + "\t".join(RANKS) + "\tWeight\n")
        counts = assign_reads(a, credible, passing_taxids, export)
    write_ref_summary(a.output + ".ref_summary.txt", *counts, a.GroupByTaxid)
    print(f"Reference summary written to: {a.output}.ref_summary.txt")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--Nodes", required=True, help="NCBI nodes.dmp")
    p.add_argument("--Names", required=True, help="NCBI names.dmp")
    p.add_argument("--PAF", required=True, help="PAF written by select_best_alignments.py (plain or .gz)")
    p.add_argument("--Coverage", required=True,
                   help="coverage.py table (TSV with columns: reference, ref_length, mean_coverage, std_coverage, pct_covered)")
    p.add_argument("--Evidence", required=True,
                   help="reference evidence table of assess_references.py; only references marked credible are reported")
    p.add_argument("--output", required=True, help="output prefix")
    p.add_argument("--CovThreshold", type=float, default=50,
                   help="minimum percentage of the reference covered by reads (0-100) to retain it (default: 50)")
    p.add_argument("--TaxonomicHierarchy", default="species",
                   help="taxonomic rank used as the label in the ref_summary (%s); where a reference is not resolved to it, "
                        "the label walks up to the next coarser populated rank (default: species)" % ", ".join(RANKS))
    p.add_argument("--MapQuality", type=int, default=0,
                   help="minimum best MAPQ of a read's alignments (default: 0; the pipeline filters in select_best_alignments.py)")
    p.add_argument("--GroupByTaxid", action="store_true",
                   help="treat all references of one taxid (names <taxid>|<accession>) as one unit, as assess_references.py --group-by-taxid")
    run(p.parse_args(argv))


if __name__ == "__main__":
    main()
