"""Rename the headers of the RefSeq mitogenome FASTA to their taxid (see rename_fasta)."""
# Author: Martin Kapun
import argparse
import os
import sys

from common import opener


def load_taxid_dict(fh):
    """Parse a tab-separated name<tab>taxid stream into a name->taxid dict."""
    taxid_dict = {}
    for l in fh:
        name, taxid = l.rstrip().split("\t")
        taxid_dict[name] = taxid
    return taxid_dict


def rename_fasta(in_fh, out_fh, taxid_dict, all_per_taxid=False):
    """
    Rewrite a FASTA stream, replacing each header with its taxid (drops the
    sequence description). Keeps only the first sequence seen per taxid;
    later sequences mapping to an already-written taxid (or to a name not in
    taxid_dict) are dropped entirely. With all_per_taxid every sequence with a taxid
    is kept and named <taxid>|<accession>, so reference names stay unique.
    """
    seen_taxids = set()
    skip = False
    for line in in_fh:
        if line.startswith(">"):
            name = line[1:].rstrip().split(" ")[0]
            if name in taxid_dict and all_per_taxid:
                skip = False
                out_fh.write(f">{taxid_dict[name]}|{name}\n")
                continue
            if name in taxid_dict and taxid_dict[name] not in seen_taxids:
                skip = False
                seen_taxids.add(taxid_dict[name])
                out_fh.write(f">{taxid_dict[name]}\n")
                continue
            else:
                skip = True
        if not skip:
            out_fh.write(line)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, help="Input FASTA (plain or gzipped)")
    p.add_argument("--Taxid", required=True, help="accession<tab>taxid table")
    p.add_argument("--output", required=True, help="Output file")
    p.add_argument("--all-per-taxid", action="store_true",
                   help="keep every sequence of a taxid, with headers <taxid>|<accession> (default: only the first, header <taxid>)")
    a = p.parse_args(argv)
    for path, what in ((a.input, "Input"), (a.Taxid, "Taxid")):
        if not os.path.isfile(path):
            sys.exit(f"Error: {what} file {path} does not exist.")
    with opener(a.Taxid, "rt", "latin-1") as tx_fh:
        taxid_dict = load_taxid_dict(tx_fh)
    with opener(a.input, "rt", "latin-1") as f, open(a.output, "wt") as o:
        rename_fasta(f, o, taxid_dict, a.all_per_taxid)


if __name__ == "__main__":
    main()
