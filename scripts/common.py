"""Helpers shared by the ECMSD scripts."""
import gzip
import sys


def opener(path, mode="rt", encoding=None):
    """Open a text file; '-' is stdin (read modes) or stdout. For reading, gzip is detected by
    content (temp names end in .tmp); for writing, by a .gz name."""
    if path == "-":
        return sys.stdin if mode.startswith("r") else sys.stdout
    if mode.startswith("r"):
        with open(path, "rb") as fh:
            gz = fh.read(2) == b"\x1f\x8b"
    else:
        gz = path.endswith(".gz")
    return gzip.open(path, mode, encoding=encoding) if gz else open(path, mode, encoding=encoding)


def ref_taxid(ref):
    """Taxid of a reference named "<taxid>" or "<taxid>|<accession>"."""
    return ref.split("|", 1)[0]


def load_names(path):
    """taxid -> scientific name from an NCBI names.dmp."""
    names = {}
    with opener(path, "rt", "latin-1") as fh:
        for line in fh:
            if "scientific name" in line:
                its = [x.replace("\t", "") for x in line.rstrip().split("|")]
                names[its[0]] = its[1]
    return names
