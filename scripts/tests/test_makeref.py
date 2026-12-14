"""MakeRef.sh build and update, run against stubs of wget, bbmask.sh and pigz (no network)."""
import gzip
import io
import os
import shutil
import stat
import subprocess
import tarfile
import tempfile
import time
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MAKEREF = os.path.join(ROOT, "shell", "MakeRef.sh")
SCRIPTS = os.path.join(ROOT, "scripts")

WGET = '''#!/usr/bin/env python3
import os, sys
a = sys.argv[1:]
url, out = a[-1], None
for i, x in enumerate(a):
    if x == "-O":
        out = a[i + 1]
    elif x.startswith("-") and x.endswith("O") and len(x) > 2:
        out = a[i + 1]
if url.endswith("RELEASE_NUMBER"):
    data = (os.environ["STUB_RELEASE"] + "\\n").encode()
elif url.endswith("/mitochondrion/"):
    data = b'<a href="mitochondrion.1.1.genomic.fna.gz">x</a>'
else:
    data = open(os.path.join(os.environ["STUB_DATA"], url.rsplit("/", 1)[-1]), "rb").read()
if out in (None, "-"):
    sys.stdout.buffer.write(data)
else:
    open(out, "wb").write(data)
'''
BBMASK = '''#!/usr/bin/env python3
import shutil, sys
kv = dict(x.split("=", 1) for x in sys.argv[1:])
shutil.copy(kv["in"], kv["out"])
'''
PIGZ = '''#!/bin/bash
args=(); c=0
for x in "$@"; do case "$x" in -p) ;; [0-9]*) ;; -c) c=1 ;; *) args+=("$x") ;; esac; done
if [ $c = 1 ]; then gzip -c "${args[@]}"; else gzip -f "${args[@]}"; fi
'''


def write(path, text, mode=None):
    with open(path, "w") as fh:
        fh.write(text)
    if mode:
        os.chmod(path, mode)


class MakeRefTests(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp)
        data, bin_ = os.path.join(self.tmp, "data"), os.path.join(self.tmp, "bin")
        os.mkdir(data)
        os.mkdir(bin_)
        for name, text in (("wget", WGET), ("bbmask.sh", BBMASK), ("pigz", PIGZ)):
            write(os.path.join(bin_, name), text, stat.S_IRWXU)
        with gzip.open(os.path.join(data, "mitochondrion.1.1.genomic.fna.gz"), "wt") as fh:
            fh.write(">NC_000001.1 Gen alpha mitochondrion\n" + "ACGT" * 50 + "\n"
                     ">NC_000002.1 Gen beta mitochondrion\n" + "TTGA" * 50 + "\n")
        with gzip.open(os.path.join(data, "nucl_gb.accession2taxid.gz"), "wt") as fh:
            fh.write("NC_000001\tNC_000001.1\t7\t1\nNC_000002\tNC_000002.1\t9\t2\nXX_1\tXX_1.1\t9\t3\n")
        with tarfile.open(os.path.join(data, "taxdump.tar.gz"), "w:gz") as tar:
            for name, text in (
                    ("nodes.dmp", "1\t|\t1\t|\tno rank\t|\n5\t|\t1\t|\tgenus\t|\n7\t|\t5\t|\tspecies\t|\n9\t|\t5\t|\tspecies\t|\n"),
                    ("names.dmp", "".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in
                                          (("1", "root"), ("5", "Gen"), ("7", "Gen alpha"), ("9", "Gen beta")))),
                    ("merged.dmp", "")):
                raw = text.encode()
                info = tarfile.TarInfo(name)
                info.size, info.mtime = len(raw), time.time()
                tar.addfile(info, io.BytesIO(raw))
        self.env = dict(os.environ, PATH=bin_ + ":" + os.environ["PATH"], STUB_DATA=data, STUB_RELEASE="100")
        self.db = os.path.join(self.tmp, "db")
        os.mkdir(self.db)

    def makeref(self, mode, **env):
        return subprocess.run(["bash", MAKEREF, self.db, SCRIPTS, "1", mode], env=dict(self.env, **env),
                              capture_output=True, text=True)

    def info(self):
        with open(os.path.join(self.db, "db_info.txt")) as fh:
            return dict(l.rstrip("\n").split("\t", 1) for l in fh)

    def fasta_headers(self):
        with gzip.open(os.path.join(self.db, "mitochondrion_refseq_taxid_masked.fna.gz"), "rt") as fh:
            return [l.strip() for l in fh if l.startswith(">")]

    def test_build_then_update_to_a_new_release(self):
        r = self.makeref("build")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.fasta_headers(), [">7", ">9"])  # the XX_ record is not NC_
        self.assertEqual(self.info()["refseq_release"], "100")
        self.assertEqual(self.info()["max_refs_per_taxid"], "1")

        # the bug: the rename step looked for its inputs in the database folder, not in update.new/
        r = self.makeref("update", STUB_RELEASE="101")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.info()["refseq_release"], "101")
        self.assertEqual(self.fasta_headers(), [">7", ">9"])
        self.assertFalse(os.path.exists(os.path.join(self.db, "update.new")))

    def test_update_of_a_current_database_changes_nothing(self):
        self.assertEqual(self.makeref("build").returncode, 0)
        r = self.makeref("update")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("Database is current", r.stdout)

    def stale_stage(self, release):
        """Leftovers of an interrupted update: a one-record download of an older release."""
        stage = os.path.join(self.db, "update.new")
        os.mkdir(stage)
        with gzip.open(os.path.join(stage, "mitochondrion_refseq.fa.gz"), "wt") as fh:
            fh.write(">NC_000001.1 Gen alpha mitochondrion\n" + "ACGT" * 50 + "\n")
        write(os.path.join(stage, "refseq_release.txt"), release + "\n")

    def test_update_discards_a_stale_stage_of_an_older_release(self):
        self.assertEqual(self.makeref("build").returncode, 0)
        self.stale_stage("100")
        r = self.makeref("update", STUB_RELEASE="101")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.info()["refseq_release"], "101")
        self.assertEqual(self.fasta_headers(), [">7", ">9"])

    def test_force_rebuild_downloads_again_despite_a_stage(self):
        self.assertEqual(self.makeref("build").returncode, 0)
        self.stale_stage("100")
        r = self.makeref("rebuild")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.fasta_headers(), [">7", ">9"])

    def test_force_rebuild_of_a_complete_database(self):
        self.assertEqual(self.makeref("build").returncode, 0)
        r = self.makeref("rebuild")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertEqual(self.fasta_headers(), [">7", ">9"])


if __name__ == "__main__":
    unittest.main()
