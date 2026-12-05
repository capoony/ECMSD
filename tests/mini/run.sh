#!/bin/bash
# Run the mini-DB test (needs the ECMSD conda env on PATH: minimap2, Rscript).
exec python3 -m unittest -v "$(dirname "$(realpath "$0")")/test_mini_db_run.py"
