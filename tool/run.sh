#!/bin/sh
# Sabrefish: run.sh <queries.faa> <db.faa> <out.tsv> <threads>
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$DIR/bin/sabrefish" ]; then
    sh "$DIR/build.sh" >&2
fi
exec "$DIR/bin/sabrefish" "$1" "$2" "$3" "${4:-8}"
