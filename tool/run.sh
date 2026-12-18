#!/bin/sh
# TesseraMSA entry point:  run.sh <in.fasta> <out.afa> <threads>
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
IN="$1"
OUT="$2"
TH="${3:-1}"
case "$TH" in
  ''|*[!0-9]*) TH=1 ;;
esac
if [ -z "$IN" ] || [ -z "$OUT" ]; then
  echo "usage: run.sh <in.fasta> <out.afa> [threads]" >&2
  exit 2
fi
BIN="$DIR/tessera"
if [ ! -x "$BIN" ] && [ -f "$DIR/build.sh" ]; then
  ( cd "$DIR" && sh build.sh >"$DIR/build.log" 2>&1 ) || true
fi
OD=$(dirname "$OUT")
[ -n "$OD" ] && [ ! -d "$OD" ] && mkdir -p "$OD" 2>/dev/null
if [ -x "$BIN" ]; then
  "$BIN" "$IN" "$OUT" "$TH"
  rc=$?
  if [ "$rc" -eq 0 ] && [ -s "$OUT" ]; then
    exit 0
  fi
  echo "tessera: binary failed (rc=$rc), using python fallback" >&2
fi
python3 "$DIR/fallback.py" "$IN" "$OUT" "$TH"
exit $?
