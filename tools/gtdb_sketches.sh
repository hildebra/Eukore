#!/bin/bash
# GTDB's species representatives' sourmash sketches made from its genomes (since 2026-12-09), for a release whose
# sketches neither sourmash nor YACHT publishes (eukore/prokaryote_screen.py's RELEASES; r232's hashes come from
# YACHT's index on Zenodo): gtdb-rs<R>-reps.k31.sig.zip as sourmash's own (DNA, k 31, scaled 1,000, no abundances),
# each signature named by its genome's accession (GCA_/GCF_..., which prokaryote_screen.accession_key reads), for
# SOURCES/prokaryote_screen/ under the file name RELEASES gives the release (the index reads either kind of zip).
#
#   bash tools/gtdb_sketches.sh DIR [THREADS]     # RELEASE=232 (the default): GTDB r232's genomes, 192 GB
#   mv DIR/gtdb-rs232-reps.k31.sig.zip SOURCES/prokaryote_screen/<RELEASES' file of the release>
#
# Its steps, each kept where done (a rerun goes on where the last stopped):
#   1. GTDB's genomic_files_reps/gtdb_genomes_reps_r<R>.tar.gz downloaded into DIR (curl, resumed where cut; URL=
#      another source). Network-bound: run it on a node with internet (a download partition). It takes no shared
#      lock and need not wait for one: it leaves the cores free.
#   2. unpacked into DIR/genomes (about the archive's size again; one core, bound by the disk).
#   3. each genome sketched, THREADS at once (one `sourmash sketch dna` a genome, into DIR/sigs). Not network-bound:
#      this step takes the cores (THREADS, default all of the node's). LOCK=<file> runs it under flock on that file
#      (the machine's shared build lock), queued behind any other job holding it; on a cluster, a node of its own.
#   4. the signatures in one zip (sourmash sig cat), written beside and renamed once whole.
#   A genome that could not be sketched is listed in DIR/failed.txt and left out (said at the end).
#   KEEP=1 keeps DIR/genomes and DIR/sigs (else deleted once the zip is whole; the archive is kept).
# Needs: curl, tar, find, xargs, flock (with LOCK), sourmash (envs/eukore.yaml's environment).
set -Eeuo pipefail

DIR=${1:?usage: bash tools/gtdb_sketches.sh DIR [THREADS]   (RELEASE=232, LOCK=<file>, KEEP=1, URL=<archive>)}
THREADS=${2:-$(nproc)}
RELEASE=${RELEASE:-232}
GTDB=https://data.gtdb.ecogenomic.org/releases/release${RELEASE}/${RELEASE}.0
URL=${URL:-$GTDB/genomic_files_reps/gtdb_genomes_reps_r${RELEASE}.tar.gz}
OUT=$DIR/gtdb-rs${RELEASE}-reps.k31.sig.zip
TAR=$DIR/$(basename "$URL")
SIGS=$DIR/sigs
say() { echo "[$(date '+%F %T')] gtdb_sketches: $*"; }

mkdir -p "$DIR"
if [[ -s $OUT ]]; then
  say "$OUT is there: nothing to do"
  exit 0
fi
command -v sourmash > /dev/null || { echo "gtdb_sketches: no sourmash on the PATH (envs/eukore.yaml's)" >&2; exit 1; }

# 1. the archive (network-bound: no lock)
if [[ ! -e $DIR/.downloaded ]]; then
  say "downloading $URL into $TAR"
  curl -fL --retry 10 --retry-delay 60 -C - -o "$TAR" "$URL"
  touch "$DIR/.downloaded"
fi

# 2. unpacked
if [[ ! -e $DIR/.unpacked ]]; then
  say "unpacking $TAR into $DIR/genomes"
  rm -rf "$DIR/genomes"
  mkdir -p "$DIR/genomes"
  tar -xzf "$TAR" -C "$DIR/genomes"
  touch "$DIR/.unpacked"
fi

# 3. each genome sketched, under the shared lock where LOCK names one
if [[ -n ${LOCK:-} ]]; then
  exec 9> "$LOCK"
  say "waiting for the lock $LOCK"
  flock 9
fi
sketch_one() {  # a genome's file -> SIGS/<accession>.sig.gz, its signature named by the accession
  local file=$1 base acc
  base=$(basename "$file")
  if [[ $base =~ ^(GC[AF]_[0-9]+\.[0-9]+) ]]; then
    acc=${BASH_REMATCH[1]}
  else
    acc=${base%%.f*a.gz}
  fi
  [[ -s $SIGS/$acc.sig.gz ]] && return 0
  if sourmash sketch dna -p k=31,scaled=1000,noabund --name "$acc" -o "$SIGS/.$acc.sig.gz" "$file" 2>> "$SIGS/.log"
  then
    mv "$SIGS/.$acc.sig.gz" "$SIGS/$acc.sig.gz"
  else
    rm -f "$SIGS/.$acc.sig.gz"
    echo "$file" >> "$DIR/failed.txt"
  fi
  return 0
}
export -f sketch_one
export SIGS DIR
mkdir -p "$SIGS"
rm -f "$DIR/failed.txt"
n=$(find "$DIR/genomes" -name '*.f*a.gz' | wc -l)
say "sketching $n genomes on $THREADS processes into $SIGS"
find "$DIR/genomes" -name '*.f*a.gz' -print0 | xargs -0 -r -n 1 -P "$THREADS" bash -c 'sketch_one "$1"' _
if [[ -n ${LOCK:-} ]]; then
  exec 9>&-
fi

# 4. one zip of them, renamed once whole
find "$SIGS" -name '*.sig.gz' ! -name '.*' > "$DIR/sigs.txt"
say "writing $(wc -l < "$DIR/sigs.txt") signatures into $OUT"
rm -f "$DIR/.partial.zip"
sourmash sig cat --from-file "$DIR/sigs.txt" -o "$DIR/.partial.zip"
mv "$DIR/.partial.zip" "$OUT"
if [[ ${KEEP:-0} != 1 ]]; then
  rm -rf "$DIR/genomes" "$SIGS" "$DIR/.unpacked" "$DIR/sigs.txt"
fi
if [[ -s $DIR/failed.txt ]]; then
  say "WARNING: $(wc -l < "$DIR/failed.txt") genomes not sketched (listed in $DIR/failed.txt): not in $OUT"
fi
say "$OUT written: move it into SOURCES/prokaryote_screen/"
