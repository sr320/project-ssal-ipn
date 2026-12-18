#!/bin/bash
# Stage the raw reads on gannet. NOT a Hyak job: run it on gannet, or on a
# machine with the gannet volume mounted, inside tmux/screen:
#   bash code/01-download-to-gannet.sh <staging directory> [links file]
# Downloads the 36 FASTQ files of one Macrogen order and checks each against
# the provider's md5sum. Safe to re-run: verified files are skipped and
# partial downloads resume. The links expire two weeks after the report date.
#
# Orders (both have the same 36 file names, so each needs its own directory):
#   run 1  HN00292532 (default)   ->  <gannet>/raw/            links expired ~2026-12-10
#   run 2  HN00295877             ->  <gannet>/raw/HN00295877/  links expire ~2026-12-29
#     bash code/01-download-to-gannet.sh /volume1/v1_web/project-ssal-ipn/raw/HN00295877 \
#       20261215_HN00295877_WGB_Report/assets/spgs/HN00295877_18samples_md5sum_DownloadLink.txt
# The directory must sit under GANNET_WEB (code/00-config.sh).
set -uo pipefail
dest=${1:?usage: $0 <staging directory> [links file]}
repo=$(cd "$(dirname "$0")/.." && pwd)
links=${2:-$repo/20261126_HN00292532_WGB_Report/assets/spgs/HN00292532_18samples_md5sum_DownloadLink.txt}
case $links in /*) ;; *) links=$(pwd)/$links ;; esac
[ -f "$links" ] || { echo "links file not found: $links" >&2; exit 1; }
md5() { if command -v md5sum >/dev/null; then md5sum "$1" | cut -d' ' -f1; else command md5 -q "$1"; fi; }
total=$(tr -d '\r' < "$links" | awk -F'\t' 'NR>1 && $1!=""' | wc -l | tr -d ' ')
mkdir -p "$dest"; cd "$dest" || exit 1
# A run-1 file left here would have the same name as its run-2 counterpart.
if [ -s md5-verified.txt ]; then
  other=$(tr -d '\r' < "$links" | cut -f3 | grep -vxFf - <(cut -d' ' -f1 md5-verified.txt) | head -1)
  [ -n "$other" ] && { echo "md5-verified.txt in $dest lists files from another order ($other); use a separate directory" >&2; exit 1; }
fi
fail=0; n=0
while IFS=$'\t' read -r file size sum url; do
  [ "$file" = File ] || [ -z "$file" ] && continue
  if grep -qs "^$sum  $file\$" md5-verified.txt; then n=$((n+1)); continue; fi
  wget --continue --tries=5 --no-verbose -O "$file" "$url"
  if [ "$(md5 "$file")" = "$sum" ]; then
    echo "$sum  $file" >> md5-verified.txt; n=$((n+1)); echo "OK   $file"
  else
    echo "FAIL $file (md5 mismatch or incomplete)"; fail=1
  fi
done < <(tr -d '\r' < "$links")
echo "verified $n of $total files in $dest"
exit $fail
