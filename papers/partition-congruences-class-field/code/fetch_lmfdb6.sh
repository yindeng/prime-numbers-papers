#!/bin/sh
# Download the two LMFDB pages of level-6 newforms (weights up to 200) that are too large to keep in the repository
# (18 MB and 21 MB). The third page, l6_200.json, is committed. Used by exp717_spt_alone and exp720_spt_square_class.
# Run from the paper folder: sh code/fetch_lmfdb6.sh
set -e
cd "$(dirname "$0")"
U='https://www.lmfdb.org/api/mf_newforms/?level=6&char_orbit_index=1&_format=json&_fields=label,dim,weight,atkin_lehner_eigenvals,traces&_max_count=100&_offset='
for d in exp717_spt_alone exp720_spt_square_class; do
  for o in 0 100; do
    f=$d/lmfdb6/l6_$(printf %03d $o).json
    [ -s "$f" ] || curl -sSf -o "$f" "$U$o"
  done
done
echo "LMFDB pages in place."
