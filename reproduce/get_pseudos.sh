#!/usr/bin/env bash
# Download PseudoDojo NC v0.4 PBE "standard" tables (SR and FR) and put the
# Ba / Mg / Bi files into ./pseudo_nc with the names used by the input decks.
set -euo pipefail
mkdir -p pseudo_nc tmp_pp
cd tmp_pp
for t in nc-sr-04_pbe_standard_upf nc-fr-04_pbe_standard_upf; do
  [ -f $t.tgz ] || curl -L -o $t.tgz "https://www.pseudo-dojo.org/pseudos/$t.tgz"
  mkdir -p $t && tar xzf $t.tgz -C $t
done
for el in Ba Mg Bi; do
  cp "$(find nc-sr-04_pbe_standard_upf -name "$el.upf")" ../pseudo_nc/${el}_SR.upf
  cp "$(find nc-fr-04_pbe_standard_upf -name "$el.upf")" ../pseudo_nc/${el}_FR.upf
done
cd .. && rm -rf tmp_pp
echo "pseudo_nc/ now contains:"; ls -1 pseudo_nc
echo
echo "valence electrons (expect Ba 10, Mg 10, Bi 15 -> 10 + 2*10 + 2*15 = 60):"
grep -H z_valence pseudo_nc/*_FR.upf
echo
echo "FR files must say has_so=\"T\":"
grep -H has_so pseudo_nc/*_FR.upf
