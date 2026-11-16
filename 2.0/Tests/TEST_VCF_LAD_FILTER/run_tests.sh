#!/bin/bash

# --vcf-min-lad / --vcf-max-lad: genotype filter on the sum of FORMAT/LAD.
# Checks FORMAT order (GQ before/after LAD, no GQ), missing and dropped LAD
# (count as 0, or pass with 'missing-pass'; a partly missing LAD still counts
# its '.' entries as 0), haploid ceil(min/2) at both short and >10-allele
# sites, explicit 'diploid='/'haploid=' thresholds, LAD values needing int16
# in BCF, BCF/VCF agreement, and that --vcf-min-dp is unaffected apart from
# its own 'diploid='/'haploid=' modifiers.  The phased record (v6) is
# VCF-only.

set -exo pipefail

python3 make_inputs.py

$1/plink2 $2 $3 --vcf lad.vcf --export vcf --out tmp_none
$1/plink2 $2 $3 --vcf lad.vcf --vcf-min-gq 20 --vcf-min-lad 10 --export vcf --out tmp_vcf
$1/plink2 $2 $3 --bcf lad.bcf --vcf-min-gq 20 --vcf-min-lad 10 --export vcf --out tmp_bcf
$1/plink2 $2 $3 --vcf lad.vcf --vcf-max-lad 250 --export vcf --out tmp_vcf_max
$1/plink2 $2 $3 --bcf lad.bcf --vcf-max-lad 250 --export vcf --out tmp_bcf_max
$1/plink2 $2 $3 --vcf lad.vcf --vcf-min-gq 20 --vcf-min-lad 10 missing-pass --export vcf --out tmp_vcf_mp
$1/plink2 $2 $3 --bcf lad.bcf --vcf-min-gq 20 --vcf-min-lad 10 missing-pass --export vcf --out tmp_bcf_mp
$1/plink2 $2 $3 --vcf lad.vcf --vcf-min-gq 20 --vcf-min-lad diploid=10 haploid=5 --export vcf --out tmp_vcf_k5
$1/plink2 $2 $3 --vcf lad.vcf --vcf-min-gq 20 --vcf-min-lad diploid=10 haploid=6 --export vcf --out tmp_vcf_k6
$1/plink2 $2 $3 --bcf lad.bcf --vcf-min-gq 20 --vcf-min-lad diploid=10 haploid=6 --export vcf --out tmp_bcf_k6
$1/plink2 $2 $3 --vcf lad.vcf --vcf-max-lad diploid=250 haploid=5 --export vcf --out tmp_vcf_kmax
$1/plink2 $2 $3 --bcf lad.bcf --vcf-max-lad diploid=250 haploid=5 --export vcf --out tmp_bcf_kmax
$1/plink2 $2 $3 --vcf dp.vcf --export vcf --out tmp_dp_none
$1/plink2 $2 $3 --vcf dp.vcf --vcf-min-dp 10 --export vcf --out tmp_dp
$1/plink2 $2 $3 --vcf dp.vcf --vcf-min-dp diploid=10 haploid=5 --export vcf --out tmp_dp_k

python3 - << 'PYEOF'
def gts(fname):
    rows = {}
    for line in open(fname):
        if not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            rows[f[2]] = f[9:]
    return rows

def check(filtered, unfiltered, expect_missing, skip=()):
    got, base = gts(filtered), gts(unfiltered)
    base = {k: v for k, v in base.items() if k not in skip}
    assert got.keys() == base.keys(), (filtered, got.keys())
    # compare calls only; separator display for homozygous/haploid calls varies
    norm = lambda g: "./." if g in (".", "./.", ".|.") else g.replace("|", "/")
    for vid, row in base.items():
        for s, g in enumerate(row):
            want = "./." if s in expect_missing.get(vid, ()) else norm(g)
            assert norm(got[vid][s]) == want, (filtered, vid, "abcdefgh"[s], got[vid][s], want)

# sample index: a=0 ... h=7
mins = {"v1": {1, 2, 3, 4, 7}, "v2": {1, 2, 3, 6}, "v3": {1, 3, 4, 5}, "v4": {1, 3, 6, 7}, "v5": {3, 5, 7}, "v6": {1, 2, 4, 6}}
check("tmp_vcf.vcf", "tmp_none.vcf", mins)
check("tmp_bcf.vcf", "tmp_none.vcf", mins, skip={"v6"})
maxes = {"v5": {4}}
check("tmp_vcf_max.vcf", "tmp_none.vcf", maxes)
check("tmp_bcf_max.vcf", "tmp_none.vcf", maxes, skip={"v6"})
# 'missing-pass': entirely missing ('.') or absent LAD passes; partial
# ('4,.' in v1, sample e) still counts '.' as 0
mp = {"v1": {1, 2, 4}, "v2": {1, 2, 3, 6}, "v3": {1, 3}, "v4": {1, 3, 6, 7}, "v5": {3, 5, 7}, "v6": {1, 2}}
check("tmp_vcf_mp.vcf", "tmp_none.vcf", mp)
check("tmp_bcf_mp.vcf", "tmp_none.vcf", mp, skip={"v6"})
# diploid=10 haploid=5 is the same as a bare 10; haploid=6 also removes the
# haploid calls with LAD 5 (v3 c, v6 d)
check("tmp_vcf_k5.vcf", "tmp_none.vcf", mins)
k6 = dict(mins, v3={1, 2, 3, 4, 5}, v6={1, 2, 3, 4, 6})
check("tmp_vcf_k6.vcf", "tmp_none.vcf", k6)
check("tmp_bcf_k6.vcf", "tmp_none.vcf", k6, skip={"v6"})
# haploid max 5: v2 c/f (12, 6), v3 c (5 kept), v4 a (6), v5 c (6)
kmax = {"v2": {2, 5}, "v4": {0}, "v5": {2, 4}}
check("tmp_vcf_kmax.vcf", "tmp_none.vcf", kmax)
check("tmp_bcf_kmax.vcf", "tmp_none.vcf", kmax, skip={"v6"})
# --vcf-min-dp still reads FORMAT/DP (LAD ignored; missing DP passes); a bare
# value is not halved for haploid calls, haploid= sets it
check("tmp_dp.vcf", "tmp_dp_none.vcf", {"d1": {0, 4, 7}})
check("tmp_dp_k.vcf", "tmp_dp_none.vcf", {"d1": {0, 4}})
PYEOF

# DP and LAD flags cannot be combined.
set +e
$1/plink2 $2 $3 --vcf lad.vcf --vcf-min-dp 5 --vcf-min-lad 5 --export vcf --out tmp_conflict > /dev/null 2>&1
rc=$?
set -e
[[ $rc -ne 0 && $rc -lt 128 ]] || exit 1
grep -q 'cannot be used with' tmp_conflict.log

# Malformed modifier combinations are errors.
for bad in "10 diploid=10" "diploid=10 diploid=12" "missing-pass" "10 20"; do
  set +e
  $1/plink2 $2 $3 --vcf lad.vcf --vcf-min-lad ${bad} --export vcf --out tmp_bad > /dev/null 2>&1
  rc=$?
  set -e
  [[ $rc -ne 0 && $rc -lt 128 ]] || exit 1
done
set +e
$1/plink2 $2 $3 --vcf lad.vcf --vcf-max-lad 10 missing-pass --export vcf --out tmp_bad > /dev/null 2>&1
rc=$?
set -e
[[ $rc -ne 0 && $rc -lt 128 ]] || exit 1
# keyed --vcf-min-dp is VCF-only
set +e
$1/plink2 $2 $3 --bcf lad.bcf --vcf-min-dp diploid=10 haploid=5 --export vcf --out tmp_bad > /dev/null 2>&1
rc=$?
set -e
[[ $rc -ne 0 && $rc -lt 128 ]] || exit 1
grep -q 'supported with --bcf' tmp_bad.log
