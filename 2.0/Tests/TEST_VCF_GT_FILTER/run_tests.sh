#!/bin/bash

# --vcf-gt-filter: no-call genotypes whose FORMAT/FT is not 'PASS' or '.'.
# Checks FT before/after other quality fields, absent FT (passes), multi-valued
# FT ('FAIL;LowGQ' is one value), listed extra passing values, phased,
# multiallelic and dosage records, combination with --vcf-min-gq/--vcf-min-lad,
# the missing-header warning, and that --bcf is rejected.

set -exo pipefail

cat > tmp_in.vcf << 'VCFEOF'
##fileformat=VCFv4.2
##contig=<ID=1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="g">
##FORMAT=<ID=FT,Number=1,Type=String,Description="f">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">
##FORMAT=<ID=LAD,Number=.,Type=Integer,Description="l">
##FORMAT=<ID=DS,Number=A,Type=Float,Description="d">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	a	b	c	d	e	f
1	10	v1	A	G	.	PASS	.	GT:FT:GQ	0/1:PASS:30	0/1:FAIL:30	0/1:.:30	0/1:LowGQ:30	0/1	0/1:FAIL;LowGQ:5
1	20	v2	A	G	.	PASS	.	GT:GQ:LAD:FT	0|1:30:5,5:PASS	0|1:30:5,5:FAIL	1|0:10:5,5:PASS	0|1:30:1,1:PASS	0|1:30:5,5	0|1:30
1	30	v3	A	C,G	.	PASS	.	GT:FT	1/2:PASS	1/2:FAIL	0/2:LowGQ	2/2:.	0/1:PASS	1/1:FAIL
1	40	v4	A	G	.	PASS	.	GT:DS:FT	0/1:1:PASS	0/1:1:FAIL	1/1:2:PASS	0/0:0:LowGQ	0/1:1	0/0:0:.
1	50	v5	A	G	.	PASS	.	GT:GQ	0/1:30	0/1:30	0/1:30	0/1:30	0/1:30	0/1:30
VCFEOF
sed "/ID=FT/d" tmp_in.vcf > tmp_in_noft.vcf
# (multiallelic dosage import is not supported, so drop v3 for dosage=DS)
grep -v "	v3	" tmp_in.vcf > tmp_in_ds.vcf

$1/plink2 $2 $3 --vcf tmp_in.vcf --export vcf --out tmp_none
$1/plink2 $2 $3 --vcf tmp_in.vcf --vcf-gt-filter --export vcf --out tmp_ft
$1/plink2 $2 $3 --vcf tmp_in.vcf --vcf-gt-filter LowGQ --export vcf --out tmp_ft_lowgq
$1/plink2 $2 $3 --vcf tmp_in.vcf --vcf-gt-filter --vcf-min-gq 20 --vcf-min-lad 8 --export vcf --out tmp_ft_qual
$1/plink2 $2 $3 --vcf tmp_in_ds.vcf dosage=DS --export vcf --out tmp_none_ds
$1/plink2 $2 $3 --vcf tmp_in_ds.vcf dosage=DS --vcf-gt-filter --export vcf --out tmp_ft_ds
$1/plink2 $2 $3 --vcf tmp_in_noft.vcf --vcf-gt-filter --export vcf --out tmp_noft
grep -q 'No FORMAT/FT key found' tmp_noft.log

python3 - << 'PYEOF'
def gts(fname):
    rows = {}
    for line in open(fname):
        if not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            rows[f[2]] = f[9:]
    return rows

def check(filtered, unfiltered, expect_missing):
    got, base = gts(filtered), gts(unfiltered)
    assert got.keys() == base.keys(), (filtered, got.keys())
    norm = lambda g: "./." if g in (".", "./.", ".|.") else g.replace("|", "/")
    for vid, row in base.items():
        for s, g in enumerate(row):
            want = "./." if s in expect_missing.get(vid, ()) else norm(g)
            assert norm(got[vid][s]) == want, (filtered, vid, "abcdef"[s], got[vid][s], want)

# sample index: a=0 ... f=5
ft = {"v1": {1, 3, 5}, "v2": {1}, "v3": {1, 2, 5}, "v4": {1, 3}}
check("tmp_ft.vcf", "tmp_none.vcf", ft)
check("tmp_ft_lowgq.vcf", "tmp_none.vcf", {"v1": {1, 5}, "v2": {1}, "v3": {1, 5}, "v4": {1}})
check("tmp_ft_qual.vcf", "tmp_none.vcf", dict(ft, v2={1, 2, 3, 5}))
check("tmp_noft.vcf", "tmp_none.vcf", {})
# dosage import path
check("tmp_ft_ds.vcf", "tmp_none_ds.vcf", {k: v for k, v in ft.items() if k != "v3"})
PYEOF

set +e
$1/plink2 $2 $3 --bcf tmp_in.bcf --vcf-gt-filter --make-pgen --out tmp_bcf > /dev/null 2>&1
rc=$?
set -e
[[ $rc -ne 0 && $rc -lt 128 ]] || exit 1
