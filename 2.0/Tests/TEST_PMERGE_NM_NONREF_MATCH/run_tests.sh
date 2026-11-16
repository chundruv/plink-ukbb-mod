#!/bin/bash

# --merge-mode nm-nonref-match: like nm-match, but a conflict between a
# hom-ref call and a non-ref call resolves to the non-ref call; conflicts
# between two different non-ref calls still become missing.  For merging
# records that become duplicates after left-normalization, where each
# carrier is hom-ref in all but one of them.  Covers both directions (keep
# vs. promote), phased calls, multiallelic (patch) calls, and missing calls,
# and checks that nm-match is unchanged.

set -exo pipefail

hdr='##fileformat=VCFv4.2
##contig=<ID=1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="g">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	a	b	c	d	e	f'
{
  printf '%s\n' "${hdr}"
  printf '1\t10\tv1\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\t0/1\t0/1\t./.\t0/0\n'
  printf '1\t20\tv2\tA\tT\t.\tPASS\t.\tGT\t0|1\t0/0\t0/0\t1/1\t0/0\t0/0\n'
  printf '1\t30\tv3\tA\tC,G\t.\tPASS\t.\tGT\t0/2\t0/0\t0/1\t1/2\t0/0\t2/2\n'
} > tmp_in1.vcf
{
  printf '%s\n' "${hdr}"
  printf '1\t10\tv1\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\t1/1\t0/1\t0/1\t0/0\n'
  printf '1\t20\tv2\tA\tT\t.\tPASS\t.\tGT\t0/0\t1|0\t0/0\t0/0\t0/0\t./.\n'
  printf '1\t30\tv3\tA\tC,G\t.\tPASS\t.\tGT\t0/0\t1/2\t0/2\t1/2\t0/0\t0/0\n'
} > tmp_in2.vcf
$1/plink2 $2 $3 --vcf tmp_in1.vcf --make-pgen --out tmp_f1
$1/plink2 $2 $3 --vcf tmp_in2.vcf --make-pgen --out tmp_f2
printf 'tmp_f1\ntmp_f2\n' > tmp_list.txt
printf 'tmp_f2\ntmp_f1\n' > tmp_list_rev.txt

$1/plink2 $2 $3 --pmerge-list tmp_list.txt --merge-mode nm-match --export vcf --out tmp_nm
$1/plink2 $2 $3 --pmerge-list tmp_list.txt --merge-mode nm-nonref-match --export vcf --out tmp_nonref
$1/plink2 $2 $3 --pmerge-list tmp_list_rev.txt --merge-mode nm-nonref-match --export vcf --out tmp_nonref_rev

python3 - << 'PYEOF'
def gts(fname):
    rows = {}
    for line in open(fname):
        if not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            # hom and missing calls may be written with either separator
            rows[f[2]] = [g if g in ("0|1", "1|0") else ("./." if g in (".", ".|.") else g.replace("|", "/")) for g in f[9:]]
    return rows

nm = {"v1": ["./.", "./.", "./.", "0/1", "0/1", "0/0"],
      "v2": ["./.", "./.", "0/0", "./.", "0/0", "0/0"],
      "v3": ["./.", "./.", "./.", "1/2", "0/0", "./."]}
nonref = {"v1": ["0/1", "0/1", "./.", "0/1", "0/1", "0/0"],
          "v2": ["0|1", "1|0", "0/0", "1/1", "0/0", "0/0"],
          "v3": ["0/2", "1/2", "./.", "1/2", "0/0", "2/2"]}
assert gts("tmp_nm.vcf") == nm, gts("tmp_nm.vcf")
assert gts("tmp_nonref.vcf") == nonref, gts("tmp_nonref.vcf")
assert gts("tmp_nonref_rev.vcf") == nonref, gts("tmp_nonref_rev.vcf")
PYEOF
