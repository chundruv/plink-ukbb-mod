#!/bin/bash

# --vcf-allow-no-vars: when no variants are imported (empty VCF, or all
# excluded by an import filter such as --chr), or none remain after the main
# filters (--var-filter, --geno), print a warning and exit with code 0 without
# writing output.  Without the flag these remain errors, and with it normal
# input is converted as usual.

set -exo pipefail

hdr='##fileformat=VCFv4.2
##contig=<ID=1,length=1000>
##FILTER=<ID=Low,Description="low">
##FORMAT=<ID=GT,Number=1,Type=String,Description="g">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	a	b'
printf '%s\n' "${hdr}" > tmp_empty.vcf
printf '%s\n1\t10\tv1\tA\tG\t.\tLow\t.\tGT\t0/1\t0/0\n' "${hdr}" > tmp_lowfilter.vcf
printf '%s\n1\t10\tv1\tA\tG\t.\tPASS\t.\tGT\t0/1\t./.\n' "${hdr}" > tmp_pass.vcf

check_case() {
  name=$1
  shift
  # without the flag: error (exit code > 0 but not a crash)
  set +e
  $PLINK2 "$@" --make-pgen --out tmp_${name}_err > /dev/null 2>&1
  rc=$?
  set -e
  [[ $rc -ne 0 && $rc -lt 128 ]]
  # with the flag: warning, exit code 0, no output files
  $PLINK2 "$@" --vcf-allow-no-vars --make-pgen --out tmp_${name}_ok
  grep -q 'No output generated' tmp_${name}_ok.log
  [[ $(ls tmp_${name}_ok* | grep -vc '\.log$') -eq 0 ]]
}

PLINK2="$1/plink2 $2 $3"
check_case empty --vcf tmp_empty.vcf
check_case chr --vcf tmp_pass.vcf --chr 2
check_case varfilter --vcf tmp_lowfilter.vcf --var-filter
check_case geno --vcf tmp_pass.vcf --geno 0.1

# normal input is unaffected
$PLINK2 --vcf tmp_pass.vcf --var-filter --vcf-allow-no-vars --make-pgen --out tmp_normal
[[ -s tmp_normal.pgen && -s tmp_normal.pvar && -s tmp_normal.psam ]]

# --bcf is rejected
set +e
$PLINK2 --bcf tmp_none.bcf --vcf-allow-no-vars --make-pgen --out tmp_bcf > /dev/null 2>&1
rc=$?
set -e
[[ $rc -ne 0 && $rc -lt 128 ]]
