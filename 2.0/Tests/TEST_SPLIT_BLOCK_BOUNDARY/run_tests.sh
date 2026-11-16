#!/bin/bash

# --make-pgen multiallelics=- where the records from one split straddle a
# write-block boundary (kPglVblockSize = 65536 records).  When the split
# resumed in the next block, split_stop in MakePgenRobust() assumed
# write_aidx == 1 and stopped early, leaving records unwritten: depending on
# position this gave a segfault or silently wrong genotypes in the last split
# record.  A 4-allelic site is placed so its three output records straddle the
# boundary at each offset, with and without variants after it.

set -exo pipefail

for pre in 65533 65534 65535; do
  for trail in 0 3; do
    awk -v pre=${pre} -v trail=${trail} 'BEGIN {
      OFS = "\t"
      print "##fileformat=VCFv4.2"
      print "##contig=<ID=1,length=10000000>"
      print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
      print "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1", "S2", "S3"
      pos = 1
      for (i = 0; i < pre; i++) {
        pos += 10
        print "1", pos, "b" i, "A", "G", ".", "PASS", ".", "GT", "0/1", "0/0", "1/1"
      }
      pos += 10
      print "1", pos, "m", "A", "C,G,T", ".", "PASS", ".", "GT", "0/1", "2/3", "1|3"
      for (i = 0; i < trail; i++) {
        pos += 10
        print "1", pos, "t" i, "A", "G", ".", "PASS", ".", "GT", "0/1", "0/0", "1/1"
      }
    }' > tmp_split.vcf
    $1/plink2 $2 $3 --vcf tmp_split.vcf --make-pgen multiallelics=- --out tmp_split
    $1/plink2 $2 $3 --pfile tmp_split --export vcf --out tmp_split_out
    # every input record is written, and the split records of 'm' carry the
    # right genotypes (S2's 2/3 is a het for both G and T; S3 keeps phase)
    [[ $(grep -vc '^#' tmp_split_out.vcf) -eq $((pre + 3 + trail)) ]]
    # (split records lose the input ID, so select them by position)
    grep -v '^#' tmp_split_out.vcf | awk -F'\t' -v mpos=$((pre * 10 + 11)) '$2 == mpos {
      gsub(/\|/, "/", $10); gsub(/\|/, "/", $11)
      print $5, $10, $11, $12
    }' > tmp_split_m.txt
    printf 'C 0/1 0/0 1|0\nG 0/0 0/1 0|0\nT 0/0 0/1 0|1\n' | diff - tmp_split_m.txt
  done
done
