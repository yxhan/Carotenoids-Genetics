#!/bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---
module load picard
cd vcf/gvcf/;
java -jar $PICARDJARPATH/picard.jar GatherVcfs \
I=chr1.vcf.gz \
I=chr2.vcf.gz \
I=chr3.vcf.gz \
I=chr4.vcf.gz \
I=chr5.vcf.gz \
I=chr6.vcf.gz \
I=chr7.vcf.gz \
I=chr8.vcf.gz \
I=chr9.vcf.gz \
I=chr10.vcf.gz \
I=chr11.vcf.gz \
I=chr12.vcf.gz \
I=chr13.vcf.gz \
I=chr14.vcf.gz \
I=chr15.vcf.gz \
I=chr16.vcf.gz \
I=chr17.vcf.gz \
I=chr18.vcf.gz \
I=chr19.vcf.gz \
I=chr20.vcf.gz \
I=chr21.vcf.gz \
I=chr22.vcf.gz \
I=chrX.vcf.gz \
I=chrY.vcf.gz \
I=chrM.vcf.gz \
O=merged.vcf.gz 
