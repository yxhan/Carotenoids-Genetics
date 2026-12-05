#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---
set -euo
# run ApplyVQSR on SNP then INDEL
module load GATK/4.2.1.0
cd vcf/gvcf/;
gatk --java-options "-Djava.io.tmpdir=$WORKDIR/tmp -Xms2G -Xmx2G -XX:ParallelGCThreads=2" ApplyVQSR \
  -V merged.vcf.gz \
  --recal-file merged_SNP1.recal \
  -mode SNP \
  --tranches-file output_SNP1.tranches \
  --truth-sensitivity-filter-level 99.9 \
  --create-output-variant-index true \
  -O SNP.recalibrated_99.9.vcf.gz

gatk --java-options "-Djava.io.tmpdir=$WORKDIR/tmp -Xms2G -Xmx2G -XX:ParallelGCThreads=2" ApplyVQSR \
  -V SNP.recalibrated_99.9.vcf.gz \
  -mode INDEL \
  --recal-file merged_indel1.recal \
  --tranches-file output_indel1.tranches \
  --truth-sensitivity-filter-level 99.9 \
  --create-output-variant-index true \
  -O indel.SNP.recalibrated_99.9.vcf.gz
