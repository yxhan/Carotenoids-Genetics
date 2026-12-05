#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---
# locuszoom 

# check if a SNP is genotyped or imputed

cd ${PROJECT_DIR}/GenomeStudio_output/PLINK_280423_0413

awk '$1 == 9 && $4 == 134458148' NMGTH3A2.map
awk '$1 == 9 && $4 == 134634983' NMGTH3A2.map
awk '$1 == 10 && $4 == 97144833' NMGTH3A2.map
awk '$1 == 1 && $4 == 161930954' NMGTH3A2.map
awk '$1 == 15 && $4 == 59371854' NMGTH3A2.map
awk '$1 == 3 && $4 == 118426398' NMGTH3A2.map
awk '$1 == 3 && $4 == 118438487' NMGTH3A2.map
awk '$1 == 3 && $4 == 118446886' NMGTH3A2.map
awk '$1 == 3 && $4 == 118481672' NMGTH3A2.map
awk '$1 == 3 && $4 == 118484199' NMGTH3A2.map
awk '$1 == 3 && $4 == 118488236' NMGTH3A2.map
awk '$1 == 3 && $4 == 118492749' NMGTH3A2.map
awk '$1 == 3 && $4 == 118494728' NMGTH3A2.map
awk '$1 == 3 && $4 == 118494740' NMGTH3A2.map
awk '$1 == 3 && $4 == 118498256' NMGTH3A2.map
awk '$1 == 3 && $4 == 118521532' NMGTH3A2.map
awk '$1 == 3 && $4 == 118526461' NMGTH3A2.map
awk '$1 == 5 && $4 == 125890269' NMGTH3A2.map
awk '$1 == 7 && $4 == 25169875' NMGTH3A2.map
awk '$1 == 7 && $4 == 25173660' NMGTH3A2.map
awk '$1 == 19 && $4 == 893080' NMGTH3A2.map
awk '$1 == 19 && $4 == 893793' NMGTH3A2.map
awk '$1 == 19 && $4 == 893910' NMGTH3A2.map
awk '$1 == 19 && $4 == 894169' NMGTH3A2.map
awk '$1 == 19 && $4 == 894790' NMGTH3A2.map
awk '$1 == 1 && $4 == 147189344' NMGTH3A2.map
awk '$1 == 4 && $4 == 186603166' NMGTH3A2.map
awk '$1 == 4 && $4 == 186606135' NMGTH3A2.map
awk '$1 == 4 && $4 == 186612368' NMGTH3A2.map
awk '$1 == 16 && $4 == 51196068' NMGTH3A2.map
awk '$1 == 9 && $4 == 134458148' NMGTH3A2.map
awk '$1 == 9 && $4 == 134634983' NMGTH3A2.map
awk '$1 == 8 && $4 == 12543390' NMGTH3A2.map
awk '$1 == 11 && $4 == 35717039' NMGTH3A2.map
awk '$1 == 11 && $4 == 35718781' NMGTH3A2.map
awk '$1 == 11 && $4 == 35718782' NMGTH3A2.map
awk '$1 == 11 && $4 == 35733419' NMGTH3A2.map
awk '$1 == 11 && $4 == 35775813' NMGTH3A2.map
awk '$1 == 4 && $4 == 57424736' NMGTH3A2.map
awk '$1 == 4 && $4 == 166067248' NMGTH3A2.map
awk '$1 == 6 && $4 == 81671405' NMGTH3A2.map
awk '$1 == 15 && $4 == 23780157' NMGTH3A2.map
