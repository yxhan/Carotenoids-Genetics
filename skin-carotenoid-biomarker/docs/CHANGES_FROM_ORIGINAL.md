# Changes relative to the original development scripts

The code in this repository was reorganised from ~5 years of development scripts. Analysis logic was
**not** modified. Only the mechanical changes below were applied (file names of the originals are in
`script_provenance.tsv`).

## Mechanical sanitisation (all scripts where applicable)

- removed ssh/scp line (personal login / host) (4 files)
- commented sinteractive (7 files)
- replaced site-specific absolute paths with configurable variables (PROJECT_DIR, TOOLS_DIR, REF_DIR, ...) (23 files)
- added config bootstrap (16 files)
- commented shell commands pasted as R lines (would not parse) (2 files)
- added R portability preamble (17 files)
- setwd(local project dir) -> setwd(CAROT_WORKDIR) (9 files)
- SBATCH log path -> logs/ (2 files)

## Small fixes that cannot change numerical results

- `plotMetadata_split_skin_v2_combined_cohort_host_factors.R`: FIX: defined missing variable fig2_dir (script previously errored at final saveRDS)
- `plotMetadata.R`: EXTRACT: kept header (lines 1-46) + horizontal raincloud block (lines 1177-1390); added library() calls
- `heritabilityAnalysis_mds_skin_discordance`: FIX: removed comment line inside a backslash continuation (it truncated the gcta command, dropping --out)

## Removed for privacy/security

Personal login names and hosts in `ssh`/`scp` lines, institutional e-mail addresses and e-mail-security redirect URLs, one-time imputation-server download links and archive passwords were removed or replaced by placeholders.
