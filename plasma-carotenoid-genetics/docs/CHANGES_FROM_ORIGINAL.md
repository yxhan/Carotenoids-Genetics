# Changes relative to the original development scripts

The code in this repository was reorganised from ~5 years of development scripts. Analysis logic was
**not** modified. Only the mechanical changes below were applied (file names of the originals are in
`script_provenance.tsv`).

## Mechanical sanitisation (all scripts where applicable)

- commented sinteractive (20 files)
- removed ssh/scp line (personal login / host) (18 files)
- replaced site-specific absolute paths with configurable variables (PROJECT_DIR, TOOLS_DIR, REF_DIR, ...) (43 files)
- added config bootstrap (33 files)
- setwd(local project dir) -> setwd(CAROT_WORKDIR) (11 files)
- added R portability preamble (20 files)
- stripped whitespace after line-continuation backslash (1 files)
- removed Outlook safelinks URL (contains personal email/tokens) (2 files)
- replaced tokenized imputation-server download URL with placeholder (2 files)
- removed plaintext password line (1 files)
- removed imputation-server job URL (1 files)
- replaced plaintext password line (1 files)
- commented SERVER=TOPMed (paper uses MIS) (2 files)
- replaced residual username in comments/listings with 'user' (1 files)
- quoted local project path -> file.path(CAROT_WORKDIR, ...) (2 files)
- commented shell commands pasted as R lines (would not parse) (1 files)

## Small fixes that cannot change numerical results

- `13_plot_association_gemma_MIS_v3.R`: FIX: stray ")" closed pheno vector early (parse error); vector now includes cryptoxanthin and skincarotenoid as evidently intended
- `select_var_from_imputed.R`, `select_var_from_imputed_aim2.R`: FIX: commented the continuation lines of an already-commented "#pheno = c(" (parse error)
- `getCoverage.sh`: FIX: commented an interactive R console chunk pasted into the shell script (it made the file unparsable by bash)

## Removed for privacy/security

Personal login names and hosts in `ssh`/`scp` lines, institutional e-mail addresses and e-mail-security redirect URLs, one-time imputation-server download links and archive passwords were removed or replaced by placeholders.
