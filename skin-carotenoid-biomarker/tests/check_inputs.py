#!/usr/bin/env python3
"""Validate input files against docs/DATA.md (structure only; never prints data values).

usage: check_inputs.py <data_dir> [--strict]
  <data_dir> is PROJECT_DIR / CAROT_WORKDIR (files are looked up in <data_dir>/supporting_files and a few sibling folders)
Exit status 1 if a file that exists has missing columns (or, with --strict, if any listed file is missing).
"""
import csv, os, sys

SPEC = [
    # (relative candidates, kind, required columns, sheet)
    (['supporting_files/Aim1datafile 10_1_2021_nem.csv', 'Aim1datafile 10_1_2021_nem.csv'], 'csv',
     ['participant_id', 'race_ethn', 'sex_screening', 'age', 'site', 'bmi', 'skincarotenoid', 'serumcarotenoid_mcg.dL',
      'Serumalpha_Carotene_mcg.dL', 'SerumTotal_beta_Carotene_mcg.dL', 'SerumTotal_Lycopene_mcg.dL',
      'Serumcryptoxanthin_mcg.dL', 'Serumlutein_zeaxanthin_mcg.dL', 'foodcarotenoid'], None),
    (['supporting_files/parameters_from_Aim1datafile.txt', 'parameters_from_Aim1datafile.txt'], 'ws', ['IID', 'FID'], None),
    (['supporting_files/phenotype_from_Aim1datafile_skincarotenoid.txt'], 'ws', ['FID', 'IID', 'skincarotenoid'], None),
    (['PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_MDS.mds', 'CarotenoidsGWAS_SNPClean_SampleClean_MDS.mds'], 'ws',
     ['FID', 'IID', 'SOL', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6'], None),
    (['PLINK_output_aim2/CarotenoidsGWAS_A2_SNPClean_SampleClean_MDS.mds'], 'ws',
     ['FID', 'IID', 'SOL', 'C1', 'C2', 'C3'], None),
    (['supporting_files/VeggieMeterAim2_Data-10.10.2022.xlsx'], 'xlsx',
     ['record_id', 'redcap_event_name', 'screener2_pptid', 'screener2_site', 'track_tx_group', 'screener2_sex',
      'screener2_age', 'screener2_race', 'Total_Cholesterol'], 'VeggieMeterAim2-GeneticsOfCarot'),
    (['supporting_files/foodcarotenoids_aim2.xlsx'], 'xlsx', ['participantid', 'food_carotenoid'], None),
    (['supporting_files/Aim 1 Participants in Aim 2.xlsx'], 'xlsx', ['Participant ID'], 'Aim 1 Participants in Aim 2'),
]


def header(path, kind, sheet):
    if kind == 'csv':
        with open(path, newline='', encoding='utf-8-sig') as f:
            return next(csv.reader(f))
    if kind == 'ws':
        with open(path) as f:
            return f.readline().split()
    if kind == 'xlsx':
        try:
            import openpyxl
        except ImportError:
            return None
        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb[sheet] if sheet else wb[wb.sheetnames[0]]
        return [str(c) if c is not None else '' for c in next(ws.iter_rows(values_only=True))]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    strict = '--strict' in sys.argv
    if not args:
        print(__doc__)
        return 2
    root = args[0]
    bad = missing = 0
    for cands, kind, cols, sheet in SPEC:
        found = next((os.path.join(root, c) for c in cands if os.path.exists(os.path.join(root, c))), None)
        name = cands[0]
        if not found:
            print('MISSING  %s' % name)
            missing += 1
            continue
        h = header(found, kind, sheet)
        if h is None:
            print('SKIPPED  %s (install openpyxl to check .xlsx)' % name)
            continue
        lack = [c for c in cols if c not in h]
        if lack:
            print('FAIL     %s  missing columns: %s' % (name, ', '.join(lack)))
            bad += 1
        else:
            print('OK       %s' % name)
    print('\n%d failed, %d missing' % (bad, missing))
    return 1 if bad or (strict and missing) else 0


if __name__ == '__main__':
    sys.exit(main())
