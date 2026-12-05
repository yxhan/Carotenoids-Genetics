#!/usr/bin/env python3
"""Write SYNTHETIC input files with the structure described in docs/DATA.md.
All values are random numbers; they carry no information about the study participants.
Intended for format checking (tests/check_inputs.py) and for smoke-testing file readers, NOT for reproducing results.
usage: make_synthetic_inputs.py <out_dir>
"""
import csv, os, random, sys

random.seed(1)
out = sys.argv[1] if len(sys.argv) > 1 else 'tests/synthetic'
sup = os.path.join(out, 'supporting_files')
os.makedirs(sup, exist_ok=True)
os.makedirs(os.path.join(out, 'PLINK_output_v4'), exist_ok=True)
os.makedirs(os.path.join(out, 'PLINK_output_aim2'), exist_ok=True)

N = 60
ids = [1001 + i for i in range(N)]
cols = ['participant_id', 'race_ethn', 'sex_screening', 'age', 'site', 'bmi', 'bodyfat', 'Total_Cholesterol',
        'dc_hemo_index', 'dc_mela_index', 'skincarotenoid', 'serumcarotenoid_mcg.dL', 'Serumalpha_Carotene_mcg.dL',
        'SerumTotal_beta_Carotene_mcg.dL', 'SerumTotal_Lycopene_mcg.dL', 'Serumcryptoxanthin_mcg.dL',
        'Serumlutein_zeaxanthin_mcg.dL', 'foodcarotenoid', 'food_bcar_wo_mcg.d', 'food_acar_wo_mcg.d',
        'food_bcryp_wo_mcg.d', 'food_lyco_wo_mcg.d', 'food_lut_wo_mcg.d']
rows = []
for pid in ids:
    sp = [round(random.uniform(1, 40), 2) for _ in range(5)]  # alpha, beta, lyc, crypt, lutein
    rows.append([pid, random.choice([1, 2, 3, 4]), random.choice([1, 2]), random.randint(18, 65), random.choice([1, 2]),
                 round(random.uniform(18, 40), 1), round(random.uniform(10, 45), 1), round(random.uniform(120, 260)),
                 round(random.uniform(10, 40), 1), round(random.uniform(20, 70), 1), random.randint(200, 700),
                 round(sum(sp), 2), sp[0], sp[1], sp[2], sp[3], sp[4], random.randint(2000, 20000),
                 random.randint(500, 9000), random.randint(100, 2000), random.randint(50, 800),
                 random.randint(500, 9000), random.randint(500, 9000)])
with open(os.path.join(sup, 'Aim1datafile 10_1_2021_nem.csv'), 'w', newline='') as f:
    wr = csv.writer(f)
    wr.writerow(cols)
    wr.writerows(rows)

with open(os.path.join(sup, 'parameters_from_Aim1datafile.txt'), 'w') as f:
    f.write('IID\tFID\n')
    for pid in ids:
        f.write('PA%d\tFAM%d\n' % (pid, pid))
with open(os.path.join(sup, 'phenotype_from_Aim1datafile_skincarotenoid.txt'), 'w') as f:
    f.write('FID\tIID\tskincarotenoid\n')
    for r in rows:
        f.write('FAM%d\tPA%d\t%d\n' % (r[0], r[0], r[10]))
for d, name in (('PLINK_output_v4', 'CarotenoidsGWAS_SNPClean_SampleClean_MDS.mds'),
                ('PLINK_output_aim2', 'CarotenoidsGWAS_A2_SNPClean_SampleClean_MDS.mds')):
    with open(os.path.join(out, d, name), 'w') as f:
        f.write('FID IID SOL C1 C2 C3 C4 C5 C6\n')
        for pid in ids:
            f.write('FAM%d PA%d 0 %s\n' % (pid, pid, ' '.join('%.5f' % random.uniform(-0.05, 0.05) for _ in range(6))))

try:
    import openpyxl
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = 'VeggieMeterAim2-GeneticsOfCarot'
    ws.append(['record_id', 'redcap_event_name', 'screener2_pptid', 'screener2_site', 'track_tx_group', 'screener2_sex',
               'screener2_age', 'screener2_race', 'Total_Cholesterol'])
    for i, pid in enumerate(ids[:20]):
        for ev in ('baseline_study_vis_arm_1', 'week_3_study_visit_arm_1', 'week_6_study_visit_arm_1'):
            ws.append([i + 1, ev, 2000 + i, 1 + i % 3, 1 + i % 3, 1 + i % 2, 20 + i, 1 + i % 4, 150 + i])
    wb.save(os.path.join(sup, 'VeggieMeterAim2_Data-10.10.2022.xlsx'))
    wb = openpyxl.Workbook(); ws = wb.active
    ws.append(['participantid', 'food_carotenoid'])
    for i in range(20):
        ws.append([2000 + i, 3000 + i])
    wb.save(os.path.join(sup, 'foodcarotenoids_aim2.xlsx'))
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = 'Aim 1 Participants in Aim 2'
    ws.append(['Participant ID'])
    for i in range(5):
        ws.append([1001 + i])
    wb.save(os.path.join(sup, 'Aim 1 Participants in Aim 2.xlsx'))
except ImportError:
    print('openpyxl not installed: .xlsx synthetic files skipped')
print('wrote synthetic files to', out)
