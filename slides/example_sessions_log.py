"""Log of the sessions shown or used as examples in each result slide (slides/opto_results_deck.pptx).
Writes slides/example_sessions_log.csv and an 'Example sessions' sheet in dev/troy_opto_data_log.xlsx.
Add new rows to EXAMPLES when a new result uses named example sessions."""
import pandas as pd, os
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'
AC, FR = 'AC (laser probe)', 'Frontal (recorded probe)'
EXAMPLES = [  # result id, figure, panel, session, probe shown, bipolar sites shown, why chosen
 ('R-2026-12-08-01', 'lfp_power_ac_stim.png', 'Left, 5 Hz', 'troy-opto-2021-09-03b', AC, '5–6 (light site)', 'Example day: blue 5 and 40 Hz, same placement and superficial fibre; AC MUA driven and frontal MUA responsive'),
 ('R-2026-12-08-01', 'lfp_power_ac_stim.png', 'Left, 5 Hz', 'troy-opto-2021-09-03b', FR, '13–14', 'Most modulated frontal channel (largest median |dB| across bands)'),
 ('R-2026-12-08-01', 'lfp_power_ac_stim.png', 'Left, 40 Hz', 'troy-opto-2021-09-03a', AC, '5–6 (light site)', 'As above, 40 Hz'),
 ('R-2026-12-08-01', 'lfp_power_ac_stim.png', 'Left, 40 Hz', 'troy-opto-2021-09-03a', FR, '4–5', 'Most modulated frontal channel'),
 ('R-2026-12-08-02', 'lfp_power_blue_vs_red.png', 'A, F (blue 5 Hz)', 'troy-opto-2021-10-22a', AC + ' / ' + FR, 'AC 2–3; frontal 9–10', 'Example day with blue and red at 5 and 40 Hz, same placement, superficial fibre'),
 ('R-2026-12-08-02', 'lfp_power_blue_vs_red.png', 'A, F (red 5 Hz)', 'troy-opto-2021-10-22e', AC + ' / ' + FR, 'AC 2–3; frontal 9–10', 'Red control, same day, placement and fibre'),
 ('R-2026-12-08-02', 'lfp_power_blue_vs_red.png', 'B, G (blue 40 Hz)', 'troy-opto-2021-10-22b', AC + ' / ' + FR, 'AC 2–3; frontal 9–10', 'As above, 40 Hz (AC channel = its light site)'),
 ('R-2026-12-08-02', 'lfp_power_blue_vs_red.png', 'B, G (red 40 Hz)', 'troy-opto-2021-10-22f', AC + ' / ' + FR, 'AC 2–3; frontal 9–10', 'Red control, 40 Hz'),
 ('R-2026-12-08-04', 'lfp_effect_size_distribution.png', 'B (AC strong)', 'troy-opto-2021-09-03c', AC, '5–6 (best channel)', 'Blue 5 Hz AC penetration at the 90th percentile of stim-frequency power change'),
 ('R-2026-12-08-04', 'lfp_effect_size_distribution.png', 'C (AC weak)', 'troy-opto-2022-02-09d', AC, '5–6 (best channel)', 'Blue 5 Hz AC penetration at the 25th percentile'),
 ('R-2026-12-08-04', 'lfp_effect_size_distribution.png', 'F (frontal strong)', 'troy-opto-2021-07-14a', FR, '5–6 (best channel)', 'Blue 5 Hz frontal penetration at the 90th percentile'),
 ('R-2026-12-08-04', 'lfp_effect_size_distribution.png', 'G (frontal weak)', 'troy-opto-2021-10-22a', FR, '10–11 (best channel)', 'Blue 5 Hz frontal penetration at the 25th percentile'),
 ('R-2026-12-08-06', 'ac_lfp_examples_by_extent.png', 'Col 1', 'troy-opto-2021-10-25a', AC, 'all 15', 'Blue 5 Hz with 15/15 contacts significant (same day/fibre as col 2)'),
 ('R-2026-12-08-06', 'ac_lfp_examples_by_extent.png', 'Col 2', 'troy-opto-2021-10-25b', AC, 'all 15', 'Blue 40 Hz with 15/15 contacts'),
 ('R-2026-12-08-06', 'ac_lfp_examples_by_extent.png', 'Col 3', 'troy-opto-2021-09-24b', AC, 'all 15', 'Blue 5 Hz with 4/15 contacts (the only such 5 Hz session; same day/fibre as col 4)'),
 ('R-2026-12-08-06', 'ac_lfp_examples_by_extent.png', 'Col 4', 'troy-opto-2021-09-24a', AC, 'all 15', 'Blue 40 Hz with 4/15 contacts (one of two; same day as col 3)'),
 ('R-2026-12-08-06', 'ac_lfp_examples_by_extent.png', 'Col 5', 'troy-opto-2021-09-09e', AC, 'all 15', 'The only red 5 Hz session with significant contacts (4/15)'),
 ('R-2026-12-08-06', 'ac_lfp_examples_by_extent.png', 'Col 6', 'troy-opto-2021-07-12c', AC, 'all 15', 'The only red 40 Hz session with significant contacts (3/15)'),
 ('R-2026-12-08-07', 'frontal_mua_examples.png', 'A', 'troy-opto-2022-02-04a', FR + ' (+ AC best site in grey)', 'all 16 sites (MUA)', 'Strongest blue 5 Hz frontal MUA response (same day as B)'),
 ('R-2026-12-08-07', 'frontal_mua_examples.png', 'B', 'troy-opto-2022-02-04b', FR + ' (+ AC best site in grey)', 'all 16 sites (MUA)', 'Strongest blue 40 Hz frontal MUA response'),
 ('R-2026-12-08-07', 'frontal_mua_examples.png', 'C', 'troy-opto-2021-10-18d', FR + ' (+ AC best site in grey)', 'all 16 sites (MUA)', 'Strong frontal response with AC MUA driven (5 Hz)'),
 ('R-2026-12-08-07', 'frontal_mua_examples.png', 'D', 'troy-opto-2021-07-14c', FR + ' (+ AC best site in grey)', 'all 16 sites (MUA)', 'Strong frontal response with AC MUA driven (40 Hz)'),
 ('R-2026-12-08-07', 'frontal_mua_examples.png', 'E (blue)', 'troy-opto-2021-10-25a', FR, 'site 11 (MUA)', 'Same-day blue vs red comparison'),
 ('R-2026-12-08-07', 'frontal_mua_examples.png', 'E (red)', 'troy-opto-2021-10-25e', FR, 'site 11 (MUA)', 'Red control, same day, placement and fibre'),
]
pr = pd.read_csv(RES + '/lfp_blue_minus_red_pairs.csv').drop_duplicates(['date', 'hz', 'red'])
for r in pr.itertuples():
    EXAMPLES.append(('R-2026-12-08-03', 'lfp_psd_blue_minus_red.png', f'Pair {r.date} {r.hz} Hz (red)', r.red, AC + ' / ' + FR, 'median over all', 'Red session of a matched same-day pair' + ('' if r.fibre_match else ' (fibre not matched)')))
    for b in r.blue.split('+'):
        EXAMPLES.append(('R-2026-12-08-03', 'lfp_psd_blue_minus_red.png', f'Pair {r.date} {r.hz} Hz (blue)', b, AC + ' / ' + FR, 'median over all', 'Blue session(s) of the pair (averaged in dB)'))
rp = pd.read_csv(RES + '/mua_responsive_pairs.csv'); rp = rp[(rp.n_ac > 0) & (rp.n_fr > 0)].sort_values('n_pairs', ascending=False)
for r in rp.itertuples():                                       # R-08 to R-10 use these sessions
    EXAMPLES.append(('R-2026-12-08-08/09/10', 'mua_responsive_pairs.png · ccg_ac_frontal.png · lfp_erp_osc_pairs.png', 'one panel per session', r.session,
                     AC + ' / ' + FR, f'AC MUA sites {r.ac_sites}; frontal MUA sites {r.fr_sites}', f'Responsive AC and frontal MUA ({r.n_pairs} site pairs)'))
E = pd.DataFrame(EXAMPLES, columns=['Result ID', 'Figure (results/figures/)', 'Panel', 'Session', 'Probe shown', 'Bipolar sites shown', 'Why chosen'])
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
E['Date'] = E.Session.str[10:20]
E['Light'] = E.Session.map(log.laser_color) + ' ' + E.Session.map(log.laser_freq).str.lstrip('0')
E['Fibre (log)'] = E.Session.map(log.laser_depth)
E['Laser probe (validated)'] = E.Session.map(log.val_laser_probe).astype('Int64')
E['Laser-probe confidence'] = E.Session.map(log.val_laser_confidence)
E['Light site'] = E.Session.map(log.val_light_site)
E['Probe 1 area (MRI)'] = E.Session.map(log.val_probe1_area_mri); E['Probe 2 area (MRI)'] = E.Session.map(log.val_probe2_area_mri)
E['Data folder'] = E.Session.map(log.data_folder); E['File'] = E.Session.map(log.file_n)
E = E[['Result ID', 'Figure (results/figures/)', 'Panel', 'Session', 'Date', 'Light', 'Fibre (log)', 'Laser probe (validated)', 'Laser-probe confidence',
       'Light site', 'Probe shown', 'Bipolar sites shown', 'Probe 1 area (MRI)', 'Probe 2 area (MRI)', 'Data folder', 'File', 'Why chosen']]
E.to_csv(REPO + '/slides/example_sessions_log.csv', index=False)
wb = load_workbook(REPO + '/dev/troy_opto_data_log.xlsx')
if 'Example sessions' in wb.sheetnames: del wb['Example sessions']
ws = wb.create_sheet('Example sessions', 2)
ws.append(list(E.columns))
for row in E.itertuples(index=False): ws.append([None if pd.isna(v) else v for v in row])
for c in ws[1]: c.font = Font(name='Arial', bold=True, color='FFFFFF'); c.fill = PatternFill('solid', fgColor='262626'); c.alignment = Alignment(wrap_text=True, vertical='center')
for row in ws.iter_rows(min_row=2):
    for c in row: c.font = Font(name='Arial', size=10, color='C8371E' if row[5].value and str(row[5].value).startswith('red') else '000000')
for i, w in enumerate([16, 30, 22, 22, 11, 11, 10, 10, 32, 9, 34, 20, 20, 20, 20, 8, 70], 1): ws.column_dimensions[ws.cell(1, i).column_letter].width = w
ws.freeze_panes = 'E2'; ws.auto_filter.ref = ws.dimensions
rd = wb['README']
if not any(c.value and str(c.value).startswith('Example sessions:') for c in rd['A']):
    rd.insert_rows(8); rd['A8'] = 'Example sessions: which sessions (and channels) each result slide shows as examples, and why they were chosen.'
    rd['A8'].font = Font(name='Arial', size=10); rd['A8'].alignment = Alignment(wrap_text=True, vertical='top')
wb.calculation.fullCalcOnLoad = True                      # Summary formulas recompute when opened
wb.save(REPO + '/dev/troy_opto_data_log.xlsx')
print(len(E), 'rows;', E['Result ID'].value_counts().sort_index().to_dict())
