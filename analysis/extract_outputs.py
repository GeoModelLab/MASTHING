# Compact extract of the runner outputs (used to update the figures from a copy of the
# results without the 1-2 GB of daily files). Writes analysis/extract/*.csv with the same
# quantities computed by 01_build_data_v2.R. Run from the analysis folder: python extract_outputs.py [runRoot]
import glob, os, re, sys, pandas as pd
RUN = sys.argv[1] if len(sys.argv) > 1 else 'calib_v3'
ROOT = os.path.join('..', 'runner', 'bin', 'Release', 'net8.0', RUN)
OUT = 'extract'; os.makedirs(OUT, exist_ok=True)
open(os.path.join(OUT, 'run_name.txt'), 'w').write(RUN + '\n')   # checked by 01_build_data_v2.R
def rd(f, **k): return pd.read_csv(f, dtype={'treeID': str}, **k)
dirs = {'full': f'{ROOT}/full/outputsCalibrationSynth', 'forecast': f'{ROOT}/full/outputsValidationSynth'}
dirs['forecast_site'] = f'{ROOT}_site/full/outputsValidationSynth'   # site-level parameters (if run)
dirs['forecast_all'] = f'{ROOT}_all/full/outputsValidationSynth'     # country-level parameters (if run)
for d in sorted(glob.glob(f'{ROOT}/cv/*')): dirs[os.path.basename(d)] = f'{d}/outputsCalibrationSynth'
syn = [rd(f).assign(run=run) for run, d in dirs.items() for f in sorted(glob.glob(f'{d}/*.csv'))]
pd.concat(syn).to_csv(f'{OUT}/synth_all.csv', index=False)
ph = []
# step 1 (phenology) is written under the same runRoot
PHENO_ROOT = ROOT
for f in sorted(glob.glob(f'{PHENO_ROOT}/full/outputsCalibration/*_pheno.csv')):
    d = pd.read_csv(f, usecols=['pixel', 'date', 'NDVI_swell', 'reference'])
    d = d[d.reference.notna() & (d.reference >= 0)]
    ph.append(pd.DataFrame({'site': d.pixel.str.strip(), 'date': pd.to_datetime(d.date.str.split(' ').str[0], format='%m/%d/%Y').dt.strftime('%Y-%m-%d'),
                            'ndvi_sim': d.NDVI_swell, 'ndvi_obs': d.reference}))
if ph: pd.concat(ph).to_csv(f'{OUT}/ndvi_pheno.csv', index=False)
PH = pd.concat(ph) if ph else pd.DataFrame(columns=['site', 'date', 'ndvi_sim', 'ndvi_obs'])
ann, ndvi = [], []
for f in sorted(glob.glob(f'{ROOT}/full/outputsCalibration/calib_singleTree_*.csv')):
    d = rd(f, usecols=['pixel', 'date', 'treeID', 'modelVersion', 'NDVI_swell', 'reference', 'budgetLevel',
                       'weatherCues', 'ripeningActual', 'dbhState'])
    dt = pd.to_datetime(d.date.str.split(' ').str[0], format='%m/%d/%Y')
    d['year'], d['doy'] = dt.dt.year, dt.dt.dayofyear
    g = d.groupby(['pixel', 'treeID', 'modelVersion', 'year'])
    a = g.agg(wCue_year=('weatherCues', 'max'), ripening=('ripeningActual', 'max'), dbh_sim=('dbhState', 'max')).reset_index()
    bl = d[d.doy == 363].groupby(['pixel', 'treeID', 'modelVersion', 'year']).budgetLevel.first().rename('budgetLevel_end').reset_index()
    ann.append(a.merge(bl, how='left'))
    # MODIS NDVI is not loaded in the seed runs: take the observation dates and values of the phenology step
    n = pd.DataFrame({'site': d.pixel.str.strip(), 'treeID': d.treeID.str.strip(), 'modelVersion': d.modelVersion,
                      'date': dt.dt.strftime('%Y-%m-%d'), 'ndvi_sim': d.NDVI_swell})
    ndvi.append(n.merge(PH[['site', 'date', 'ndvi_obs']], on=['site', 'date']))
if ann:
    a = pd.concat(ann).rename(columns={'pixel': 'site'}); a['site'] = a.site.str.strip(); a['treeID'] = a.treeID.str.strip()
    a.to_csv(f'{OUT}/daily_annual.csv', index=False); pd.concat(ndvi).to_csv(f'{OUT}/ndvi_tree.csv', index=False)

rows = []
pdirs = {'full': f'{ROOT}/full/calibratedPixels/seeds', 'phenology': f'{ROOT}/full/calibratedPixels/phenology'}
for d in sorted(glob.glob(f'{ROOT}/cv/*')): pdirs[os.path.basename(d)] = f'{d}/calibratedPixels/seeds'
for run, d in pdirs.items():
    for f in sorted(glob.glob(f'{d}/calibParam_*.csv')):
        b = os.path.basename(f)
        m = re.match(r'^calibParam_([^_]+)_(.+)_singleTree_(RB|RB\+WC|RBxWC)\.csv$', b) or re.match(r'^calibParam_([^_]+)_single_(RB|RB\+WC|RBxWC)\.csv$', b)
        site, tree, ver = (m.group(1), m.group(2), m.group(3)) if m.lastindex == 3 else (m.group(1), '', m.group(2))
        p = pd.read_csv(f, skipinitialspace=True); p.columns = ['param', 'value']
        rows.append(p.assign(run=run, site=site, treeID=tree, modelVersion=ver))
if rows: pd.concat(rows)[['run', 'site', 'treeID', 'modelVersion', 'param', 'value']].to_csv(f'{OUT}/params.csv', index=False)
print('extract written:', sorted(os.listdir(OUT)))
