# Mean and CV of annual seed production (1980-2022) for each site x parameter set x formulation of the
# Morris sensitivity analysis (configs/paper/sensitivity_*.json, runRoot sa_v3).
# Writes data/sensitivity_metrics_v3.csv, the input of Figure_3_SA_v2.R. Run from the analysis folder.
import os, csv, statistics as st, sys
d = sys.argv[1] if len(sys.argv) > 1 else os.path.join('..', 'runner', 'bin', 'Release', 'net8.0', 'sa_v3', 'full', 'outputsSensitivitySynth')
os.makedirs('data', exist_ok=True)
outp = os.path.join('data', 'sensitivity_metrics_v3.csv')
files = sorted(f for f in os.listdir(d) if f.endswith('.csv'))
with open(outp, 'w', newline='') as out:
    w = csv.writer(out)
    w.writerow(['file', 'pixel', 'parset', 'modelVersion', 'meanSeed', 'cvSeed', 'nYears'])
    for f in files:
        ys = []; pix = mv = ps = None
        with open(os.path.join(d, f)) as h:
            r = csv.reader(h); next(r)
            for row in r:
                pix, yr, ps, mv = row[0], int(row[1]), row[4], row[5]
                if 1980 <= yr <= 2022: ys.append(float(row[6]))
        m = sum(ys) / len(ys) if ys else float('nan')
        cv = (st.stdev(ys) / m) if (len(ys) > 1 and m > 0) else ''
        w.writerow([f, pix, ps, mv, m, cv, len(ys)])
print(len(files), 'files ->', outp)
