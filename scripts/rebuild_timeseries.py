import os, sys
import pandas as pd
from concurrent.futures import ProcessPoolExecutor

# redraw only the per-SN time series figure from the existing epoch coadds (no reduction, no manifests).
# usage: python rebuild_timeseries.py [SN ...]   (default: every SN with a products dir)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paths
import build_products as bp
from paths import EXPL_MJD, EARLY_SKIP, expl_mjd_of


def one(row):
    name, z = row['name'], float(row['z'])
    sndir = os.path.join(paths.OUT, name)
    if not os.path.isdir(sndir):
        return name, 0
    expl = expl_mjd_of(name, row)
    specs = bp.gather_epochs(sndir, 'native', EARLY_SKIP.get(name, ''))
    epochs = bp.cluster_epochs(specs, sndir, 'native', expl, protect=bp._narrow_line_object(name))
    bp.panels(name, epochs, os.path.join(sndir, f'{name}_timeseries.png'), z)
    return name, len(epochs)


if __name__ == '__main__':
    df = pd.read_csv(paths.CATALOG)
    if len(sys.argv) > 1:
        df = df[df['name'].isin(sys.argv[1:])]
    rows = [dict(r) for _, r in df.iterrows()]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for name, n in pool.map(one, rows):
            print(name, n, flush=True)

