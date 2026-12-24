#!/usr/bin/env python3
"""Drift-gas steps of chambers A and C (arms 2, 3) for the digitiser, as ~/condor/mx17_digi_steps/extract_steps.py, but in blocks of events and with times counted from the 12B decay.
    extract_steps_b12.py <in.root> <out.parquet> [events per block]"""
import os, sys
import numpy as np, pandas as pd, uproot, pyarrow as pa, pyarrow.parquet as pq
from same_arm_pairs import hit_blocks
BR = ['eventID', 'trackID', 'armID', 'detType', 'u', 'v', 'w', 'edep', 'ke', 'time']
inp, out = sys.argv[1:3]; B = int(sys.argv[3]) if len(sys.argv) > 3 else 100000; f = uproot.open(inp); n = int(f['EventTree']['eventID'].array(library='np').max()) + 1; W = None; ns = ng = 0
for a in range(0, n, B):
    for t in hit_blocks(f['HitTree'], BR, (a, min(a + B, n)), True):
        m = (t['detType'].astype(str) == 'DriftGas') & (t['time'] < 1e8) & np.isin(t['armID'], [2, 3]) & (t['edep'] > 0); d = pd.DataFrame({k: t[k][m] for k in BR if k != 'detType'})
        d = d[d.groupby(['eventID', 'armID']).edep.transform('size') >= 5].copy(); d['file'] = os.path.basename(inp).replace('_t0.root', '')
        for c in ('u', 'v', 'w', 'edep', 'ke', 'time'): d[c] = d[c].astype(np.float32)
        if not len(d): continue
        T = pa.Table.from_pandas(d, preserve_index=False); W = W or pq.ParquetWriter(out, T.schema); W.write_table(T)   # block by block: 1 GB per file does not fit in memory twice
        ns += len(d); ng += d.groupby(['eventID', 'armID']).ngroups
W.close(); print(inp, ns, 'steps', ng, '(event, arm)')
