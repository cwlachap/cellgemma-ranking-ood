"""Fetch Level 3 (and Level 5) BICR6 ASG002 columns from LINCS2020 GCTX on S3 via HTTP range reads."""
import sys, time, h5py, fsspec, numpy as np, pandas as pd
B='https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/'
which, out = sys.argv[1], sys.argv[2]
inst = pd.read_csv('instinfo_bicr6.tsv', sep='\t', dtype=str)
want = set(inst[inst.det_plate=='ASG002_BICR6_24H_X1_B35'].sample_id)
if which.startswith('level5'):
    s = pd.read_csv('../oral_line_search/raw/lincs2020_bicr6_trtcp_siginfo.tsv', sep='\t', dtype=str)
    want = set(s[s.det_plates=='ASG002_BICR6_24H_X1_B35'].sig_id)
fs = fsspec.filesystem('http', block_size=8*2**20)
t=time.time()
with fs.open(B+which, 'rb', cache_type='blockcache') as f, h5py.File(f, 'r') as h:
    M = h['0/DATA/0/matrix']; print('shape', M.shape, 'chunks', M.chunks, M.dtype, flush=True)
    cid = h['0/META/COL/id'][:].astype(str); rid = h['0/META/ROW/id'][:].astype(str)
    print('ids read', time.time()-t, flush=True)
    idx = np.sort(np.where(np.isin(cid, list(want)))[0]); print('n found', len(idx), 'of', len(want), 'span', idx.min(), idx.max(), flush=True)
    # read contiguous runs
    rows=[]
    runs=np.split(idx, np.where(np.diff(idx)!=1)[0]+1)
    for r in runs: rows.append(M[r[0]:r[-1]+1, :])
    X=np.vstack(rows)
print('read', time.time()-t)
np.savez_compressed(out, X=X.astype(np.float32), cid=cid[idx], rid=rid)
