#!/usr/bin/env python3
"""For each Tahoe pseudobulk-DE shard, list (cell line, drug, concentration) combos by reading only 3 columns via HTTP range requests."""
import io, json, urllib.request, concurrent.futures as cf
import pyarrow.parquet as pq
base="https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/pseudobulk_differential_expression/train-%05d-of-01026.parquet"
class HFFile(io.RawIOBase):
    def __init__(s,url):
        s.url=url; s.pos=0
        h=urllib.request.urlopen(urllib.request.Request(url,method="HEAD"),timeout=60); s.size=int(h.headers.get("content-length"))
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.pos
    def seek(s,off,whence=0):
        s.pos = off if whence==0 else (s.pos+off if whence==1 else s.size+off); return s.pos
    def read(s,n=-1):
        if n is None or n<0: n=s.size-s.pos
        if n==0: return b''
        end=min(s.pos+n,s.size)-1
        for _ in range(4):
            try:
                r=urllib.request.urlopen(urllib.request.Request(s.url,headers={"Range":f"bytes={s.pos}-{end}"}),timeout=120)
                b=r.read(); s.pos+=len(b); return b
            except Exception: pass
        raise IOError('range failed')
    def readinto(s,b):
        d=s.read(len(b)); b[:len(d)]=d; return len(d)
def probe(i):
    for _ in range(3):
        try:
            pf=pq.ParquetFile(io.BufferedReader(HFFile(base%i),buffer_size=1<<22))
            t=pf.read(columns=['Cell_Name_Vevo','drug','concentration']).to_pandas()
            u=t.drop_duplicates()
            return i, sorted(map(list, u.values.tolist()))
        except Exception as e:
            err=str(e)
    return i, [['ERR',err[:100],0]]
if __name__=='__main__':
    out={}
    with cf.ThreadPoolExecutor(8) as ex:
        for i,u in ex.map(probe, range(1026)):
            out[i]=u
    json.dump(out, open('inputs/tahoe_de/shard_drug_index.json','w'))
    errs=[i for i,u in out.items() if u and u[0][0]=='ERR']
    print('done, errors:', errs)
