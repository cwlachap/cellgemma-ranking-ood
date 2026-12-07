import sys, json
sys.path.insert(0,'src')
from index_de_drugs import probe
import concurrent.futures as cf
shards=[int(x) for x in sys.argv[2:]]
out={}
with cf.ThreadPoolExecutor(6) as ex:
    for i,u in ex.map(probe, shards):
        out[i]=u
json.dump(out, open(sys.argv[1],'w'))
print('done', len(out))
