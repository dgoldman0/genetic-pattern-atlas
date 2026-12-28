"""Portable bindings for the empirical search. Raw arrays and participant indexes stay outside Git."""
import gzip
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
EVIDENCE = ROOT/'evidence'
sys.path.insert(1,str(ROOT.parent/'multilocus'))
from sources import COLLECTION, PINS, checked, dependencies, digest, read, require, sha, table
from evidence_io import archive, rows
sys.path[:0] = [str(ROOT.parent/d) for d in ('structures','guidance')]

ROLES = ('reference','catalog','discovery','replication')
METHODS = ('observed','template')
CONTROLS = ('technical','local')
REPEATS = 199


def bind():
    for r in read(ROOT/'dependencies.tsv'):
        checked((ROOT.parent/r['file']).read_bytes(),r)
    dependencies()


def dump(path,value):
    path.write_text(json.dumps(value,sort_keys=True,separators=(',',':'))+'\n')


def plan(path):
    pin, = read(ROOT/'selection.tsv')
    x = json.loads(checked(path.read_bytes(),pin))
    require(x['collection']==COLLECTION,'Wrong identity register')
    return x


def ledger(folder,tables):
    folder.mkdir(parents=True,exist_ok=False)
    index = [archive(folder,k+'.tsv.gz',v) for k,v in tables.items()]
    (folder/'archives.tsv').write_bytes(table(index))
    print([(p['file'],p['rows']) for p in index],flush=True)


def restore(folder):
    pins = read(folder/'archives.tsv')
    out = {}
    for pin in pins:
        path = folder/pin['file']
        r = rows(gzip.decompress(checked(path.read_bytes(),pin)))
        require(len(r)==int(pin['rows']),'Lost rows')
        out[pin['file'].split('.')[0]] = r
    return out,pins


def emit(tables,dest):
    if dest:
        dest.mkdir(parents=True,exist_ok=False)
    for name,data in tables.items():
        p = (dest or EVIDENCE)/(name+'.tsv')
        if dest:
            p.write_bytes(table(data))
        else:
            require(p.read_bytes()==table(data),'Changed summary '+name)
