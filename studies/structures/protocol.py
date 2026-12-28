"""Frozen inputs and portable rows for the hidden pattern benchmark."""
import gzip
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
EVIDENCE = ROOT/'evidence'
sys.path[:0] = [str(ROOT.parent/d) for d in ('flanks','carriers')]
from evidence_io import archive, checked, rows, table
from records import digest, require

CAL = ('JPT','TSI','ITU')
TEST = ('CHB','FIN','GIH','LWK')
N = 32
SIZE = 48
WIDTH = 8
TILES = 7
BUDGET = 12
MODES = ('phased','sampled','sparse')
WORLDS = ('positive','negative','balanced','random','opposite')
METHODS = ('joint','pair')
# No carrier assignments, planting coordinates or truth enter the search module.


def read(path):
    return rows(path.read_bytes())


PINS = {r['file']:r for r in read(ROOT/'inputs.tsv')}


def check_source():
    for name, pin in PINS.items():
        if pin['source']=='genetic-pattern-atlas':
            checked((ROOT.parent/name).read_bytes(),pin)


def save(directory, records):
    directory.mkdir(parents=True,exist_ok=False)
    entries = [archive(directory,name+'.tsv.gz',items) for name,items in records.items()]
    (directory/'archives.tsv').write_bytes(table(entries))
    for entry in entries:
        print(entry['file'],entry['rows'],entry['bytes'],flush=True)


def load(directory):
    result = {}
    pins = read(directory/'archives.tsv')
    require([e['file'] for e in pins]==['searches.tsv.gz','candidates.tsv.gz'], 'Archive files')
    for pin in pins:
        name = pin['file']
        data = rows(gzip.decompress(checked((directory/name).read_bytes(),pin)))
        require(len(data)==int(pin['rows']), 'Missing rows')
        result[name.split('.')[0]] = data
    return result,pins


def emit(tables,dest):
    if dest is not None:
        dest.mkdir(parents=True,exist_ok=False)
    for name, data in tables.items():
        path = (dest or EVIDENCE)/(name+'.tsv')
        if dest is None:
            require(table(data)==path.read_bytes(), 'Summary differs: '+name)
        else:
            path.write_bytes(table(data))
