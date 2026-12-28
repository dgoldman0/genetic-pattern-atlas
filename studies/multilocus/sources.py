"""Portable bindings for the multi-locus experiment."""
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
for package in ('carriers', 'copies', 'flanks'):
    sys.path.insert(0, str(ROOT.parent/package))
from study_io import checked, digest, read, require, table
from evidence_io import sha

PINS = {r['file']: r for r in read(ROOT/'inputs.tsv')}
COLLECTION = next(r['sha256'] for r in PINS.values() if r['source'] == 'genetic-networks')
EVIDENCE = ROOT/'evidence'
TRAIN = ('JPT', 'TSI', 'ITU')
TEST = ('CHB', 'FIN', 'GIH', 'LWK')
N_TRAIN, N_TEST = 96, 128
N_OUT = 20


def dependencies():
    for name, pin in PINS.items():
        if pin['source'] == 'genetic-pattern-atlas':
            checked((ROOT.parent/name).read_bytes(), pin)


def plan_bytes(plan):
    return (json.dumps(plan, sort_keys=True, separators=(',', ':'))+'\n').encode()


def read_plan(path):
    pin, = read(EVIDENCE/'selection.tsv')
    plan = json.loads(checked(path.read_bytes(), pin))
    require(plan['collection'] == COLLECTION, 'Wrong release')
    return plan


def write_tables(tables, folder=None):
    if folder is not None:
        folder.mkdir(parents=True, exist_ok=False)
    for name, records in tables.items():
        path = (folder or EVIDENCE) / (name+'.tsv')
        if folder is None:
            require(path.read_bytes() == table(records), name+' differs')
        else:
            path.write_bytes(table(records))
