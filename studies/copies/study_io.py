"""Shared tables and source validation for the two-copy searches."""
import gzip
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'carriers'))
sys.path.insert(0, str(ROOT.parent / 'flanks'))

from evidence_io import archive, checked, rows, table
from records import digest, load_pins, require


def read(path):
    return rows(path.read_bytes())


def verify_sources():
    folder = ROOT.parent / 'carriers'
    binding = folder / 'evidence/binding.tsv'
    require(digest(binding) == '7efe8e50bf30ce8bb59a1e5ac573aef7e38cd5221e3a9495c67915696838bf61',
            'Carrier binding changed')
    pin, *files = read(binding)
    for r in files:
        checked((folder / r['file']).read_bytes(), r)
    require(digest(ROOT.parent / 'flanks/evidence_io.py') ==
            'a26e7b1d9bc15ac68e0fa5d3a9648552164e9f366834270f710a655d2be40d75',
            'Archive writer changed')
    return pin


def save(folder, name, records):
    folder.mkdir(parents=True, exist_ok=False)
    meta = archive(folder, name, records)
    (folder / 'archives.tsv').write_bytes(table([meta]))
    print(name, meta['rows'], 'rows', meta['bytes'], 'bytes', flush=True)


def load(folder, name):
    pin, = read(folder / 'archives.tsv')
    require(pin['file'] == name, 'Archive name')
    records = rows(gzip.decompress(checked((folder / name).read_bytes(), pin)))
    require(len(records) == int(pin['rows']), 'Archive length')
    return records


def emit(folder, output, evidence, tables):
    tables['archives'] = read(folder / 'archives.tsv')
    if output:
        output.mkdir(parents=True, exist_ok=False)
    for name, records in tables.items():
        path = (output or evidence) / (name + '.tsv')
        if output:
            path.write_bytes(table(records))
        else:
            require(path.read_bytes() == table(records), name + ' changed')
    print('Rebuilt', len(tables)-1, 'tables and verified archive inventory.')


def compact(root):
    verify_sources()
    for line in (root / 'checksums.sha256').read_text().splitlines():
        sha, name = line.split(maxsplit=1)
        require(hashlib.sha256((root / name).read_bytes()).hexdigest() == sha, name)
