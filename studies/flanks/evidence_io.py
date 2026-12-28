"""Byte-stable compact records and anonymous trial archives."""
import csv
import gzip
import hashlib
import io
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def sha(data):
    return hashlib.sha256(data).hexdigest()


def checked(data, pin):
    if len(data) != int(pin['bytes']) or sha(data) != pin['sha256']:
        raise ValueError('Changed input: ' + pin.get('file', 'plan'))
    return data


def rows(data):
    return list(csv.DictReader(io.StringIO(data.decode()), delimiter='\t'))


def pins():
    return {r['file']: r for r in rows((ROOT / 'inputs.tsv').read_bytes())}


def table(records):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator='\n', delimiter='\t')
    writer.writeheader()
    writer.writerows(records)
    return stream.getvalue().encode()


def archive(folder, name, records):
    data = table(records)
    with (folder / name).open('xb') as f:
        with gzip.GzipFile(filename='', mode='wb', fileobj=f, mtime=0) as z:
            z.write(data)
    raw = (folder / name).read_bytes()
    return dict(file=name, bytes=len(raw), sha256=sha(raw), rows=len(records))
