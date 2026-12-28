"""Byte-stable records shared by nomination, scoring, summarization and offline audits."""
import csv
import hashlib
import io
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for part in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def checked(data, expected, name):
    require(hashlib.sha256(data).hexdigest() == expected, f"Incorrect digest for {name}")
    return data


def rows(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))


def table(records):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return stream.getvalue().encode("utf-8")


def file_info(path):
    return dict(file=path.name, bytes=path.stat().st_size, sha256=digest(path))


def load_pins():
    return {r["file"]: r for r in rows((ROOT / "inputs.tsv").read_bytes())}
