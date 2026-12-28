"""Check Genetic Pattern Atlas records or replay the four published studies in isolation."""
import argparse
import csv
from hashlib import sha256
from importlib.util import find_spec
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import BadZipFile, ZipFile

ROOT = Path(__file__).resolve().parent
STUDIES = ROOT / "studies"
SNAPSHOT = "933d405171fe5ac0945f4e6b500593dd6803f2e1"
BUNDLE = ROOT / "work/archives/atlas-evidence-933d405.zip"
RECONSTRUCTION = "228b0997f18f358e3265c7c03d8132959c92dfbaef2c02ebdb16aa10dc4587a5"
IDENTITY_AUDIT = "9c2a8fa7711caaed9357e6684ca0ed85a81b4eed1da5634fbe1032bb72abb5d5"
EXPANSION = "2bdd31b1642d9ccbdcf5e71f0f6ff4cfa18b2fbf834a4c29e5641a238e6404d9"
CARRIERS = "28f671e9f50831fcb9fc732f6fd04d82d4300dbdebc8033152c6abda4d10855e"
FLANKS = "9846753f6992e9934658186fcc00f385c4c25d7e3b422b2b199e72be78e9fe94"
COPIES = "b6011305e1b959d11ff4d0dbd5d06699676ba6735311322680053f377ff53aef"
EXTENT = "819277172d6ec7a663e0a1b9c188ec0cd3afc5de0656019827667123c487dbff"
MULTILOCUS = "b724d17e81419f672cbcc91ae2770dc6ccde4a99eb64d236f21824d69c7f9cf0"
STRUCTURES = "dd864e8305d247942b7e36b0b755dbcab28c265908d8061463d3e2accaed7162"
GUIDANCE = "ffc14dee510187265991cb7602e1c19a96832b88ef865f60df4a3ef3e43a3f57"
EMPIRICAL = "04ac9838fdb9e76c4009f702af80ae761ab0e66fb3bc57d5c4ab323f5236d9be"
ATLAS = "5c597018053d8f54b92dcf5e540f7dc0f4b690e48b504313218eddd3fa1917e6"
CROSS_SCALE = "dbd3dae494247d85263dfbbc888446378985c8557ed7aa5ed6d3e9c5ab3b18e8"
# The calibration binds the pilot manifest itself. Never reseal a historical run
# when changing a reader guide or moving the trial records out of the checkout.
MANIFESTS = {
    "benchmark": "7eb0c77e57e035fb2c839cb4913b40054c381928d11ccc9e9d8b136784ec3fc3",
    "sparse_anchors": "3bd91cb7c83cf9047035f072eb29c8bcbfbfce17e462581952960171430bb2be",
    "calibration": "12aa1c27d4b9dbd1858f5685a3f3560049db37227a462d000744c8db8ff7c9fd",
    "tracking": "fdd118a00effc49247ae7b9fcbb4f367548a6352f63bcf8fb2302d6e67bab71f",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check(data, expected, name):
    require(sha256(data).hexdigest() == expected, f"SHA-256 mismatch for {name}")


def inventory():
    """Split the sealed inventory into current files and archived records."""
    local, archived = {}, {}
    for study, digest in MANIFESTS.items():
        manifest = f"{study}/checksums.sha256"
        data = (STUDIES / manifest).read_bytes()
        check(data, digest, manifest)
        local[manifest] = digest
        for line in data.decode().splitlines():
            expected, path = line.split(maxsplit=1)
            name = (Path(study) / path).as_posix()
            require(name not in local and name not in archived, f"Duplicate record {name}")
            if path.endswith(".tsv.gz") or Path(path).name == "REPRODUCE.md":
                archived[name] = expected
            else:
                local[name] = expected
    return local, archived


def rows(name):
    with (STUDIES / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compact(local, archived):
    for name, digest in local.items():
        check((STUDIES / name).read_bytes(), digest, name)
    # Check all split indexes independently against the original manifests.
    for path in ("calibration/evidence/fit_full", "calibration/evidence/test",
                 "tracking/evidence/train", "tracking/evidence/test"):
        entries = rows(f"{path}/archives.tsv")
        index = {f"{path}/{r['file']}": r["sha256"] for r in entries}
        expected = {k: v for k, v in archived.items() if k.startswith(path + "/")}
        require(len(entries) == len(index) and index == expected, f"Index mismatch at {path}")
    for r in rows("tracking/evidence/outputs/search.tsv"):
        calls, hits, errors = (int(r[k]) for k in ("calls", "correct", "wrong"))
        require(hits + errors == calls and hits <= int(r["positives"]), "Invalid search totals")
        require(int(r["qualified"]) == int(calls > 0 and 20*errors <= calls), "Wrong error decision")
    for r in rows("tracking/evidence/blind/summary.tsv"):
        require(float(r["both"]) <= min(float(r["partner"]), int(r["located"])),
                "Joint recoveries exceed partner or location recoveries")
    print(f"Checked {len(local)} compact records, archive indexes and search totals.", flush=True)
    # These studies keep independent archives outside the published ZIP.
    check((STUDIES / "reconstruction/evidence/independence.tsv").read_bytes(), IDENTITY_AUDIT, "identity audit")
    for study, pin in (("reconstruction", RECONSTRUCTION), ("expansion", EXPANSION),
                       ("carriers", CARRIERS), ("flanks", FLANKS),
                       ("copies", COPIES), ("extent", EXTENT), ("multilocus", MULTILOCUS),
                       ("structures", STRUCTURES), ("guidance", GUIDANCE),
                       ("empirical", EMPIRICAL), ("atlas", ATLAS),
                       ("cross_scale", CROSS_SCALE)):
        folder = STUDIES / study
        check((folder / "checksums.sha256").read_bytes(), pin, f"{study} manifest")
        subprocess.run([sys.executable, "-B", str(folder / "audit.py")], check=True)


def from_history(dest, archived):
    """Read only the named records at the published commit. Never fetch implicitly."""
    try:
        subprocess.run(["git", "archive", "--format=zip", "-0", f"--output={dest}",
                        SNAPSHOT, "--", *sorted(archived)], cwd=ROOT, check=True,
                       env={**os.environ, "GIT_NO_LAZY_FETCH": "1"})
    except (FileNotFoundError, subprocess.CalledProcessError) as exc:
        raise ValueError(f"Cannot read {SNAPSHOT} locally. Supply --bundle PATH or see OPERATIONS.md.") from exc


def unpack(bundle, archived, dest=None):
    """Read only manifest names, verify every payload, and never extract ZIP paths."""
    with ZipFile(bundle) as z:
        names = [i.filename for i in z.infolist() if not i.is_dir()]
        require(sorted(names) == sorted(archived), "Missing, duplicate or unexpected ZIP members")
        for name, digest in archived.items():
            data = z.read(name)
            check(data, digest, name)
            if dest is not None:
                path = dest / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)


def assemble(local, archived, bundle, dest):
    for name, digest in local.items():
        data = (STUDIES / name).read_bytes()
        check(data, digest, name)
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    unpack(bundle, archived, dest)


def replay(folder, which, release):
    require(find_spec("numpy") is not None, "Numerical replay requires NumPy.")
    if which in ("all", "tracking"):
        modules = ("genetic_network", "genetic_kinship", "profile_snowball", "prescreen_global")
        require(all(find_spec(m) is not None for m in modules),
                "Prepare the pinned Discovery imports in tracking/REPRODUCE.md before replay.")
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1", "NUMBA_NUM_THREADS": "1"}
    for study in MANIFESTS if which == "all" else [which]:
        script = "verify.py" if study == "benchmark" else "audit.py"
        flags = ["-W", "error"] if study == "tracking" else []
        command = [sys.executable, "-B", *flags, str(folder / study / script)]
        if study == "tracking" and release:
            command.extend(["--release", str(release.resolve())])
        subprocess.run(command, cwd=folder, env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--export", type=Path, metavar="ZIP", help="Save a verified ZIP from local Git history")
    action.add_argument("--restore", type=Path, metavar="DIR", help="Assemble all studies in a new directory")
    action.add_argument("--replay", choices=[*MANIFESTS, "all"], help="Run original audits in temporary storage")
    parser.add_argument("--bundle", type=Path, metavar="ZIP", help="Read this ZIP instead of the cache or Git")
    parser.add_argument("--release", type=Path, help="Pinned merged.jsonl for the tracking graph replay")
    args = parser.parse_args()
    if args.export and args.bundle:
        parser.error("Use --export without --bundle")
    if args.release and args.replay not in ("tracking", "all"):
        parser.error("--release requires --replay tracking or --replay all")

    local, archived = inventory()
    compact(local, archived)
    if not any((args.export, args.restore, args.replay, args.bundle)):
        print("Trial records were not read. Use --replay for the full numerical checks.")
        return

    destination = args.export or args.restore
    if destination:
        require(not destination.exists() and not destination.is_symlink(),
                f"Choose a new output path instead of {destination}")
        destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent if destination else None) as tmp:
        scratch = Path(tmp).resolve()
        bundle = args.bundle or BUNDLE
        if args.export or (not args.bundle and not bundle.exists()):
            bundle = scratch / "records.zip"
            from_history(bundle, archived)
        if args.replay or args.restore:
            stage = scratch / "studies"
            assemble(local, archived, bundle, stage)
            if args.restore:
                stage.rename(destination)
                print(f"Restored all four studies to {destination}")
            else:
                replay(stage, args.replay, args.release)
        else:
            unpack(bundle, archived)
            if args.export:
                os.link(bundle, destination)
                print(f"Saved {destination}")
            print(f"Verified {len(archived)} archived files.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, BadZipFile, subprocess.CalledProcessError) as error:
        sys.exit(f"Verification failed. {error}")
