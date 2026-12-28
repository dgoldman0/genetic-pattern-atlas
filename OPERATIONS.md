# Operations, Release Storage, and Verification

This document covers compute execution discipline, deterministic build verification, off-repository archive storage, and numerical replay of the 16 frozen validation studies.

## Compute execution discipline

Run multi-chromosome builds on a compute host with sufficient RAM and local NVMe scratch space, supplying all input and output paths explicitly as arguments. Never hardcode hostnames or local paths in scripts or documentation.

- **Pin numerical threads and scheduling priority** so repeated runs stay deterministic and share host resources fairly:
  ```sh
  export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
  nice -n 10 python3 -B -m pattern_atlas.builders.run_build ...
  ```
- **Keep large inputs read-only.** Treat `genetic-networks` releases, `genetic-network-discovery` checkouts, and packed AADR genotype bundles (`panel.npz`) as immutable read-only inputs verified by SHA-256 digest before use.
- **Isolate output directories.** Write each build into a fresh, gitignored directory under `work/` (or an external compute cache) and never overwrite an existing store directory (`AtlasStore.save` enforces `exist_ok=False`).
- **Verify byte-for-byte determinism before sealing a release.** Run the same build twice into separate output directories (`primary/` and `repeat/`) and verify every store artifact matches identically:
  ```sh
  diff -qr "$PRIMARY/store" "$REPEAT/store"
  pattern-atlas verify "$PRIMARY/store"
  ```

## Release and archive layout

Large row-level stores, `profiles.npz` arrays, and compressed study trial tables stay outside Git history. Git tracks code, schemas, documentation, manifests, input pins, and compact summary tables.

- **Local validated cache:** Keep verified store bundles and study archives under gitignored `work/archives/<release-or-study-id>/` alongside durable off-repo archival storage.
- **Self-verifying release bundles:** Every production store directory contains `manifest.json` pinning exact byte sizes, row counts, and SHA-256 digests for `person_registry.jsonl.gz`, `evidence_blocks.jsonl.gz`, `pattern_vertices.jsonl.gz`, `person_pattern_incidences.jsonl.gz`, `pattern_edges.jsonl.gz`, and optional `profiles.npz`.
- **Check before retiring working files:** Always run `pattern-atlas verify` (for stores) or the study's `audit.py` (for historical archives) on the archived copy before deleting temporary compute directories.

### Verified autosomal store (`atlas-autosomes-v1`)

The full 22-autosome `schema: 1` build (`--chroms 1-22 --include-evaluation`, pinned against `genetic-networks` collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` and the Study 71 `merged_45panel` bundle) is cached outside Git at `work/archives/atlas-autosomes-v1/` (`63,107,213` bytes across the 7 store files) and matched a concurrent repeat build byte for byte.

- **Store census:** `18,629` evidence blocks, `15,063` pattern vertices (`2,716` `ibd_clade:core_segment` across `2,152` cores; `12,347` `short_ld:local_haplotype` across `3,389` windows), `10,821` person incidences (`10,817` supported), `44,009` edges (`43,190` cross-scale), and `14,449` allele profiles.
- **Manifest pin (`store/manifest.json`):** `1,783` bytes, SHA-256 `caed6da65274db685350b4c4fc249fb5df8c9a285abb53b2c208adc7d3434aa1`.
- **Verification:** `pattern-atlas verify work/archives/atlas-autosomes-v1/store` runs in under 2 seconds using only the Python 3.10+ standard library.

## Verifying the repository and historical studies

Choose the verification level matching what you need to establish. Run commands from the repository root.

| Check | What it checks | Requirements |
|---|---|---|
| `python3 -B verify.py` | All 16 historical study manifests, compact tables, archive indexes, and selected totals reconcile. | Python 3.10+, standard library only |
| `python3 -B -W error -m unittest discover -s tests` | `pattern_atlas` `schema: 1` core, CLI, stdlib isolation, multi-copy/LOCO models, and archive handling pass. | Python 3.10+, NumPy, Git |
| `pattern-atlas verify <store_dir>` | Every file digest, row count, split boundary, and graph invariant in a `schema: 1` store holds. | Python 3.10+, standard library only |
| `python3 -B verify.py --replay <study>` | Full numerical replay of one or all four published baseline studies (`benchmark`, `sparse_anchors`, `calibration`, `tracking`, `all`). | Python 3.10+, NumPy, archived bundle |
| Study-specific `audit.py` / `results.py` | Full ledger replay for post-snapshot studies archived outside the `933d405` ZIP (table below). | Python 3.10+, NumPy, matching archive |

### Published four-study evidence snapshot (`933d405`)

The published Git snapshot `933d405171fe5ac0945f4e6b500593dd6803f2e1` preserves 107 compressed tab-separated tables (`~74.6 MiB`, zero genotype arrays) plus three original reproduction guides for the first four studies (`benchmark`, `sparse_anchors`, `calibration`, `tracking`).

Export a portable verified ZIP or run an isolated temporary replay from local Git history:

```sh
python3 -B verify.py --export work/archives/atlas-evidence-933d405.zip
python3 -B verify.py --replay benchmark
python3 -B verify.py --replay calibration
```

On a shallow clone with `origin` pointing to Genetic Pattern Atlas, fetch the single snapshot commit first:

```sh
git fetch --depth=1 origin 933d405171fe5ac0945f4e6b500593dd6803f2e1
```

On an offline machine or source archive, pass the portable ZIP explicitly:

```sh
python3 -B verify.py --bundle "$ZIP"
python3 -B verify.py --bundle "$ZIP" --replay sparse_anchors
```

To inspect an assembled replay tree without deleting it, restore to a new directory:

```sh
python3 -B verify.py --restore work/replay
```

For `tracking` (or `all`), supply the pinned Discovery imports on `PYTHONPATH` using absolute paths and pass `--release "$WORK/merged.jsonl"` as documented in [studies/tracking/REPRODUCE.md](studies/tracking/REPRODUCE.md).

### Independent archives for post-snapshot studies

The twelve subsequent historical studies keep independent archives outside Git under `work/archives/`. Run their study verifiers from the repository root:

| Study | Archive verification command | Reproduction guide |
|---|---|---|
| `cross_scale` | `python3 -B -W error studies/cross_scale/audit.py --archive work/archives/cross-scale-5e0650c` | [studies/cross_scale/REPRODUCE.md](studies/cross_scale/REPRODUCE.md) |
| `atlas` | `python3 -B studies/atlas/audit.py --archive work/archives/atlas-7ac894e` | [studies/atlas/REPRODUCE.md](studies/atlas/REPRODUCE.md) |
| `empirical` | `python3 -B studies/empirical/audit.py --archive work/archives/empirical-0a7d0f8` | [studies/empirical/REPRODUCE.md](studies/empirical/REPRODUCE.md) |
| `guidance` | `python3 -B studies/guidance/results.py work/archives/guidance-798ad41` | [studies/guidance/REPRODUCE.md](studies/guidance/REPRODUCE.md) |
| `structures` | `python3 -B studies/structures/results.py work/archives/structures-5c949d1` | [studies/structures/REPRODUCE.md](studies/structures/REPRODUCE.md) |
| `multilocus` | `python3 -B studies/multilocus/results.py work/archives/multilocus-4af2570` | [studies/multilocus/REPRODUCE.md](studies/multilocus/REPRODUCE.md) |
| `copies` | `python3 -B studies/copies/summary.py work/archives/copies-4301542` | [studies/copies/REPRODUCE.md](studies/copies/REPRODUCE.md) |
| `extent` | `python3 -B studies/extent/results.py work/archives/extent-c31c3eb` | [studies/extent/REPRODUCE.md](studies/extent/REPRODUCE.md) |
| `flanks` | `python3 -B studies/flanks/summarize.py work/archives/flanks-013bdee --replay` | [studies/flanks/REPRODUCE.md](studies/flanks/REPRODUCE.md) |
| `carriers` | `python3 -B studies/carriers/audit.py --archive work/archives/carriers-1228b9c` | [studies/carriers/REPRODUCE.md](studies/carriers/REPRODUCE.md) |
| `expansion` | `python3 -B studies/expansion/audit.py --archive work/archives/expansion-abe1376` | [studies/expansion/REPRODUCE.md](studies/expansion/REPRODUCE.md) |
| `reconstruction` | `python3 -B studies/reconstruction/audit.py --archive work/archives/reconstruction-e579164` | [studies/reconstruction/REPRODUCE.md](studies/reconstruction/REPRODUCE.md) |

All 16 study directories under `studies/` are frozen; never reseal a historical manifest when updating top-level documentation or production code under `pattern_atlas/`.
