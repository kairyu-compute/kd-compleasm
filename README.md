# kd-compleasm (SpanielQC)

`kd-compleasm` is the Kairyu-DNA Apple Silicon ARM64 and RAM-aware derivative of upstream [compleasm `v0.2.10`](https://github.com/huangnengCSU/compleasm) (pinned baseline commit `a275e9f40ef595e6d2c30dabc0ad75d6490ae923`, Apache-2.0 License + `LICENSE-BUSCO`).

## Key Engineering Improvements Over Stock compleasm v0.2.10

1. **Side-by-Side Package Isolation**: Installs cleanly as `kd-compleasm` (`kd_compleasm/`) alongside stock `compleasm==0.2.10` with zero top-level module collisions.
2. **Native Kairyu `kd-miniprot` (`VizslaProt`) Binding & Fast Discovery**: Replaces upstream's recursive `os.walk(cwd)` / `os.walk($PATH)` binary scan with direct `shutil.which` + Kairyu workspace discovery, automatically preferring `kd-miniprot` / `vizslaprot` before falling back to `miniprot`.
3. **Sensitivity-Safe `--memory-budget <SIZE>` (Mammalian `-M 3` Pareto Cap) & `--doctor [--json]`**:
   - Inspects host physical RAM and Linux cgroup limits.
   - Forwards `--memory-budget` cleanly when the assembly fits at full `-M 1` sensitivity (0 byte diffs vs stock `miniprot`).
   - On tight RAM envelopes for mammalian assemblies, caps modimiser sampling at `-M 3` (our measured mammalian Pareto optimum where 61.17 Mb mouse `chr19` drops from `601.2 MiB` to `325.9 MiB` with `98.65%` mapped proteins) and never auto-selects `-M 4` or `-M 5` (where sparser seeds widen unanchored gaps, raising DP scratch RAM to `486.3 MiB` while cutting mapped proteins to `92.02%`).
4. **macOS ARM64 & Python 3.12+ Hardening**:
   - Replaces unsafe `shlex.split("... {} {}".format(...))` and `os.system` calls with direct argument-list `subprocess` execution (supporting paths with spaces safely).
   - Uses `tarfile.extractall(..., filter="data")` on Python 3.12+ to eliminate deprecation warnings and path-traversal risks.
   - Uses `ThreadPoolExecutor` for external `hmmsearch` subprocess fan-out (avoiding macOS ARM64 `spawn` `multiprocessing.Pool` overhead and duplicate `pandas` worker memory; `KD_COMPLEASM_FORCE_MP=1` escape hatch retained).
   - Supports `KD_COMPLEASM_OFFLINE=1` for airgapped/CI execution with cached local lineages.

## Usage

```bash
kd-compleasm --doctor --memory-budget 4G
kd-compleasm --memory-budget 4G run -a assembly.fa -o out_dir -l mammalia -L mb_downloads -t 4
kd-compleasm miniprot --memory-budget 2G -a assembly.fa -p proteins.faa -o mp_out -t 4
kd-compleasm analyze -g mp_out/miniprot_output.gff -l mammalia -L mb_downloads -o out_dir -t 4
```

## License and Attribution

Licensed under the Apache License 2.0 (`LICENSE`), preserving `LICENSE-BUSCO` and full third-party notices in `THIRD_PARTY_NOTICES.md`. Please cite Huang & Li, *Bioinformatics* 2023.
