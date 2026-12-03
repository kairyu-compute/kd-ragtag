# kd-ragtag (SetterScaf)

`kd-ragtag` is the Kairyu-DNA Apple Silicon ARM64 and RAM-aware derivative of upstream [RagTag `v2.1.1`](https://github.com/malonge/RagTag) (pinned baseline commit `179158843b010fbb677ed03528efa44f79f88f5e`, MIT License).

## Key Engineering Improvements Over Stock RagTag v2.1.1

1. **Side-by-Side Package Isolation & In-Process Dispatch**: Installs as `kd-ragtag` (`kd_ragtag/`) alongside stock `RagTag==2.1.1` (`ragtag.py`, `ragtag_utilities/`) with zero overlapping paths. Dispatches subcommands and internal helpers (`agp2fa`, `stats`, `splitasm`, `rename`, `delta2paf`, `break_query`, `create_links`) in-process, avoiding repeated Python + `pysam` + `numpy` + `networkx` interpreter startups.
2. **Rust PyO3 `abi3-py311` PAF & Interval Data Plane (`crates/kd-ragtag-core`)**: Accelerates PAF file parsing/grouping (`parse_paf_grouped`), Assemblytics planesweep unique-anchor filtering (`summarize_planesweep`), interval union coverage (`union_interval_length`), alignment merging (`merge_alns_fast`, eliminating `O(N^2)` Python `list.pop` shifts), and query-containment filtering (`filter_query_contained`, replacing stock `O(N^2)` nested loops with an exact `O(N log N)` sweep) with zero `libhts` linkage. Set `KD_RAGTAG_FORCE_PYTHON=1` to run the pure-Python fallback with identical results.
3. **Native Kairyu Aligner Binding**: Automatically binds Kairyu `kd-minimap2` / `whippetmap` (falling back to `minimap2`) and `kd-mummer4` (falling back to `nucmer`) while honoring explicit `--aligner <PATH>` paths and fixing upstream's `-a` flag check so long flags like `--memory-budget` are handled safely.
4. **Advisory `--memory-budget <SIZE>` and `--doctor [--json]`**: Detects host physical RAM and Linux cgroup limits, forwards `--memory-budget` directly to Kairyu `kd-minimap2`/`whippetmap` (or lossless `-I`/`-K` flags to stock `minimap2`), caps worker threads when needed, and exposes `--doctor [--json]`.

## Usage

```bash
kd-ragtag --doctor
kd-ragtag --memory-budget 4G scaffold -t 4 -o out_dir ref.fa contigs.fa
kd-ragtag correct --memory-budget 4G -t 4 -o corr_dir ref.fa contigs.fa
kd-ragtag patch --aligner minimap2 -t 4 -o patch_dir target.fa query.fa
```

## License and Attribution

Licensed under the MIT License (`LICENSE`). Full upstream notices and Cargo crate licenses are listed in `THIRD_PARTY_NOTICES.md`.
