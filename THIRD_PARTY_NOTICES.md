# Third-Party Notices

`kd-ragtag` (internal codename `SetterScaf`, part of Kairyu-DNA) is derived from
upstream `malonge/RagTag` release `v2.1.1`. All upstream MIT license terms and
author copyright attributions are preserved verbatim.

## Upstream Core

- **RagTag `v2.1.1`** (`https://github.com/malonge/RagTag`, commit `179158843b010fbb677ed03528efa44f79f88f5e`)
  - License: MIT License (see `LICENSE`)
  - Copyright (c) 2021 Michael Alonge <malonge11@gmail.com>
  - Citations:
    - Alonge M, Lebeigle L, Kirsche M, Jenike K, Ou S, Aganezov S, Wang X, Lippman ZB, Schatz MC, Soyk S. Automated assembly scaffolding elevates a new tomato system for high-throughput genome editing. *Genome Biology* 23:258 (2022).
    - Alonge M, Soyk S, Ramakrishnan S, Wang X, Goodwin S, Sedlazeck FJ, Lippman ZB, Schatz MC. RaGOO: fast and accurate reference-guided scaffolding of draft genomes. *Genome Biology* 20:224 (2019).

## Embedded Upstream Attributions Inside RagTag

- **Assemblytics unique-anchor planesweep algorithm** (`summarize_planesweep` / `binary_search`, derived from `MariaNattestad/Assemblytics` `Assemblytics_uniq_anchor.py`)
  - License: MIT License (Maria Nattestad; Nattestad & Schatz, *Bioinformatics* 2016)
- **delta2paf logic** (adapted from Heng Li's `minimap2/misc/paftools.js`)
  - License: MIT License

## Native Rust Extension Crates (`crates/kd-ragtag-core`)

`kd_ragtag._rust_core` is built as a PyO3 `abi3-py311` extension with zero `libhts` linkage using exclusively permissive crates:

- `pyo3` (`0.30.x`) and `pyo3-*` sub-crates: `MIT OR Apache-2.0`
- `memchr` (`2.x`): `Unlicense OR MIT`
- `rustc-hash` (`2.x`): `Apache-2.0 OR MIT`

## Runtime Python Dependencies

- `intervaltree` (`Apache-2.0`), `networkx` (`BSD-3-Clause`), `numpy` (`BSD-3-Clause`), `pysam` (`MIT`).
