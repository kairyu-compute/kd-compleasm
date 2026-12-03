# Third-Party Notices

`kd-compleasm` (internal codename `SpanielQC`, part of Kairyu-DNA) is derived
from upstream `huangnengCSU/compleasm` release `v0.2.10`. Both the Apache
License 2.0 (`LICENSE`) and the BUSCO license/dataset notice (`LICENSE-BUSCO`)
are preserved verbatim.

## Upstream Core

- **compleasm `v0.2.10`** (`https://github.com/huangnengCSU/compleasm`, commit `a275e9f40ef595e6d2c30dabc0ad75d6490ae923`)
  - License: Apache License 2.0 (see `LICENSE`)
  - Author: Neng Huang <neng@ds.dfci.harvard.edu>
  - Citation: Huang N, Li H. compleasm: a faster and more accurate reimplementation of BUSCO. *Bioinformatics* 39(10):btad595 (2023).

## BUSCO Placement & Dataset Attribution

- **BUSCO taxonomy placement logic** (`pick_dataset` in `kd_compleasm/engine.py`, adapted from `https://gitlab.com/ezlab/busco`)
  - License: MIT License (Copyright (c) 2016-2023 Evgeny Zdobnov; see `LICENSE-BUSCO`)
- **BUSCO OrthoDB lineage datasets** (downloaded on demand by user, not bundled in this repository)
  - License: Creative Commons Attribution-NoDerivatives 4.0 International License (see `LICENSE-BUSCO`)

## External Runtime Executables (Invoked via Subprocess, Not Bundled)

- **kd-miniprot (`VizslaProt`) / miniprot**: MIT License (`lh3/miniprot`)
- **HMMER3 `hmmsearch`**: BSD-3-Clause License (`EddyRivasLab/hmmer`)
- **SEPP `run_sepp.py`** (optional, only for `--autolineage`): GPL-3.0 (external optional binary, never bundled)

## Runtime Python Dependencies

- `pandas` (`BSD-3-Clause`) and Python standard library.
