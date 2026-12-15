# Third-party code

PolNet is distributed under the Apache License, Version 2.0 (`LICENSE`).
[`NOTICE`](../../NOTICE), at the root of the repository, lists the
third-party code and data it contains, with their licences; this page
describes the code. The references to cite, and the credits of the
shipped data, are in [Credits and how to cite](credits.md).

## Vendored packages

PolNet vendors certain third-party libraries under `src/external/` to
keep them bundled with the package while clearly separated from the
PolNet source code. Each vendored package retains its original
license.

| Package | Location | License | Copyright | Upstream |
|---------|----------|---------|-----------|----------|
| **cvtub** (curvatubes) | `src/external/cvtub/` | MIT | Copyright (c) 2021 Anna SONG | [github.com/annasongmaths/curvatubes](https://github.com/annasongmaths/curvatubes) |

The article to cite for Curvatubes is in [Credits](credits.md#curvatubes).
The full license text for each vendored package is included in its
directory (e.g. `src/external/cvtub/LICENSE`). Every source file
carries a header comment identifying its origin and license.
Modifications made to vendored code are:

1. **Relative imports** — absolute `from cvtub.xxx` imports converted
   to relative `from .xxx` so the package works within the PolNet
   `src/` layout. Each changed line is marked with a
   `# polnet: relative import` comment.
2. **GPU VRAM cleanup** (`generator.py` only) — a comprehensive
   7-step cleanup block was added at the end of `_generate_shape()`
   to prevent VRAM leaks when generating multiple surfaces in
   sequence. The block is marked with
   `# polnet: comprehensive GPU VRAM cleanup`.
3. **Code formatting** — all `.py` files reformatted with `black`
   (line-length 79) for consistency with the rest of the polnet
   codebase. No functional changes.

## Code ported from other projects

The CTF model of `polnet.tem` (`src/polnet/tem/ctf.py`) is ported from
tem-tomo (C. Rougier and A. Martinez-Sanchez) and is distributed under
PolNet's licence.

| Code | Source | Licence of the source | Authors |
|------|--------|-----------------------|---------|
| `rot_mat_zyz` in `src/polnet/utils/affine.py` | `Euler_angles2matrix` in `src/euler.cpp` of [Relion](https://github.com/3dem/relion), translated from C++ to Python | GNU General Public License, version 2 or later, as the header of `euler.cpp` states | Sjors H.W. Scheres (MRC Laboratory of Molecular Biology); `euler.cpp` derives from Xmipp, by Carlos Oscar S. Sorzano (CNB-CSIC) |

## External programs

PolNet does not contain IMOD. For the `rec` output it runs two IMOD
programs, `tilt` and `ctfphaseflip`, as separate processes, and it
looks for them on `PATH`. [IMOD](https://bio3d.colorado.edu/imod/) is
distributed under the GNU General Public License, version 2. A Docker
image built with `docker/Dockerfile` does contain IMOD: see
[docker.md](docker.md#third-party-software-the-build-downloads).
The references its authors give are in [Credits](credits.md#imod).
