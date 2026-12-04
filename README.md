# cardiac-mms

Manufactured solutions for cardiac electrophysiology solvers: exact fields, with
the sources that make them exact, for the monodomain, bidomain, bidomain with a
bath, eikonal and lead-field ECG problems. A solver is verified against them by
measuring its error directly. Each solution is defined once, as a sympy
generator that checks its construction before it writes anything, and the
repository produces from that one definition

- a **NumPy-only module** per case with the exact fields and sources, which any
  code can import or copy (`reference/`);
- the **LaTeX formulas** that five documents print, so a document cannot
  disagree with the code (`latex/`, `docs/`);
- optionally the **C++ reference headers** that
  [cardiacFoam](https://github.com/solids4foam/cardiacFoam) compiles to verify
  its solvers.

Nothing here needs a solver, and any code can use the solutions.

## Use it

| You want to | Do this |
|---|---|
| use an exact solution in your own code | import or copy a module of `reference/` ("Use an exact solution") |
| read how a solution is built | open one of the five documents ("The documents") |
| check a construction or regenerate the files | run its generator ("Run a generator") |
| add a solution of your own | start from `template_mms.py` ("Creating a new manufactured solution") |

### Use an exact solution

The modules of `reference/` import only NumPy, so one file is enough. From the
top directory of a clone:

```python
import numpy as np
from reference import fda_monodomain as fda

x = np.linspace(0.0, 1.0, 5)
print(fda.Vm_d3(x, 0.3, 0.4, 0.1))   # V_m at (x, 0.3, 0.4), t = 0.1
```

The functions broadcast over arrays, and `PARAMS` holds the constants of each
module. The shell modules add `field`, which evaluates a function with the
default or the alternate parameters; the bath shell takes the outer closure
and the zone (`pool`, `heart` or `bath`):

```python
from reference import bath_shell_bidomain as bath

# phi_e in the heart shell at (0.7, 0.2, 0.1), t = 0, insulated outer sphere
print(bath.field("insulated", "heart", "phiE", 0.7, 0.2, 0.1, 0.0))
```

The document of each equation says what every function is and which arguments
it takes.

### The documents

Each document states its problems, builds every exact solution step by step,
lists the checks the generator runs and contains no solver output.

| Document | Problems |
|---|---|
| [monodomain](docs/monodomain/monodomain_mms.pdf) | FDA cube, rotated anisotropic cube, sealed shell, pseudo-ECG, Purkinje graph, 1D-3D junction |
| [eikonal](docs/eikonal/eikonal_mms.pdf) | Cartesian field, eikonal-driven ECG, sealed shell, radial field around a held ball |
| [bidomain](docs/bidomain/bidomain_mms.pdf) | FDA cube, sealed shell |
| [bidomain with a bath](docs/bathBidomain/bathBidomain_mms.pdf) | FDA bath slab, bath shell |
| [lead-field ECG](docs/leadField/leadField_mms.pdf) | insulated slab and layered torso, curved conductor, the lead-field identity |

### Run a generator

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python fda_monodomain_mms.py --self-check   # check the construction
.venv/bin/python fda_monodomain_mms.py --emit         # rewrite reference/ and latex/
.venv/bin/python -m pytest -m "not slow"              # about half an hour
```

`requirements.txt` pins the versions that produced the committed files (tested
with Python 3.14). Most generators finish in seconds to a couple of minutes;
`shell_mms.py` takes about nine minutes for its self-checks and
`bath_shell_bidomain_mms.py` about twenty, plus five for its NumPy module. Building the documents needs
[Quarto](https://quarto.org) and a TeX distribution. "Reproduce" below runs every
generator and rebuilds everything.

### cardiacFoam

These solutions were built to verify cardiacFoam. The C++ headers it compiles
are generated here and checked with `--check`; "cardiacFoam outputs" below says
how. Nobody else needs that part.

### License

GNU General Public License v3, see `LICENSE`.

## Files

| file | what it is |
|---|---|
| `fda_monodomain_mms.py` | FDA monodomain field on the unit cube, d = 1, 2, 3, and the manufactured ionic closure |
| `rotated_monodomain_mms.py` | `sin^2` field on the unit cube with a full constant conductivity and an applied source |
| `shell_monodomain_mms.py` | monodomain field on the sealed spherical shell with a rotating anisotropic conductivity |
| `pseudo_ecg_mms.py` | pseudo-ECG integrand and Gauss-Legendre reference of the cube fields |
| `graph_monodomain_mms.py` | reaction-diffusion Purkinje graph field and the bidirectional terminal term |
| `coupled_1d3d_mms.py` | continuum 1D-3D junction: half-ball kernel sampling, junction current, deposition; also emits the continuum junction on a mesh (`reference/pvj_continuum.py`, from `mms_common/pvj_continuum.py`) |
| `radial_eikonal_mms.py` | closed-form radial eikonal field with no source around a held ball in a sealed sphere (flat, front and curvedFront seed profiles, anisotropic ellipsoid, seed offsets); the closed form uses SciPy, the emitted reference does not; evaluated by `manufacturedRadialEikonalReference.H` |
| `cartesian_eikonal_mms.py` | exponential activation time on the unit cube, d = 1, 2, 3 |
| `eikonal_ecg_mms.py` | eikonal-driven ECG integrand, templates and Gauss-Legendre reference |
| `shell_eikonal_mms.py` | activation time on the sealed shell, parametric in `c0`; critical-point report |
| `fda_bidomain_mms.py` | FDA bidomain potentials on the unit cube, d = 1, 2, 3: the FDA monodomain field with phi_e a multiple of V_m |
| `fda_bath_bidomain_mms.py` | FDA bath bidomain fields: a heart slab between grounded and current-carrying bath slabs, d = 1, 2, 3 for the ionic states |
| `shell_bidomain_mms.py` | heart-only bidomain potentials on the sealed shell with unequal anisotropy ratios |
| `slab_leadfield_mms.py` | lead-field ECG potentials of the insulated slab and the layered torso |
| `shell_mms.py` | lead-field ECG transmission field of a heart shell between a bath ball and an outer bath (LaTeX fragments and C++ header, no NumPy module) |
| `bath_shell_bidomain_mms.py` | bath bidomain potentials of the bath shell: the sealed bidomain shell coupled every step to a bath ball and an outer bath to `r3`, outer sphere insulated or grounded (NumPy module, LaTeX fragments and C++ header) |
| `template_mms.py` | passive monodomain field on the unit square: the starting point of a new generator (see "Creating a new manufactured solution") |
| `mms_codegen.py` | C++ emission and the shared command line |
| `mms_common/` | NumPy and LaTeX emitters (`numpy_emit.py`, `latex_emit.py`), Gauss-Legendre quadratures (`quadrature.py`), the continuum junction on a mesh (`pvj_continuum.py`, NumPy only, copied to `reference/pvj_continuum.py`) and small test meshes for it (`pvj_meshes.py`) |
| `reference/` | emitted NumPy modules, one per case (`coupled_1d3d.py` and `pvj_continuum.py` both come from `coupled_1d3d_mms.py`) |
| `latex/` | emitted LaTeX fragments |
| `docs/_common/` | document preamble, nomenclature, bibliography and figure style (`figstyle.py`) |
| `docs/monodomain/`, `docs/eikonal/`, `docs/bidomain/`, `docs/bathBidomain/`, `docs/leadField/` | Quarto entry file `<equation>_mms.qmd` (front matter), its includable text `_<equation>_body.qmd`, rendered PDF, figure script `figures.py` and `figures/` |
| `docs/bidomain/bidomain_reference.py`, `docs/leadField/leadfield_reference.py` | the exact fields the figures evaluate; with a cardiacFoam checkout, checks that the tutorial dictionaries match the generators and compares the exact fields with finished runs (`--run-check`); the lead-field module takes the slab and layered potentials from `reference/slab_leadfield.py` |
| `test_*.py` | generator tests; `test_release.py` holds the release checks |
| `requirements.txt` | Python dependencies |

## Cases that use each generator

The cardiacFoam tutorial case of a generator is
`tutorials/manufacturedSolutions/<case>` of the cardiacFoam repository; the case
README links back to the generator and the section of the documents that define
its problem.

| generator | cases |
|---|---|
| `fda_monodomain_mms.py` | `monodomain/cube` (`-field fda`), `monodomain/coupled1D3DCube` |
| `rotated_monodomain_mms.py` | `monodomain/cube` (`-field anisotropic`) |
| `pseudo_ecg_mms.py` | `monodomain/cube` |
| `shell_monodomain_mms.py` | `monodomain/sphericalShell`, `monodomain/coupled1D3DShell` |
| `graph_monodomain_mms.py` | `monodomain/coupled1D3DCube` |
| `coupled_1d3d_mms.py` | `monodomain/coupled1D3DCube`, `monodomain/coupled1D3DShell` |
| `cartesian_eikonal_mms.py` | `eikonal/cube` |
| `eikonal_ecg_mms.py` | `eikonal/cube` |
| `shell_eikonal_mms.py` | `eikonal/sphericalShell` |
| `radial_eikonal_mms.py` | `eikonal/coupled1D3DSphere` |
| `fda_bidomain_mms.py` | `bidomain/cube` |
| `shell_bidomain_mms.py` | `bidomain/sphericalShell` |
| `fda_bath_bidomain_mms.py` | `bathBidomain/slab` |
| `slab_leadfield_mms.py` | `leadFieldECG` (`-problem slab\|layered`) |
| `shell_mms.py` | `leadFieldECG/sphericalShell` |
| `bath_shell_bidomain_mms.py` | `bathBidomain/sphericalShell` |

`electromechanics/totalLagrangianEM` has no generator; its reference is in
`src/verificationModels/`.

## Reproduce

From a fresh clone, regenerate everything and check that it matches the
committed files (Python 3, Quarto and a TeX distribution; see "Setup"):

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
for g in fda_monodomain rotated_monodomain shell_monodomain pseudo_ecg \
         graph_monodomain coupled_1d3d radial_eikonal cartesian_eikonal eikonal_ecg \
         shell_eikonal fda_bidomain fda_bath_bidomain shell_bidomain \
         slab_leadfield shell bath_shell_bidomain template; do
    .venv/bin/python ${g}_mms.py --self-check && .venv/bin/python ${g}_mms.py --emit || break
done
git status --short reference latex     # empty: the emitted files are unchanged
.venv/bin/python -m pytest -m "not slow"
.venv/bin/python -m pytest -m slow test_release.py
quarto render docs/monodomain/monodomain_mms.qmd --to pdf
quarto render docs/eikonal/eikonal_mms.qmd --to pdf
quarto render docs/bidomain/bidomain_mms.qmd --to pdf
quarto render docs/bathBidomain/bathBidomain_mms.qmd --to pdf
quarto render docs/leadField/leadField_mms.qmd --to pdf
```

The slow test repeats the generator runs and the renders in a copy of this
folder with a new environment. The sections below explain each step.

## Setup

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
```

Every command below runs from the top directory of this repository with that
environment
(`.venv/bin/python`, or `source .venv/bin/activate`). `requirements.txt` pins
the versions that produced the committed outputs.

Outside Python:

- `quarto render` and the slow release test need [Quarto](https://quarto.org)
  and a TeX distribution with `pdflatex` (TeX Live or MiKTeX);
- the mesh figures need OpenFOAM, gmsh and the tutorial cases of a cardiacFoam
  checkout, to mesh them; the checks of the C++ headers need a cardiacFoam
  checkout (see "cardiacFoam outputs").

The generators, their self-checks, the NumPy references and the analytic
figures need neither.

## One command per case

`--emit` runs the self-checks and writes `reference/` and `latex/` only if
they pass; `--self-check` runs the checks alone. The two options are exclusive.

```bash
python fda_monodomain_mms.py --emit
python rotated_monodomain_mms.py --emit
python shell_monodomain_mms.py --emit
python pseudo_ecg_mms.py --emit
python graph_monodomain_mms.py --emit
python coupled_1d3d_mms.py --emit
python radial_eikonal_mms.py --emit
python cartesian_eikonal_mms.py --emit
python eikonal_ecg_mms.py --emit
python shell_eikonal_mms.py --emit
python fda_bidomain_mms.py --emit
python fda_bath_bidomain_mms.py --emit
python shell_bidomain_mms.py --emit
python slab_leadfield_mms.py --emit
python shell_mms.py --emit
python bath_shell_bidomain_mms.py --emit
python template_mms.py --emit
```

and the same with `--self-check`. `coupled_1d3d_mms.py --emit` writes two modules,
`reference/coupled_1d3d.py` and `reference/pvj_continuum.py`; `radial_eikonal_mms.py` with
neither option prints the arrival time at the wall of `--PeL` and `--ballRatio`
(`--report`). The shell eikonal checks and the critical-point table take a `c0`:

```bash
python shell_eikonal_mms.py --self-check --c0 5
python shell_eikonal_mms.py --report --c0 5
```

## Junction references without the solver

Every reference of the Purkinje-myocardium junction is importable with NumPy only (SciPy is
not needed either: `reference/radial_eikonal.py` evaluates the Ei term by the quadrature of
the C++ header).

- `reference/coupled_1d3d.py`: the cube junction, continuum sampling, current and deposition
  with the half-ball quadrature.
- `reference/radial_eikonal.py`: the exact radial eikonal field around a held ball in a sealed
  sphere for the `flat`, `front` and `curvedFront` seed profiles (`exact_time`,
  `exact_field`, `exact_gradient`), the anisotropic ellipsoid `M = m Q diag(axes^2) Q^T`,
  and the seed times `pvjMapper::setSeedOffsets` gives the support cells (`seed_times`).
  `Pe (a + 1)` is not limited to 700 as in the closed form.
- `reference/pvj_continuum.py`: the continuum junction on a mesh, the algorithm of the C++ class
  `pvjContinuumReference`. A mesh is a list of cells, a cell a list of faces, a face an array of
  vertex coordinates (the module text lists the helpers that build it from hexahedra,
  tetrahedra or a polyMesh):

```python
import numpy as np
from reference import pvj_continuum as pc            # or copy that one file: it imports NumPy only

cells = pc.cells_from_hexahedra(vertices)            # vertices (n, 8, 3), OpenFOAM hex order
terminal, radius = (0.5, 0.0, 0.0), 0.2
kind, normal, wall = pc.shell_support(terminal, 0.5, 1.0, radius)   # cavitySphere on r1 = 0.5
out = pc.junction_source(cells, terminal, radius, "cosine", kind, current=1.0,
                         f=lambda p: np.cos(np.pi*p[:, 0]), normal=normal, wall_radius=wall)
# out.omega, out.omega_f: int_{K cap B} w and w f per cell; out.normalisation: W of the true
# support; out.source: the cell average I omega_K/(W |K|) of the continuum source
```

  `support_integral` gives `W` and `int w f` for a ball cut by nothing, by a flat wall or by a
  sphere with the tissue outside it; `cell_integrals` the per-cell integrals. The kernels are
  `uniform`, `linear`, `gaussian` (truncated) and `cosine`. At the default sizes of the C++ class
  a pure NumPy run costs a few seconds per terminal and mesh of a few cells for `linear` and
  `cosine`, and up to about 15 s for `uniform` and `gaussian`, whose cut size is finest; the
  keyword arguments `cut_size`, `inside_size` and `tip_size` (fractions of the radius) trade
  accuracy for time as the keys `referenceCutSize`, `referenceInsideSize` and
  `referenceTipSize` of the C++ class do.

Not ported, because the C++ does not cover it either: a support cut by two walls, a terminal on
the outer sphere of the shell (tissue inside the sphere), and a curved wall that is not a sphere
about the origin. The seed offsets are given for the activation metric of one terminal at a
time; the first-arrival rule between overlapping supports belongs to the solver.

## Documents and figures

```bash
quarto render docs/monodomain/monodomain_mms.qmd --to pdf
quarto render docs/eikonal/eikonal_mms.qmd --to pdf
quarto render docs/bidomain/bidomain_mms.qmd --to pdf
quarto render docs/bathBidomain/bathBidomain_mms.qmd --to pdf
quarto render docs/leadField/leadField_mms.qmd --to pdf
```

The figures are committed; regenerate them with

```bash
python docs/monodomain/figures.py
python docs/eikonal/figures.py
python docs/bidomain/figures.py
python docs/bathBidomain/figures.py
python docs/leadField/figures.py
```

(`--draft` for a fast low-resolution pass, `--outdir DIR` to write elsewhere).
Mesh figures need a meshed case: `--mesh-case NAME=PATH` reads
`PATH/constant/polyMesh`; `--help` lists the names. Mesh a copy of the
tutorial outside the repository with only the meshing steps of its `Allrun`
(write `N n;` to `local/mesh`, then `blockMesh`, or `gmsh` with
`-setnumber lc 1/n -setnumber seed 1` and `gmshToFoam`). The committed mesh
figures use the hex meshes at `N = 8` and the tet meshes at element size
`1/5` of `monodomain/cube`, `monodomain/sphericalShell`,
`eikonal/cube`, `eikonal/sphericalShell`, `bidomain/cube` and
`bidomain/sphericalShell`; the lead-field mesh figures use the meshes of
`leadFieldECG` (`-problem slab|layered`) at `N = 10` and of
`leadFieldECG/sphericalShell` at `N = 8`, as made by their `Allrun`:

```bash
python docs/monodomain/figures.py --mesh-case fda_cube_hex=CUBE_HEX \
    --mesh-case fda_cube_tet=CUBE_TET --mesh-case shell_hex=SHELL_HEX \
    --mesh-case shell_tet=SHELL_TET
python docs/eikonal/figures.py --mesh-case cartesian_cube_hex=CUBE_HEX \
    --mesh-case cartesian_cube_tet=CUBE_TET --mesh-case shell_eikonal_hex=SHELL_HEX \
    --mesh-case shell_eikonal_tet=SHELL_TET
python docs/bidomain/figures.py --mesh-case fda_cube_hex=CUBE_HEX \
    --mesh-case fda_cube_tet=CUBE_TET --mesh-case shell_hex=SHELL_HEX \
    --mesh-case shell_tet=SHELL_TET
python docs/leadField/figures.py --mesh-case slab_hex=SLAB_HEX \
    --mesh-case slab_tet=SLAB_TET --mesh-case layered_hex=LAYERED_HEX \
    --mesh-case layered_tet=LAYERED_TET --mesh-case shell_hex=SHELL_HEX \
    --mesh-case shell_tet=SHELL_TET
```

A run without `--mesh-case` leaves the committed mesh figures in place.

## Tests

```bash
python -m pytest -m "not slow"
python -m pytest -m slow test_release.py
```

The slow test copies this repository without `.venv/` to a temporary
directory, builds a fresh environment from `requirements.txt`, runs every
generator with `--emit` and `--self-check` and renders the five documents.

## Creating a new manufactured solution

Start from `template_mms.py`, the smallest complete generator (symbolic
field, source derived as the residual, self-checks, `--emit`, no C++
header), and its test `test_template_mms.py`:

```bash
cp template_mms.py mycase_mms.py
cp test_template_mms.py test_mycase_mms.py
python mycase_mms.py --self-check
python mycase_mms.py --emit
python -m pytest test_mycase_mms.py
```

Edit every step marked `REPLACE`. The guide, from the choice of a field
whose boundary condition holds by construction to the cardiacFoam verifier,
parity entry and tutorial case, with the checklist of traps and the check
that catches each, is `docs/_common/creating.qmd`, printed as "Creating a new
manufactured solution" in every document.

## cardiacFoam outputs

The generators that own a C++ header take `--check PATH` and `--write PATH`.
The headers are those of a [cardiacFoam](https://github.com/solids4foam/cardiacFoam)
checkout, under `src/verificationModels/`; no other use needs these options.
`--write` runs every self-check first and writes nothing if one fails; a
relative path is taken against this directory; `--check` exits 1 on a
difference.

Set `CARDIACFOAM_ROOT` to the top directory of a cardiacFoam checkout to run the
tests marked `cardiacfoam`: the comparison of every header with its generator,
the comparison of the tutorial dictionaries with the generators and, where
OpenFOAM is installed, the parity tests that run cardiacFoam's compiled
evaluators from `tutorials/manufacturedSolutions/parity/` of that checkout.
Without the variable these tests are skipped and `python -m pytest` needs
Python only.

| generator | header (under `$CARDIACFOAM_ROOT/src/verificationModels/`) |
|---|---|
| `fda_monodomain_mms.py` | `monodomainVerification/manufacturedFDAReference.H` (generated regions) |
| `rotated_monodomain_mms.py` | `monodomainVerification/manufacturedAnisotropicMonodomainReference.H` (generated regions) |
| `pseudo_ecg_mms.py` | both headers above (generated regions) |
| `cartesian_eikonal_mms.py`, `eikonal_ecg_mms.py` | `eikonalVerification/manufacturedEikonalReference.H` (generated regions) |
| `shell_monodomain_mms.py` | `monodomainVerification/manufacturedShellMonodomainReference.H` |
| `fda_bidomain_mms.py` | `bidomainVerification/manufacturedFDABidomainReference.H` (generated regions) |
| `fda_bath_bidomain_mms.py` | `bathBidomainVerification/manufacturedFDABathBidomainReference.H` (generated regions) |
| `slab_leadfield_mms.py` | `ecgVerification/manufacturedLeadFieldECGReference.H` (generated regions) |
| `shell_bidomain_mms.py` | `bidomainVerification/manufacturedShellBidomainReference.H` |
| `shell_mms.py` | `ecgVerification/manufacturedShellLeadFieldECGReference.H` |
| `bath_shell_bidomain_mms.py` | `bathBidomainVerification/manufacturedShellBathBidomainReference.H` |
| `shell_eikonal_mms.py` | `eikonalVerification/manufacturedShellEikonalReference.H` |
| `radial_eikonal_mms.py` | `eikonalVerification/manufacturedRadialEikonalReference.H` (hand-written, no `--check` or `--write`; the generator tests its self-test samples) |

A generated region lies between `// BEGIN GENERATED <name>` and
`// END GENERATED <name>`; the rest of such a header is hand-written. The
shell headers are written whole. Each records the sympy version that produced
it, and `--check` compares text exactly, so it holds only for that version.

```bash
python fda_monodomain_mms.py --check $CARDIACFOAM_ROOT/src/verificationModels/monodomainVerification/manufacturedFDAReference.H
python fda_bidomain_mms.py --check $CARDIACFOAM_ROOT/src/verificationModels/bidomainVerification/manufacturedFDABidomainReference.H
python fda_bath_bidomain_mms.py --check $CARDIACFOAM_ROOT/src/verificationModels/bathBidomainVerification/manufacturedFDABathBidomainReference.H
python slab_leadfield_mms.py --check $CARDIACFOAM_ROOT/src/verificationModels/ecgVerification/manufacturedLeadFieldECGReference.H
CARDIACFOAM_ROOT=/path/to/cardiacFoam python -m pytest -m cardiacfoam
```

A parity test skips with "parity harness absent (cardiacFoam-only)" when the
harness or the OpenFOAM environment is missing. The harness evaluates the
compiled headers and the class `pvjContinuumReference` of cardiacFoam and
compares them with `reference/` (the radial eikonal field with
`reference/radial_eikonal.py`, the junction on a mesh with
`reference/pvj_continuum.py`).

## Sealed-shell generators

`shell_monodomain_mms.py`, `shell_bidomain_mms.py` and `shell_eikonal_mms.py`
build exact solutions on the heart shell `r1 < |x| < r2` whose two spheres are
sealed walls, with a full anisotropic conductivity whose fibre and sheet
rotate through the wall in a fixed frame, so the conductivity is oblique to
both walls.

| generator | problem | verifier |
|---|---|---|
| `shell_monodomain_mms.py` | monodomain, `n . G grad V = 0` on both spheres | `manufacturedShellMonodomainVerifier` |
| `shell_bidomain_mms.py` | heart-only bidomain, `phiI` and `phiE` each sealed by its own tensor | `manufacturedShellBidomainVerifier` |
| `shell_eikonal_mms.py` | eikonal activation time, `n . M grad psi = 0` on both spheres | `manufacturedShellEikonalVerifier` |

Every field is a polynomial, trigonometric or exponential function of x, y, z,
or a ratio with a positive denominator, so the formulas extend smoothly into
the band beyond each sphere where polyhedral mesh faces put cell and face
centres. A sealed field is `F = hhat + omega m`: `omega` vanishes on both
spheres and `m` blends the per-sphere corrections that make the conormal
derivative zero there exactly. The fibre frame is fixed and the fibre angle
varies with the radius: a fibre field tangent to a sphere would vanish
somewhere on it.

The fields, sources and conductivities of `shell_monodomain_mms.py`,
`shell_bidomain_mms.py` and `shell_eikonal_mms.py` are written out in the
"Sealed spherical shell" section of `docs/monodomain/monodomain_mms.pdf`,
`docs/bidomain/bidomain_mms.pdf` and `docs/eikonal/eikonal_mms.pdf`.

`shell_bidomain_mms.py`: `phiI = sqrt(1 + t) Fi`, `phiE = sqrt(1 + t) Fe`,
`Vm = phiI - phiE`, with intracellular `Gi` and extracellular `Ge` of unequal
eigenvalue ratios, so `Gi + Ge` is not proportional to `Gi`. `Fi` equals the
field of `shell_monodomain_mms.py`. The `phiE` equation carries the source
`sqrt(1 + t) (div(Gi grad Fi) + div(Ge grad Fe))`, whose integral over the
shell is zero. Its command line is that of `shell_monodomain_mms.py`:
`--emit`, `--self-check`, `--write PATH` and `--check PATH`.

`shell_eikonal_mms.py`: the sealed problem fixes `psi` up to a constant, so the
header carries the stimulus point and the radius `rPin` of the ball of pinned
cells.

Checks, run by all three before a header is written: sealing on both spheres
(30 digits), sources and gradients against finite differences, and positivity
of every denominator. The monodomain and bidomain generators also check the
richness of the tangential conormal flux on the walls and the positivity of
`g`. The bidomain generator also checks that its `Fi` equals the monodomain
field and that the `phiE` source integrates to zero (Gauss-Legendre
quadrature), that `Gi` and `Ge` share one frame with unequal eigenvalue
ratios, and that the `Vm` equation and the ionic rates hold symbolically. The
eikonal generator also locates every critical point of `psi`
(`--report` prints the table): on each sphere the Morse count (minima -
saddles + maxima) must be 2 and every point must be non-degenerate; the
source stays finite there, where the metric is not differentiable.

Each entry of `selfTestSamples` in a shell header holds a function index, a
parameter set (0 `defaultParams()`, 1 `alternateParams()`), the solution, the
zone, a component and the reference value; the verifier compares its compiled
functions against them at start-up.

```bash
python shell_bidomain_mms.py --write $CARDIACFOAM_ROOT/src/verificationModels/bidomainVerification/manufacturedShellBidomainReference.H
python -m pytest test_shell_bidomain_mms.py
```

## Transmission-shell generator

`shell_mms.py` builds the exact transmission solution of a heart shell
`0.5 < |x| < 1` between the bath ball `bloodPool` and the outer bath: `phiE`
and the extracellular current are continuous and `n . Gi grad phiI = 0` on
both spheres, with rotated full heart tensors and a spatially varying bath
conductivity. Each zone formula extends smoothly across the spheres. Its
header serves `manufacturedShellLeadFieldECGVerifier` (case
`leadFieldECG/sphericalShell`). Its fields, sources and conductivities
are written out in the "Curved conductor" section of
`docs/leadField/leadField_mms.pdf`; the geometry, the tensors and the smooth
fields are the shared fragments of the sealed shells, and the self-checks
assert that they are the same. Checks: `python -m pytest test_shell_mms.py`;
`--emit`, `--self-check`, `--check` and `--write` as for the other shell
generators; it emits no NumPy module.
