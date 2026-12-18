# IARM-GeoGridInterface

**IARM**: Interface for Axial Rotor Meshing.

IARM-GeoGridInterface generates block-structured hexahedral meshes of axial
rotors (fans, turbines) for CFD. From a set of 2D blade sections it writes a
[Gmsh](https://gmsh.info) `.geo` script for one blade passage, meshes it with
gmsh and assembles the full annulus (all blades) as a VTK file with tagged
boundaries.

Main features:

- transfinite (structured) hexahedral mesh, O-grid around the blade with
  boundary-layer grading, wake refinement;
- optional tip gap between the blade tip and the casing;
- periodic passage rotated and merged into the full rotor (`Nb` blades);
- tagged boundaries: inlet, outlet, blade, case, hub, periodic surfaces.

## Requirements

- Linux (macOS should also work, with gmsh from Homebrew)
- a C++17 compiler (GCC >= 8 or Clang >= 7)
- CMake >= 3.10
- the `gmsh` executable (tested with gmsh 4.12 and 4.13). Only the
  command-line program is used, the gmsh library/SDK is not needed.

## Installation

### Quick install (Ubuntu / Debian / Fedora)

```bash
git clone https://github.com/DIMA-SEAFM-Lab/IARM-GeoGridInterface.git
cd IARM-GeoGridInterface
./install.sh --deps --test
```

`--deps` installs the compiler, CMake and gmsh with the system package manager
(it asks for your sudo password), then the code is built in `build/` and the
quick test is run. Other options:

```bash
./install.sh                          # build only (dependencies already installed)
./install.sh --prefix "$HOME/.local"  # also install IARM_TurbGrid in ~/.local/bin
./install.sh --debug                  # debug build
./install.sh --help
```

### Manual build

```bash
sudo apt install build-essential cmake gmsh      # Debian/Ubuntu
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
# optional: cmake --install build --prefix "$HOME/.local"
```

The executable is `build/IARM_TurbGrid`.

If your distribution does not package gmsh, download the binary from
<https://gmsh.info/#Download> and either put it in your `PATH` or set
`gmsh_executable = /path/to/gmsh` in the case configuration file.

## Usage

```bash
mkdir run && cd run
IARM_TurbGrid /path/to/case/config.txt
```

- The case directory is the directory that contains `config.txt` (it can be
  changed with the `path_for_run` key). The blade sections are read from
  `<case>/Airfoils/sections/`.
- All output files are written in the **current directory**.

### Input files

```
<case>/
├── config.txt
└── Airfoils/
    └── sections/
        ├── sections_summary.csv
        ├── section_0.csv          (hub)
        ├── section_1.csv
        └── ...                    (one file per row of sections_summary.csv)
```

`sections_summary.csv` has a header line and one row per blade section, from
hub to tip:

| Column | Meaning |
| --- | --- |
| `Leading Edge Rot axis` | leading-edge position along the rotation axis [mm] |
| `Leading Edge edgewise axis` | leading-edge position along the edgewise axis [mm] |
| `Radius` | radius of the section [mm] |
| `Scale Factor` | 1 / chord [1/mm] |
| `Angle` | stagger angle [deg] |

`section_<i>.csv` contains the normalised airfoil coordinates of section `i`
(header `X,Y`, chord = 1), starting at the trailing edge, going along one side
to the leading edge and back to the trailing edge on the other side. The
points are resampled with splines, so their number and spacing are free.

All mesh sizes in `config.txt` are non-dimensional, scaled by the chord of the
hub section.

### Configuration file

`key = value` lines; `%` and `//` start a comment, a trailing `;` and quotes
around strings are accepted. Unknown keys are reported as warnings. See
`tutorials/01_fan_rotor/config.txt` for a commented example.

| Key | Default | Description |
| --- | --- | --- |
| `path_for_run` | config directory | case directory (relative paths are relative to the config file) |
| `mesh_file_name` | `Rotor` | base name of the output files |
| `gmsh_executable` | `gmsh` | gmsh program (name in `PATH` or full path) |
| `offset_distance` | 0.025 | distance of the O-grid offset curve from the blade |
| `shift_inlet_outlet` | 1 | shift of the inlet/outlet boundaries |
| `N_points_inlet` | 20 | points on the inlet/outlet connectors |
| `LETE_2_farField` | 25 | points between LE/TE and the far field |
| `N_points_far_out` | 15 | points in the far-field blocks |
| `NpointsVertical` | 15 | points across the O-grid (blade to offset curve) |
| `NpointsTE` | 7 | points on the trailing edge |
| `NpointsRadial` | 7 | points along the radius between two sections |
| `dx_airfoil` | 0.01 | target cell size on the blade |
| `dx_wake` | 0.005 | target cell size in the wake |
| `wake_length` | 0.025 | length of the refined wake block |
| `firstLayerThickness_y` | 0.0005 | first-cell height at the blade wall |
| `firstLayerThickness_TE` / `_LE` | 0.002 | first-cell size at trailing / leading edge |
| `firstLayerThickness_wake` | 0.002 | first-cell size in the wake |
| `firstLayerThickness_farfield` | 0.005 | first-cell size towards the far field |
| `h` | 0.6 | height of the domain (relative to the chord) |
| `Nb` | required | number of blades (>= 2) |
| `NzoneTotal` | 3 | number of radial sections used to build the blade (>= 3) |
| `full_3D` | 1 | 1 = full 3D rotor, 0 = only the `.geo` of the hub section |
| `tip_gap` | 0 | 1 = add a tip gap between blade and casing |
| `tip_gap_height` | 0 | tip gap height |
| `hub_BL` | 0.1 | thickness of the boundary-layer zone at hub and tip |
| `relaxation_of_factor_outline` | 1.0 | relaxes the grading of the LE-inlet and TE-outlet connectors |

### Output files

| File | Content |
| --- | --- |
| `Rotor.geo` | gmsh script of one blade passage (can be opened in the gmsh GUI) |
| `Rotor.vtk` | 3D mesh of one passage, as written by gmsh |
| `Rotor_z.vtk` | same passage, with the points mapped onto the cylindrical hub/casing |
| `Rotor_full.vtk` | full rotor (all `Nb` passages), periodic nodes merged |

`Rotor_full.vtk` is an ASCII legacy VTK unstructured grid (hexahedra and
boundary quads) with the cell tags in `CellEntityIds`:

| Tag | Boundary |
| --- | --- |
| 1001 | inlet |
| 1002 | outlet |
| 1003 | blade |
| 1004 | case (shroud) |
| 1005 | hub |
| 2001 | fluid volume |

The periodic surfaces (1006, 1007) exist only in `Rotor.vtk`: they disappear
when the passages are merged. The mesh can be inspected with ParaView.

## Tutorials and tests

| Case | Description | Run time |
| --- | --- | --- |
| `tutorials/01_fan_rotor` | 9-blade fan with tip gap, about 2.7 M nodes | ~3 min |
| `tutorials/02_fan_coarse_no_tip_gap` | same blade, coarse mesh, no tip gap | ~2 min |
| `tutorials/03_rotor_8_blades` | 8-blade rotor with tip gap, coarse mesh, about 0.47 M nodes | ~3 min |

Run a tutorial:

```bash
mkdir -p run01 && cd run01
../build/IARM_TurbGrid ../tutorials/01_fan_rotor/config.txt
```

Run the regression tests (they check that the mesh is produced with the
expected number of points and cells):

```bash
./tutorials/run_tests.sh          # quick test (tutorial 02)
./tutorials/run_tests.sh --all    # all tutorials
```

Most of the run time is spent by gmsh reading the OpenCASCADE geometry of the
`.geo` file; the meshing itself takes a few seconds.

## Known limitations

- Some block-splitting indices on the airfoil (maximum thickness position,
  leading-edge blocks) are fixed values tuned on the tutorial blades; very
  different airfoils may need adjusting them in `generate_mesh_2D.cpp`
  (a warning is printed at run time).
- `IARM_AirfoilGrid` (2D airfoil grids, CMake option `IARM_BUILD_AIRFOIL_GRID`)
  is a placeholder and is not implemented yet.

## Source layout

```
src/main.cpp                       command-line entry point
src/turbo_grid_interface.cpp       driver: sections -> .geo -> gmsh -> full rotor VTK
src/parameters.cpp                 config file reader
src/sections.cpp                   reading and radial interpolation of the blade sections
src/generate_mesh_2D*.cpp          2D block-structured mesh of one section (blade and tip-gap sections)
src/build_volumes.cpp              volumes between two consecutive sections
```

## License

MIT, see [LICENSE](LICENSE).

## Citation

If you use this code in your research, please cite the paper that presents the
method:

> Barnabei, Valerio Francesco, Alessio Castorrini, Franco Rispoli, Giovanni
> Delibra, Alessandro Corsini, and Johan van der Spuy. 2026. "Space–Time
> Variational Multiscale Method for High-Fidelity Simulation of Low-Speed Axial
> Fans." *Journal of Engineering for Gas Turbines and Power*: e70047.
> <https://doi.org/10.1002/jegt.70047>

and the software itself (this repository, see [CITATION.cff](CITATION.cff)).

Authors: Alessio Castorrini and Valerio Barnabei, Sapienza University of Rome.

## Acknowledgements

The preparation of this repository, the debugging of the code and the
documentation (README) were supported by Claude (Opus 5.5), an AI model by
Anthropic.
