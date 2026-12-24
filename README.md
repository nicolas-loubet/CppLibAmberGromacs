# CppLibAmberGromacs
Library for handling AMBER, GROMACS and LAMMPS molecular dynamics files.

### Version: 2.4.1

## Authors

- Ezequiel Cuenca
- Nicolás Loubet

## Folder Structure

- `files`: Contains example files for AMBER, GROMACS and LAMMPS.

- `cppambergromacs`: Contains the .hpp files and related components for studying molecular dynamics. Refer to the figure in the `files` folder to understand the class hierarchy and relationships.

- `tests`: Contains .cpp files used for testing specific functionalities.

## Optional commands:

- NOHUP: Changes the visualization of progress bar to a normal text with line-break.

- CONSOLE_WIDTH: Controls the max length of the progress bar

- USE_FAST_READER: Uses a faster, lighter PDB coordinate reader that reads molecules sequentially. Assumes the PDB is perfectly ordered and each ATOM...TER block maps exactly to one molecule in topology order. Use only if your PDB was generated cleanly by AMBER. Default (without this flag) uses a slower but more flexible reader that handles PDBs where molecules are split across multiple residues.

- USE_VECTOR_TOPOLOGY: Stores per-molecule atom data as `vector` instead of `map` during topology reading. Dramatically reduces RAM usage for large systems. Incompatible with LAMMPS (enabling this flag excludes the LAMMPS reader from the build).

- USE_TRICLINIC_PBC (alias: USE_TRUNCATED_OCTAHEDRON): Periodic boundary conditions for general triclinic boxes (truncated octahedron, rhombic dodecahedron, any `a != b != c` with arbitrary angles) instead of orthorhombic boxes only. See the section below. Without this flag everything behaves exactly as before.

## AMBER NetCDF trajectories

Frames are read directly from the trajectory (classic or 64-bit offset NetCDF; NetCDF-4/HDF5 is not supported; no external library needed):

```cpp
TopolInfo topol= ReaderFactory::createTopologyReader(ReaderFactory::ProgramFormat::AMBER_NETCDF)->readTopology("topology.top");
CoordinateReader* reader= ReaderFactory::createCoordinateReader(ReaderFactory::ProgramFormat::AMBER_NETCDF);
reader->setFrame(999); // 0-based: frame 1000 in cpptraj
ConfigurationBulk conf(reader, "prod.mdcrd", topol);
```

`AmberNetCDFCoordinateReader::countFrames(file)` gives the number of frames. Non-orthorhombic boxes require `USE_TRICLINIC_PBC`.

## Rotated coordinates (aligned trajectories)

PDB and DCD files do not store the rotation applied by an alignment. If you have the same frame without it:

```cpp
ConfigurationBulk conf(reader, "aligned.pdb", topology);
ConfigurationBulk ref (reader, "original.pdb", topology);
conf.setRotationFrom(ref); // ref is not needed afterwards
```

`conf` keeps its coordinates; PBC distances, neighbours and the lipid order parameter take the rotation into account.
It throws `std::runtime_error` if the systems differ, the boxes differ, or the molecules do not match the reference
(for instance, if they were re-imaged after rotating).

## Triclinic periodic boxes (`USE_TRICLINIC_PBC`)

Compile with `-DUSE_TRICLINIC_PBC` (or `#define USE_TRICLINIC_PBC` before including the main header) to handle non-orthorhombic boxes, such as the truncated octahedron (the Wigner-Seitz cell of a BCC lattice) used by AMBER, GROMACS and OpenMM for solvated systems. The minimum image convention is exact for any box: `distancePBC`, `squaredDistancePBC` and `displacementPBC` return the distance to the nearest periodic image.

### The box: `PBCBox`

The periodic box is passed around as a `PBCBox`. Without the flag it is just an alias of `Vector` (the three box lengths), so existing code is unaffected. With the flag it is a struct that keeps the box vectors in lower-triangular form (the convention of PDB, GROMACS, LAMMPS and OpenMM): `a=(ax,0,0)`, `b=(bx,by,0)`, `c=(cx,cy,cz)`, in the same units as the coordinates (Å).

```cpp
PBCBox box = PBCBox::fromAngles(95.981, 95.981, 95.981, 109.47, 109.47, 109.47);  // lengths and angles in degrees (PDB CRYST1)
PBCBox box2 = PBCBox::fromLowerTriangular(ax, bx, by, cx, cy, cz);                // box matrix (GROMACS .gro, LAMMPS tilts)
PBCBox ortho = Vector(10, 13, 8);                                                 // orthorhombic: a Vector converts implicitly
Real d = distancePBC(posA, posB, box);
```

- `box.x`, `box.y`, `box.z` are the lengths |a|, |b|, |c|. For a non-orthorhombic box `box.z` is **not** the box height (the height is `box.cz`).
- `box.volumeBox()` is the volume of the unit cell. `box.isOrthorhombic()` tells if the angles are all 90 degrees. A `PBCBox` converts back to a `Vector` with the three lengths (the angles are lost).
- For a truncated octahedron, `a=b=c=d` is the distance between periodic images (what AMBER writes in `CRYST1`), the cubic edge of the BCC cell is `L = 2d/sqrt(3)`, the volume is `0.7698 d^3` and the inscribed radius is `d/2`.
- Build the box once per configuration and pass it by reference (`Configuration::getBounds()` returns a `const PBCBox&`): its derived data is computed at construction.
- The `fromAngles`/`fromLowerTriangular` factories throw `std::invalid_argument` for boxes that are not valid.

### What is read from each format

| Reader | Box source (with the flag) |
|---|---|
| AMBER (PDB) | `CRYST1`: a, b, c, alpha, beta, gamma. Missing angles mean 90 degrees. AMBER writes the truncated octahedron angle rounded to two decimals (109.47); within that rounding it is restored to AMBER's own value, 109.471219 |
| OpenMM (`system.xml`) | `<PeriodicBoxVectors>` (nm to Å). OpenMM keeps the vectors in reduced form; vectors that are not in that form raise a `runtime_error` |
| OpenMM (`.dcd`) | Unit cell of each frame. The angles are cosines for CHARMM/NAMD/OpenMM and degrees for other writers; if the three values lie in [-1, 1] they are taken as cosines |
| GROMACS, LAMMPS | **Only the three lengths are read (orthorhombic box). Triclinic GROMACS and LAMMPS files are not supported yet** |

Each frame uses its own box (for example, with NPT the box of a PDB frame differs from the initial box stored in the topology).

### Limits and performance

- The minimum image convention is only valid for cutoffs up to the inscribed radius of the box, `sqrt(box.r_in2)` (`d/2` for the truncated octahedron). If a cutoff is larger, a warning is printed to `stderr` once per process.
- Three exact kernels are selected when the box is built: the plain formula for orthorhombic boxes; a branch-free kernel for body-centered orthorhombic lattices (BCC, truncated octahedron, rhombic dodecahedron, and BCC with `a != b != c`); and a general descent for any other triclinic box. The fast kernel assumes orthogonality of the lattice axes up to 1e-6 (a lattice error of about 1e-6 times the box size).
- Compile with `-O3 -march=native` (at least `-msse4.1`) when using this flag. On a 20 000-molecule truncated octahedron the neighbor searches cost about 1.1-1.2 times the orthorhombic ones with `-O3 -march=native`, and between 1.6 and 2.5 times with a generic `-O2` (measured scanning all molecules against one center, the access pattern of `findNearby` and `getInteractionsPerSite`).

### Tests

```
g++ -std=c++17 -O2 -DUSE_TRICLINIC_PBC tests/TestAll.cpp -o tests_triclinic && ./tests_triclinic
```

Tests that use real systems are hidden by default (tag `[RealData]`) and read their files from environment variables: `CPPAG_AMBER_TO_DIR` (directory with `conf-1.pdb` and `topology.prmtop`) and `CPPAG_OPENMM_PDB`, `CPPAG_OPENMM_XML`, `CPPAG_OPENMM_DCD`. Run them with `./tests_triclinic "[RealData]"`; they are skipped if the variables are not set.
