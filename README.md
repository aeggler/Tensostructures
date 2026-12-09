# Designing with Tension: Nearly-Developable Patch Layouts

Code of the paper:

> Anna Maria Eggler, Nico Pietroni, Pengbin Tang, Michal Piovarci, Bernd Bickel.
> **Designing with Tension: Nearly-Developable Patch Layouts.**
> *SIGGRAPH Asia 2025 Conference Papers*, ACM, December 2025.
> [DOI 10.1145/3757377.3763941](https://doi.org/10.1145/3757377.3763941)

![teaser](images/teaser.jpg)

Starting from a triangle mesh, the method decomposes the surface into patches
whose tensile membrane (a minimal surface held by a small set of anchors)
stays close to the target shape and is nearly developable, so that every
patch can be cut from a flat sheet. Optionally, poles and ropes that hold the
anchors are computed.

> **Note.** This is an improved version of the code used for the paper (ported
> to the current TracingFieldLib and its `MeshPatchDecomposition`, with bug
> fixes, symmetric membranes, warm start and multithreading of the membrane
> solves, a robust flattening and a reworked interface). The results can
> therefore differ from the ones shown in the paper.

```bibtex
@inproceedings{10.1145/3757377.3763941,
  author    = {Eggler, Anna Maria and Pietroni, Nico and Tang, Pengbin and Piovarci, Michal and Bickel, Bernd},
  title     = {Designing with Tension: Nearly-Developable Patch Layouts},
  booktitle = {Proceedings of the SIGGRAPH Asia 2025 Conference Papers},
  publisher = {Association for Computing Machinery},
  address   = {New York, NY, USA},
  pages     = {1--11},
  year      = {2025},
  doi       = {10.1145/3757377.3763941}
}
```

## Repository

| Folder / file | What it is |
|---|---|
| `main.cpp` | the application: interface, batch pipeline, save |
| `tenso_structures/` | membrane solver (`minimal_surface_curvatureAligned.h`, `membrane_solver.h`), decomposition condition (`tensostructure_decomposition_conditions.h`), developable simulation (`PBD.h`, `PBD.cpp`), ropes (`BoundaryRopesOpt.h`), remeshing, console log |
| `svg_exporter.h` | export of the flattened patches |
| `test_data/` | example meshes |
| `images/` | images of this README (`teaser.jpg`) |

## Build

Dependencies:

- [TracingFieldLib](https://github.com/nicopietroni) (header only), with its
  `external_lib` (Eigen, libigl);
- [Gurobi](https://www.gurobi.com) (C++ interface; an academic license is
  free);
- [Dear ImGui](https://github.com/ocornut/imgui) sources;
- GLFW and GLEW installed (macOS: `brew install glfw glew`);
- a C++20 compiler and CMake ≥ 3.5.

Expected folder layout (the paths are relative):

```
00_GeoProjects/
├── TracingFieldLib/
│   ├── include/
│   └── external_lib/ (eigen-3.4.0, libigl)
└── Tensostructures/          <- this repository
```

Gurobi is found automatically in `/Library/gurobi<version>/macos_universal2`
(the most recent version); otherwise pass `-DGUROBI_HOME=<path>`. The ImGui
folder defaults to `~/imgui`; pass `-DIMGUI_DIR=<path>` to change it (and
`-DTRACEFIELD_ROOT=<path>` if TracingFieldLib is not a sibling folder).

```
mkdir build && cd build
cmake ..
make -j
```

Release with `-O3 -march=native` by default; with `CMAKE_BUILD_TYPE=Debug`
add `-DENABLE_SANITIZERS=ON` for the address / undefined behaviour sanitizers.

## Usage

```
./tenso_structures mesh.obj [mesh.field] [mesh.patch]
```

- `mesh.obj`: the input triangle mesh;
- `mesh.field` / `mesh.ffield`: optional cross field; without it the field is
  computed from the curvature;
- `mesh.patch`: optional patch layout (for example one saved before).

### Pipeline (*BATCH PROCESS*)

1. with symmetry: the mesh is cut on the plane x = 0 and only one half is
   processed;
2. cross field from the curvature, smoothed;
3. decomposition: paths traced along the field split the mesh into patches;
   at each step the tensile membrane of the whole layout is solved (anchors
   on a coarse remesh, then the positions on the full mesh) together with
   its developable simulation, and a patch is accepted when the membrane is
   within the maximum error from the target (and, optionally, its
   flattening stretches less than the maximum); then the unnecessary paths
   are removed;
4. with symmetry: the two halves are reassembled, the anchors are mirrored
   and the membrane positions are solved on the whole mesh (symmetric
   result);
5. tangential relaxation of the triangles of the membrane (same shape);
6. developable simulation and flattening of the patches.

The console shows a short progress (one line per membrane solve); the full
log goes to `tenso_log.txt` and the Gurobi log to `minimalsurf.log`.

### Interface

**Conditions**

- *Sides*: minimum and maximum number of sides of a patch.
- *Singularities*: *Match Singularity Values* (the singularities of the field
  must match the ones of the layout).
- *Tensile Structure*: *Use*, *Max Error* (distance of the membrane from the
  target, fraction of the bounding box diagonal), *Check Distortion* with
  *Max Stretch* (maximum relative stretch of the flattening).
  - *Advanced Membrane*: fixed border corners, quadratic constraints, solution
    gap, subsampling, remeshing, smoothing, distortion weight and maximum,
    relaxation of the triangles.
  - *Advanced Anchors*: minimum and maximum number of anchors, weight.
  - *Advanced Developability*: iterations and substeps of the simulation,
    maximum stretch.

**Tools**

- Results: Hausdorff error (max / average), seam length, warning when the
  membrane is not solved.
- *BATCH PROCESS* with *Symmetry* (plane x = 0).
- *Decomposition*: *Relax Paths*, *Split When Remove*, *Final Smooth
  Passes*. *Advanced*: *Samples* (tracing candidates), *Dyn Smooth Steps*
  (smoothing around each added path), field *Smoothness* and *Align Border*.
- *Ropes*: *Max Poles*, *Connection Penalty*, *Max Height* (relative to the
  height of the tent), *Max Force Per Rope*, *Compute Ropes*. *Advanced*:
  *Symmetric* (computed on the half and mirrored), *From Above* (ropes from
  the top of the poles down to the anchors), *Central Pole*, stop criteria of
  the optimization (*Stop Gap*, *Stall Gap*, *Stall Time*).
- *Save*: *SAVE ALL*.
- *Debug*: *Save Steps* (mesh and membrane of each decomposition step),
  *Verbose Console* (the full log on the console).

**Render**

- shading, coloring (constant, error, distortion), original and solved mesh,
  boundaries, field and singularities, ground, UV, symmetry plane.

### Output (*SAVE ALL*)

In the folder `<mesh>` next to the input:

| File | Content |
|---|---|
| `<mesh>_target.obj`, `_target.field`, `_target.patch` | mesh, field and patch layout |
| `<mesh>_target_half.obj`, `.field`, `.patch` | the same on the half (with symmetry) |
| `<mesh><i>_tens3D.obj`, `<mesh><i>_tensUV.obj` | each membrane patch in 3D and flattened |
| `<mesh>_layout.svg` | flattened patches |
| `<mesh>_ground.obj`, `_lamp.obj`, `_rope.obj`, `_anchor.obj` | scene: ground, poles, ropes, anchors |
| `<mesh>_stats.txt` | statistics of the result |

## License

Non-commercial license, see [LICENSE](LICENSE). For commercial licensing
contact Anna Maria Eggler (annamaria.eggler@inf.ethz.ch) or Nico Pietroni
(nico.pietroni@gmail.com).
