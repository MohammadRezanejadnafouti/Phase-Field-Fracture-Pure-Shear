# Phase-Field Fracture of a Single-Edge Notched Specimen in Pure Shear

**FEniCSx implementation | Adaptive mesh refinement (AMR)**

An independent numerical implementation of the single-edge notched pure shear benchmark presented by Miehe, Hofacker, and Welschinger (2010). Four adaptive triangular-mesh simulations investigate two phase-field length scales and two viscosity coefficients. This compact GitHub edition includes the original solver scripts, mesh inputs, load–displacement histories, run logs, comparison figures, and crack/mesh snapshots extracted from the original phase-field time series.

The solver is implemented directly in FEniCSx and UFL, without the PhaseFieldX solver library. This is a numerical benchmark comparison, not an experimental validation. No fixed-mesh shear runs are included.

## 1. Benchmark problem

A 1 mm × 1 mm square specimen contains an approximately 0.5 mm long notch from the left edge toward the specimen center. The top edge is displaced horizontally while the bottom edge is fixed. The vertical displacement is constrained on all four exterior edges. The code locates the boundaries from the centered geometry, as follows:

| Boundary | Horizontal displacement | Vertical displacement |
|---|---|---|
| Top ($y=0.5$ mm) | $u_x=\bar{u}$ | $u_y=0$ |
| Bottom ($y=-0.5$ mm) | $u_x=0$ | $u_y=0$ |
| Left and right sides ($x=\pm0.5$ mm) | Free, except at top and bottom corners | $u_y=0$ |
| Notch faces | Natural mechanical conditions (subject to prescribed boundary intersections) | Natural mechanical conditions (subject to prescribed boundary intersections) |

The phase field $d$ is initialized to zero; the notch is explicitly represented by the mesh geometry. No essential phase-field boundary conditions are prescribed.

### Parameters

| Parameter | Value |
|---|---:|
| First Lamé parameter, $\lambda$ | 121.15 kN/mm² |
| Shear modulus, $\mu$ | 80.77 kN/mm² |
| Critical fracture energy, $G_c$ | 0.0027 kN/mm |
| Length scale, $\ell$ | 0.0150 or 0.0075 mm |
| Viscosity coefficient, $\eta$ | 0 or $10^{-6}$ kN·s/mm² (nominal benchmark units) |
| Residual stiffness, $k$ | $10^{-8}$ |
| Body force | Zero |
| Initial mesh | 1,936 triangular cells, 1,029 nodes |
| AMR target cell size | 0.002 mm |

## 2. Governing equations

The displacement vector is $\mathbf{u}$, the infinitesimal strain tensor is $\boldsymbol{\varepsilon}$, and the stress tensor is $\boldsymbol{\sigma}$. The scalar phase-field convention is $d=0$ for intact material and $d=1$ for fully fractured material.

$$
\boldsymbol{\varepsilon}(\mathbf{u})
=\frac{1}{2}\left(\boldsymbol{\nabla}\mathbf{u}+
(\boldsymbol{\nabla}\mathbf{u})^T\right).
$$

The elastic energy is decomposed into tensile and compressive contributions using the positive and negative parts of the principal strains:

$$
\psi^\pm(\boldsymbol{\varepsilon})
=\frac{\lambda}{2}\left\langle\mathrm{tr}(\boldsymbol{\varepsilon})\right\rangle_\pm^2
+\mu\sum_{i=1}^2\langle\varepsilon_i\rangle_\pm^2,
\qquad
\langle a\rangle_\pm=\frac{a\pm |a|}{2}.
$$

Here, $\varepsilon_i$ is a scalar principal strain. The implementation calculates the two principal strains analytically with a small regularization under the square root. Only the tensile energy is degraded:

$$
g(d)=(1-d)^2+k,
\qquad
\psi_{\mathrm{el}}(\boldsymbol{\varepsilon},d)
=g(d)\psi^+(\boldsymbol{\varepsilon})+\psi^-(\boldsymbol{\varepsilon}).
$$

The mechanical equilibrium equations are

$$
\boldsymbol{\sigma}=\frac{\partial\psi_{\mathrm{el}}}{\partial\boldsymbol{\varepsilon}},
\qquad
\boldsymbol{\nabla}\cdot\boldsymbol{\sigma}+\mathbf{b}=\mathbf{0}.
$$

The AT2 crack-surface density and history update are

$$
\gamma_\ell(d,\boldsymbol{\nabla}d)=
\frac{d^2}{2\ell}+\frac{\ell}{2}\boldsymbol{\nabla}d\cdot\boldsymbol{\nabla}d,
$$

$$
H_n=\mathcal{P}_{\mathrm{DG0}}\left[
\max\left(H_{n-1},\psi^+(\boldsymbol{\varepsilon}(\mathbf{u}_{n-1}))\right)
\right].
$$

The history expression is evaluated using the previous displacement field and projected onto the discontinuous piecewise-constant space.

The linear phase-field weak form is: find $d_n$ such that for every scalar test function $q$,

$$
\begin{aligned}
\int_\Omega\left[
G_c\ell\,\boldsymbol{\nabla}q\cdot\boldsymbol{\nabla}d_n
+\left(\frac{G_c}{\ell}+2H_n+\frac{\eta}{\tau}\right)q\,d_n
\right]d\Omega
&=\int_\Omega\left[2H_n+\frac{\eta}{\tau}d_{n-1}\right]q\,d\Omega.
\end{aligned}
$$

The original scripts set the viscosity denominator $\tau$ numerically equal to the horizontal displacement increment. This is a pseudo-time convention and not an independently imposed physical loading-rate law. The viscosity term vanishes when $\eta=0$.

### Discretization and solution strategy

- Continuous first-order vector Lagrange space for $\mathbf{u}$.
- Continuous first-order scalar Lagrange space for $d$.
- Discontinuous zero-order (DG0) space for $H$.
- A linear history projection, a linear phase-field solve, then a nonlinear mechanical solve.
- PETSc SNES Newton solver for mechanics with UFL automatic differentiation; PETSc LU/MUMPS for the linear subproblems.
- The reaction is the absolute value of the sum of the assembled horizontal reaction entries at the prescribed top-edge displacement DOFs.

## 3. Loading protocol and case matrix

All four runs use a constant horizontal displacement increment of $10^{-5}$ mm. The maximum prescribed displacement depends on the length scale, following the archived simulations.

| $\ell$ (mm) | $\eta$ | Load steps | Final horizontal displacement (mm) |
|---|---:|---:|---:|
| 0.0150 | 0 | 1,340 | 0.0134 |
| 0.0150 | $10^{-6}$ | 1,340 | 0.0134 |
| 0.0075 | 0 | 1,480 | 0.0148 |
| 0.0075 | $10^{-6}$ | 1,480 | 0.0148 |

All four cases begin with the same original 1,936-cell mesh. The phase-field output is saved every 50 increments and at the final increment.

## 4. Adaptive mesh refinement

The implemented indicator uses the nonnegative history increment $\Delta H_K$, tensile energy $\psi_K^+$ interpolated to DG0, and phase field $d_K$ interpolated to DG0. The maxima are computed globally over MPI ranks. The cell marking rule implemented in the supplied shear scripts is

$$
\begin{aligned}
M_K={}&\left[
\left(\Delta H_K>0.50\max\Delta H\right)
\land\left(\psi_K^+>0.80\max\psi^+\right)
\;\lor\;(d_K>0.50)
\right]\\
&\land\left(h_K>0.002\,(1+10^{-12})\;\mathrm{mm}\right).
\end{aligned}
$$

The relative history and energy tests are enabled only if their global maxima are positive. The DG0 indicators use interpolation rather than an explicit cell-average quadrature. **There is no upper damage threshold in the active shear marking rule**; damaged crack-wake cells can remain candidates until the cell-size criterion is satisfied. This is distinct from the upper damage threshold used in the companion tension implementation.

For each prescribed displacement:

1. Solve the history projection, phase field, and displacement sequentially.
2. Mark eligible cells and refine their incident edges using DOLFINx triangular-mesh refinement.
3. Recreate finite element spaces and transfer both current and previous fields with nonmatching-mesh interpolation.
4. Rebuild the material constants, geometry-based boundary conditions, and variational problems.
5. Re-solve at the same prescribed displacement until no eligible marked cells remain.
6. Evaluate the horizontal reaction, record the result, and advance the displacement.

The repeated within-step solves are driven by the refinement criterion, not a general alternating-minimization residual convergence test.

## 5. Load–displacement response

The two original comparison plots are reproduced without modification. Both compare the two simulated viscosities against the Miehe reference curve labeled $\eta=0$. The reference coordinates were not supplied, so these figures support a visual numerical benchmark comparison rather than a quantitative error against the paper.

### Length scale: 0.0150 mm

![AMR shear response for ell 0.0150](figures/amr_shear_ell_00150_load_displacement.png)

### Length scale: 0.0075 mm

![AMR shear response for ell 0.0075](figures/amr_shear_ell_00075_load_displacement.png)

### Peak-load comparison

The values below are computed from every load step in the original CSV files (not estimated from images).

| $\ell$ (mm) | $\eta$ | Peak load (kN) | Displacement at peak (mm) | Final load (kN) |
|---|---:|---:|---:|---:|
| 0.0150 | 0 | 0.531033 | 0.008710 | 0.328442 |
| 0.0150 | $10^{-6}$ | 0.532596 | 0.009830 | 0.340789 |
| 0.0075 | 0 | 0.573639 | 0.010440 | 0.386038 |
| 0.0075 | $10^{-6}$ | 0.575026 | 0.010570 | 0.391337 |

Relative to the inviscid case, the viscous peak is approximately 0.294% higher for $\ell=0.0150$ mm and 0.242% higher for $\ell=0.0075$ mm. The smaller length scale has a higher peak load in the recorded shear runs. The curves show a descending post-peak response rather than the abrupt collapse seen in the companion tension simulations. These observations are for the given meshes, loading increments, and constitutive implementation; they do not establish mesh convergence or a physically calibrated rate dependence.

## 6. Crack propagation and adaptive mesh evolution

The following six states were extracted directly from the original nodal phase-field and triangular-mesh datasets at the exact displacement values specified for Fig. 10 of Miehe et al. (2010), using $\eta=10^{-6}$. The upper row shows the scalar phase field, and the lower row shows the corresponding undeformed mesh connectivity. A shared color interval [0, 1] is used; minor out-of-range nodal values are saturated only in the visualization.

### Length scale: 0.0150 mm

Displacements: 0.0090, 0.0110, and 0.0134 mm.

![Crack propagation and AMR for ell 0.0150](figures/amr_shear_ell_00150_eta_1e-6_snapshots.png)

### Length scale: 0.0075 mm

Displacements: 0.0090, 0.0110, and 0.0148 mm.

![Crack propagation and AMR for ell 0.0075](figures/amr_shear_ell_00075_eta_1e-6_snapshots.png)

In both cases the crack curves downward and toward the right from the notch tip. Local refinement tracks the evolving fracture region. The smaller length scale has a narrower visibly damaged band at the late snapshot. The final prescribed displacements differ; the late snapshots are not a same-displacement comparison.

### Mesh sizes at the extracted states ($\eta=10^{-6}$)

| $\ell$ (mm) | Horizontal displacement (mm) | Triangular cells | Nodes |
|---|---:|---:|---:|
| 0.0150 | 0.0090 | 4,699 | 2,417 |
| 0.0150 | 0.0110 | 24,305 | 12,220 |
| 0.0150 | 0.0134 | 67,979 | 34,060 |
| 0.0075 | 0.0090 | 2,606 | 1,368 |
| 0.0075 | 0.0110 | 9,386 | 4,758 |
| 0.0075 | 0.0148 | 39,697 | 19,916 |

### Final mesh and elapsed time

| $\ell$ (mm) | $\eta$ | Final triangles | Refinement events | Recorded elapsed time (s) |
|---|---:|---:|---:|---:|
| 0.0150 | 0 | 71,525 | 583 | 569.24 |
| 0.0150 | $10^{-6}$ | 67,979 | 550 | 521.47 |
| 0.0075 | 0 | 40,171 | 627 | 392.57 |
| 0.0075 | $10^{-6}$ | 39,697 | 646 | 394.84 |

A refinement event is counted from an `adaptive:` log entry; multiple events can occur within a load increment. These times are the original recorded elapsed times, not a controlled performance benchmark. No fixed-mesh shear baseline or AMR speedup is claimed.

## 7. Repository structure

```text
Phase-Field-Fracture-Pure-Shear/
├── README.md
├── THIRD_PARTY_NOTICE.md
├── adaptive_mesh/
│   ├── ell_00150_eta_0/
│   ├── ell_00150_eta_1e-6/
│   ├── ell_00075_eta_0/
│   └── ell_00075_eta_1e-6/
├── figures/
└── summary/
```

The original scripts and their inputs and retained outputs are preserved byte-for-byte. The four case directories contain:

- The original Python solver (the 0.0075 mm inviscid script retains its original name, `Miehe_adaptive_d_only.py`).
- `mesh.msh`, the input mesh used in the run.
- The original converted `model_problem_2_mesh` and `model_problem_2_facets` XDMF/HDF5 pairs.
- `archived_results/load_displacement.csv`, `load_displacement.png`, and `run_log.txt`. The supplied additional `mesh.png` is retained in the 0.0150 mm inviscid case.
- The original `d.xdmf` and `d.h5` time-series pairs for all four cases are omitted **only from this compact GitHub edition**; the user-supplied full archives retain them. The two crack/mesh snapshot figures and their numerical summaries are included here.

| $\ell$ (mm) | $\eta$ | Case |
|---|---:|---|
| 0.0150 | 0 | [AMR](adaptive_mesh/ell_00150_eta_0) |
| 0.0150 | $10^{-6}$ | [AMR](adaptive_mesh/ell_00150_eta_1e-6) |
| 0.0075 | 0 | [AMR](adaptive_mesh/ell_00075_eta_0) |
| 0.0075 | $10^{-6}$ | [AMR](adaptive_mesh/ell_00075_eta_1e-6) |

Machine-readable data: [case comparison](summary/case_summary.csv), [snapshot summary](summary/snapshot_summary.csv), and [included original file SHA-256 checksums](summary/original_file_sha256.csv).

## 8. Running a model and viewing results

Use a functioning FEniCSx environment with the DOLFINx 0.10-style nonlinear PETSc API. Dependencies include DOLFINx, UFL, NumPy, meshio with HDF5 support, mpi4py, petsc4py, PETSc with MUMPS, and Matplotlib. The original scripts do not include a complete version lockfile. They do not depend on PhaseFieldX.

Run the solver from its own case directory, because input and output paths are relative. For example, from the repository root:

```bash
cd adaptive_mesh/ell_00150_eta_1e-6
python Miehe_ell_00150_eta_1e-6.py
```

For the 0.0075 mm inviscid case (start from the repository root):

```bash
cd adaptive_mesh/ell_00075_eta_0
python Miehe_adaptive_d_only.py
```

A new case-specific `Miehe_ell_..._eta_...` output directory is created separately from the retained `archived_results/`. Run on a working copy to preserve input checksums because the conversion step regenerates the converted mesh/facet input pairs. The simulations were not rerun when preparing this repository.

The included snapshot figures are available without running the models. For interactive inspection in ParaView, use the matching original `d.xdmf` and `d.h5` kept in the full local archives (or outputs from a new run). Open `d.xdmf` with its HDF5 companion in the same directory, select scalar field `d`, set the color scale to [0, 1], and choose Surface With Edges to inspect refinement. The stored time coordinate is the horizontal applied displacement in mm.

## 9. Scope and limitations

- The code and supplied original results have not been changed. The new snapshot figures and CSV summaries are post-processing of saved simulation data.
- Small phase-field overshoots above one and small negative values exist in the original results; no strict bound-constrained damage solve is implemented.
- The history-field and nonmatching-mesh interpolation scheme is not a strict pointwise inequality-constrained irreversibility formulation.
- The nominal viscosity is combined with an increment-based pseudo-time convention. A quantitative rate sensitivity study would require independently controlled loading rates and increments.
- Only visual comparisons with the published benchmark curves and crack displacement states are available. The reference-curve coordinates were not supplied.
- The same initial mesh is used in the companion AMR tension runs; the exact upstream mesh revision and asset-specific redistribution terms must be confirmed before public distribution. See [THIRD_PARTY_NOTICE.md](THIRD_PARTY_NOTICE.md).

## 10. References

1. C. Miehe, M. Hofacker, and F. Welschinger (2010). *A phase field model for rate-independent crack propagation: Robust algorithmic implementation based on operator splits.* Computer Methods in Applied Mechanics and Engineering. https://doi.org/10.1016/j.cma.2010.04.011. Single-edge notched pure shear test, Fig. 10.
2. [FEniCSx project](https://fenicsproject.org/) — finite element implementation framework.
3. [PhaseFieldX project](https://github.com/CastillonMiguel/phasefieldx) — acknowledged as a potential mesh resource in the companion tension work; the shear solver does not use this library.

## Author

**Mohammad Rezanejadnafouti**  
PhD student, Department of Civil Engineering  
Case Western Reserve University  
mxr861@case.edu
