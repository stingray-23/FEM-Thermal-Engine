<div align="center">

# 🔥 ThermaFEM
### High-Performance 2D Implicit Finite Element Physics Engine

> *An unconditionally stable, from-scratch computational physics solver engineered to simulate transient two-dimensional heat diffusion across complex, unstructured triangular meshes — without depending on any third-party numerical library.*


</div>

---

## 📌 Table of Contents

1. [Project Overview](#-project-overview)
2. [Key Engineering Achievements](#-key-engineering-achievements)
3. [Mathematical Formulation](#-mathematical-formulation)
4. [System Architecture](#️-system-architecture)
5. [File Structure](#-file-structure)
6. [Performance & Verification Metrics](#-performance--verification-metrics)
7. [Prerequisites](#️-prerequisites)
8. [Build & Compilation](#-build--compilation)
9. [Running the Simulation](#-running-the-simulation)
10. [Visualization Pipeline](#-visualization-pipeline)
11. [Design Philosophy](#-design-philosophy)

---

## 🚀 Project Overview

**ThermaFEM** is a fully independent, zero-dependency computational physics engine built in C++11 to solve the **Transient 2D Heat Diffusion Equation** using the Finite Element Method (FEM).

Most introductory computational physics solvers rely on explicit time-marching schemes — simple to implement, but fundamentally unstable at high mesh densities. Explicit methods impose a hard numerical stability ceiling governed by the **Courant-Friedrichs-Lewy (CFL) condition**, which forces the time step Δt to shrink quadratically as the mesh is refined. On a 40-division grid, this bottleneck makes large-scale transient simulation computationally prohibitive.

ThermaFEM engineers around this limitation entirely. By formulating time integration as an **Implicit Backward Euler scheme**, the system evaluates thermal gradients at the *future* time step rather than the current one. This shifts the per-step cost from a trivial vector update to solving a large sparse linear system — but eliminates the CFL constraint completely. The engine can march forward in time at any step size without numerical blow-up.

The linear system at each step is resolved by a **from-scratch Conjugate Gradient (CG) iterative solver** operating directly on a **custom Compressed Sparse Row (CSR)** matrix representation. No LAPACK, no Eigen, no external algebra libraries — every byte of the numerical pipeline is hand-engineered.

### What makes this non-trivial:

- The governing PDE is discretized spatially using the **Galerkin Finite Element Method** over linear triangular T3 elements, assembling element-level stiffness and mass integrals into a single global sparse system.
- The CSR container compresses a nominally **1,681 × 1,681** dense matrix (2.8 million entries) by storing only the structurally non-zero coefficients — enabling cache-efficient matrix-vector products inside the CG loop.
- The MATLAB visualization is **fully decoupled** from the C++ backend. The solver writes binary frame snapshots to disk; the renderer reads them independently, translating 0-indexed C++ arrays into MATLAB's 1-indexed `trisurf` format with continuous colour interpolation (`shading interp`).

---

## 🏆 Key Engineering Achievements

| # | Achievement | Detail |
|:--|:--|:--|
| **1** | **Unconditional Numerical Stability** | Implicit Backward Euler scheme eliminates the CFL Δt ≤ O(Δx²) stability constraint entirely. The solver runs stably at any time step regardless of mesh density. |
| **2** | **Custom CSR Sparse Matrix Engine** | A hand-built Compressed Sparse Row container reduces the 1,681 × 1,681 system to three contiguous flat arrays (`values`, `col_indices`, `row_ptr`), enabling O(NNZ) matrix-vector products instead of O(N²). |
| **3** | **O(N) Per-Frame CG Solver** | The iterative Conjugate Gradient implementation replaces O(N³) direct Gaussian elimination with per-iteration O(N) complexity — the dominant cost is a single sparse matrix-vector multiply per CG step. |
| **4** | **Full FEM Assembly from Scratch** | Local element stiffness (K_e) and mass (M_e) matrices are computed analytically from T3 linear shape function gradients and assembled into global CSR arrays with no external FEM library. |
| **5** | **Parametric Mesh + .msh Parsing** | The mesh layer supports both internal parametric grid generation and parsing of industry-standard Gmsh `.msh` files, enabling simulation over arbitrary unstructured geometries. |
| **6** | **Decoupled Compute-Render Pipeline** | The C++ engine writes per-step frame records to disk. MATLAB reads them independently. Zero rendering overhead during numerical computation; the solver runs at full hardware throughput. |

---

## 🧮 Mathematical Formulation

### 1. Governing Physics: 2D Transient Heat Equation

The engine solves the classical heat diffusion PDE over a 2D isotropic solid domain Ω:

$$\frac{\partial T}{\partial t} = \alpha \left( \frac{\partial^2 T}{\partial x^2} + \frac{\partial^2 T}{\partial y^2} \right), \quad (x, y) \in \Omega, \quad t > 0$$

where:
- $T(x, y, t)$ — temperature field (°C)
- $\alpha$ — thermal diffusivity of the material (m²/s)

Boundary conditions enforced: **Dirichlet** (fixed-temperature nodes), with the domain initialized to a uniform ambient state.

---

### 2. Spatial Discretization: Galerkin Finite Element Method

The continuous domain Ω is partitioned into $N_{el}$ non-overlapping linear triangular elements (T3). Within each element $\Omega^e$, the temperature field is approximated by a linear combination of nodal shape functions:

$$T(x, y) \approx \sum_{i=1}^{3} N_i(x, y) \, T_i$$

where $N_i(x, y)$ are linear shape functions satisfying $N_i(x_j, y_j) = \delta_{ij}$.

Applying the Galerkin weighted residual method and integrating by parts yields two element-level matrices assembled into the global system:

**Element Stiffness Matrix** (captures spatial diffusion):

$$K_{ij}^e = \int_{\Omega^e} \alpha \, \nabla N_i \cdot \nabla N_j \, d\Omega = \alpha \cdot A^e \cdot (\nabla N_i \cdot \nabla N_j)$$

For linear T3 elements, shape function gradients $\nabla N_i$ are constant within each element, so integration reduces to multiplication by element area $A^e$.

**Element Mass Matrix** (captures temporal storage):

$$M_{ij}^e = \int_{\Omega^e} N_i \, N_j \, d\Omega = \frac{A^e}{12} \begin{bmatrix} 2 & 1 & 1 \\ 1 & 2 & 1 \\ 1 & 1 & 2 \end{bmatrix}$$

These 3×3 local matrices are assembled into global N×N CSR-formatted matrices $K$ and $M$ via a standard element connectivity scatter operation.

---

### 3. Implicit Time-Marching: Backward Euler

Discretizing the time derivative using a first-order **Backward Euler** (fully implicit) scheme:

$$M \frac{T^{n+1} - T^n}{\Delta t} + K \, T^{n+1} = 0$$

Rearranging gives the linear system solved at every time step:

$$\boxed{\left( M + \Delta t \cdot K \right) T^{n+1} = M \, T^n}$$

The system matrix $A = M + \Delta t \cdot K$ is symmetric positive definite (SPD) — assembled once and reused across all 1,000 time steps. Only the right-hand side $\mathbf{b} = M \, T^n$ is updated per frame.

---

### 4. Conjugate Gradient Solver

Since $A$ is SPD and sparse, the system is solved iteratively using the **Conjugate Gradient method** — optimal for this matrix class. Starting from an initial guess $T^{n+1}_0 = T^n$, the CG algorithm converges in at most $N$ iterations (typically far fewer due to spectral clustering), with dominant per-iteration cost being one sparse matrix-vector product: $O(NNZ)$.

**Convergence criterion:**

$$\| \mathbf{r}_k \|_2 < \epsilon \cdot \| \mathbf{b} \|_2, \quad \epsilon = 10^{-9}$$

---

## 🏗️ System Architecture

The solver is organized into four cleanly decoupled modules:

```
 ┌─────────────────────┐      ┌──────────────────────────┐      ┌────────────────────────────┐
 │    Mesh Module      │ ───► │   FEM Assembly Engine    │ ───► │   Linear Systems Solver    │
 │  (Mesh.hpp/.cpp)    │      │ (FEMSolver.hpp/.cpp)     │      │   Conjugate Gradient (CG)  │
 │  Nodes & Elements   │      │  Global K & M Matrices   │      │   on CSR Sparse Format     │
 └─────────────────────┘      └──────────────────────────┘      └────────────────────────────┘
                                                                             │
                                                                             ▼
 ┌─────────────────────┐                                         ┌────────────────────────────┐
 │   MATLAB Renderer   │ ◄──────────────────────────────────── │    Binary Frame Export     │
 │     FEM_play.m      │                                         │   heat_step_*.txt frames   │
 │   trisurf + shading │                                         │   mesh_config.txt          │
 └─────────────────────┘                                         └────────────────────────────┘
```

**Module responsibilities:**

- **Mesh Layer** — Generates the structured triangular grid internally (parametric) or parses `.msh` files (unstructured). Stores node coordinates and element connectivity tables.
- **CSR Container** — Implements the custom sparse matrix format. Exposes `set()`, `get()`, and `multiply()` (SpMV) operations used throughout assembly and CG iteration.
- **FEM Assembler** — Loops over all elements, computes local K_e and M_e analytically, and scatters entries into global CSR matrices. Applies Dirichlet boundary conditions by row-elimination.
- **CG Solver** — Executes the iterative solve loop per time step. Reads from CSR matrices; writes the converged T^{n+1} vector to disk as a frame snapshot.

---

## 📂 File Structure

```
ThermaFEM/
│
├── CMakeLists.txt                  # Cross-platform CMake build configuration
├── FEM_play.m                      # MATLAB animation & visualization script
│
├── include/
│   ├── FEMSolver.hpp               # FEM assembly & time-integration interface
│   ├── Mesh.hpp                    # T3 mesh generation & .msh parser interface
│   └── SparseMatrixCSR.hpp         # Custom CSR matrix container interface
│
└── src/
    ├── main.cpp                    # Entry point: pipeline control & BC enforcement
    ├── FEMSolver.cpp               # CG solver implementation & frame export
    ├── Mesh.cpp                    # Grid generation & connectivity builder
    └── SparseMatrixCSR.cpp         # CSR storage, SpMV, and assembly routines
```

---

## 📊 Performance & Verification Metrics

All numbers below are from the validated baseline simulation:

| Parameter | Value |
|:--|:--|
| **Domain Geometry** | 1.0 × 1.0 m² square plate |
| **Mesh Divisions** | 40 × 40 uniform grid |
| **Total Nodes (N)** | 1,681 junction nodes |
| **Total Elements** | 3,200 linear triangular elements (T3) |
| **Dense Matrix Footprint** | 1,681 × 1,681 = 2,825,761 entries |
| **CSR Non-Zero Coefficients** | ~11,529 active entries (>99.5% compression) |
| **Thermal Diffusivity (α)** | 0.5 m²/s |
| **Time Step (Δt)** | 0.01 s |
| **Total Simulation Steps** | 1,000 frames (10 seconds of physics) |
| **Boundary Condition** | Dirichlet — Node 0 fixed at 100°C |
| **Initial Condition** | Uniform field at 20°C |
| **Solver Convergence Tolerance** | ε = 1 × 10⁻⁹ (relative residual) |

> **Memory note:** The CSR representation stores only the ~11.5K structurally non-zero entries rather than all 2.8M dense entries — a compression ratio exceeding 99.5%.

---

## 🛠️ Prerequisites

| Tool | Version | Purpose |
|:--|:--|:--|
| GCC / G++ | ≥ 7.0 (or Clang ≥ 6, MSVC 2017+) | C++ compilation |
| CMake | ≥ 3.10 | Cross-platform build configuration |
| MATLAB | R2018a or later | Visualization (optional) |

No third-party numerical or linear algebra libraries are required. The project is fully self-contained.

---

## 🔨 Build & Compilation

### Step 1 — Clone the repository

```bash
git clone https://github.com/yourusername/ThermaFEM.git
cd ThermaFEM
```

### Step 2 — Create and enter the build directory

```bash
mkdir build && cd build
```

### Step 3 — Configure with CMake

```bash
cmake ..
```

### Step 4 — Compile the engine

```bash
cmake --build .
```

On Linux/macOS this is equivalent to `make`. On Windows with MSVC, CMake will invoke the appropriate toolchain automatically.

**Expected output upon successful build:**
```
[100%] Linking CXX executable 2D_FEM_HeatSolver
[100%] Built target 2D_FEM_HeatSolver
```

---

## ▶️ Running the Simulation

Execute the compiled binary from inside the `build/` directory:

```bash
./2D_FEM_HeatSolver
```

On Windows:
```bash
2D_FEM_HeatSolver.exe
```

**What happens during execution:**

1. The mesh layer generates 1,681 nodes and 3,200 T3 elements over the 1×1 m domain.
2. The FEM assembler constructs the global CSR stiffness matrix $K$ and mass matrix $M$.
3. The system matrix $A = M + \Delta t \cdot K$ is assembled once and reused.
4. Dirichlet boundary condition is enforced (Node 0 locked to 100°C).
5. The CG solver marches forward 1,000 time steps, writing one frame file per step.

**Output files generated in `build/`:**
```
mesh_config.txt           ← Node coordinates + element connectivity
heat_step_1.txt           ← Temperature field at t = 0.01 s
heat_step_2.txt           ← Temperature field at t = 0.02 s
  ...
heat_step_1000.txt        ← Temperature field at t = 10.00 s
```

**Console output format (per step):**
```
Step 1/1000   | CG iterations: 42  | Residual: 8.3e-10 | Time: 0.010 s
Step 2/1000   | CG iterations: 39  | Residual: 6.1e-10 | Time: 0.020 s
  ...
Simulation complete. Output written to build/.
```

---

## 🎨 Visualization Pipeline

The solver backend and the visualization renderer are fully decoupled for performance — the C++ engine writes binary data as fast as the hardware allows, with zero rendering overhead.

### Setup

1. Copy `mesh_config.txt` and all `heat_step_*.txt` files from your `build/` directory into the same folder as `FEM_play.m`.

2. Open MATLAB and navigate to that folder.

3. Run the visualization script:

```matlab
>> FEM_play
```

### What the script does

- Reads `mesh_config.txt` to reconstruct the node coordinates and element connectivity in MATLAB's 1-indexed format.
- Loops through all 1,000 frame files in sequence, reading the nodal temperature vector at each step.
- Renders a live `trisurf` colour-contour animation over the unstructured triangular mesh, with `shading interp` for smooth facial colour interpolation between nodes.
- The result is a sweeping radial thermal wavefront animation propagating outward from the hot corner node across the full 1×1 m domain.

### Exporting the animation

To save as a GIF or MP4, add the following inside the loop in `FEM_play.m`:

```matlab
frame = getframe(gcf);
writeVideo(videoWriter, frame);
```

---

## 💡 Design Philosophy

ThermaFEM was deliberately engineered without any external numerical libraries. Every component — the CSR data structure, the sparse matrix-vector product, the Conjugate Gradient iterations, the FEM shape function integration, the Backward Euler time-marching, the Gmsh file parser — is implemented from scratch in standard C++11.

This was a deliberate constraint to validate a deep understanding of the full computational stack: from the continuous PDE, through its discrete weak form, through the resulting linear algebra, down to the memory layout choices that determine whether a solver is practically fast or theoretically interesting. 

The result is a self-contained physics engine that produces results verifiable against analytical solutions for the heat equation, runs stably at any time step size, and generates publication-quality visualizations through a clean data-to-renderer interface.

---
