# Quandary: Quantum Optimal Control

Quandary is a high-performance C++ framework for simulating and optimizing quantum control pulses for closed and open quantum systems, targeting superconducting quantum devices. The code solves either Schrödinger's equation (closed systems, state vectors) or Lindblad's master equation (open systems, density matrices) using time-stepping integration, combined with gradient-based optimization to design optimal control pulses.

## Project Information

**Documentation:** [software.llnl.gov/quandary](https://software.llnl.gov/quandary/)  
**Repository:** GitHub LLNL/quandary  
**Main Contact:** Stefanie Guenther (guenther5@llnl.gov)  
**Language:** C++17 with Python interface

## Core Architecture

### Key Classes and Their Relationships

```
Config → OptimProblem → TimeStepper → MasterEq → Oscillator[]
                      ↓             ↓          ↓
                   OptimTarget   Output    ControlBasis
```

#### **MasterEq** (`mastereq.hpp/cpp`, ~200 LOC header, ~1500 LOC impl)
- Implements the **right-hand-side (RHS) system matrix** of the vectorized quantum dynamics
- Provides both **matrix-free** and **sparse matrix** implementations
- Uses PETSc MatShell for custom matrix-vector operations
- Key methods:
  - `assemble_RHS(t)` - Evaluates RHS at time t with current control values
  - `compute_dRHS_dParams(...)` - Computes gradient contribution `x^T*∂RHS/∂p*x_bar`
  - `setControlAmplitudes(...)` - Distributes optimization parameters to oscillators
  - Matrix-free ops: `applyRHS_matfree_{1-5}Osc()` for 1-5 coupled oscillators
  - Sparse ops: `applyRHS_sparsemat()` and transpose versions

**Matrix Structure:**
- **Lindblad (open systems):** System dimension = N² (density matrix, vectorized)
- **Schrödinger (closed systems):** System dimension = N (state vector)
- Real-valued formulation: state = [u, v] where u=Re, v=Im
- MatShellCtx holds all data for applying RHS (oscillators, couplings, control values, time)

#### **Oscillator** (`oscillator.hpp/cpp`, ~300 LOC header, ~500 LOC impl)
- Represents a single quantum oscillator (multi-level qubit, resonator, etc.)
- Manages this oscillator's parameters:
  - `nlevels` - Number of energy levels
  - `ground_freq` (ωₖ) - Fundamental 0→1 transition frequency [GHz]
  - `selfkerr` (ξₖ) - Self-Kerr anharmonicity [GHz], multiplies a†a†aa
  - `detuning_freq` - Rotating frame detuning [GHz]
  - `decay_time` (T1), `dephase_time` (T2) - Lindblad decoherence times [ns]
- **Control pulse evaluation:**
  - `evalControl(t, p, q, f)` - Evaluates drive pulses p(t), q(t) and flux control f(t)
  - Drive pulses = carrier waves × spline envelopes
  - Two control channels: (p, q) for drive, (f) for flux
  - Uses ControlBasis objects for spline parameterization
- Stores `carrier_freq[]` - Multiple carrier frequencies per oscillator
- Computes `expectedEnergy()` and `population()` for this oscillator's state

#### **TimeStepper** (`timestepper.hpp/cpp`, ~240 LOC header, ~1200 LOC impl)
- Abstract base class for time integration schemes
- Implementations: `ImplMidpoint` (IMR), `CompositionalImplMidpoint` (IMR4/IMR8), `ExplEuler` (EE), `PetscTS`
- **Forward propagation:** `solveODE(rho_t0, rho_T)` 
  - Evolves initial state ρ(0) → ρ(T)
  - Optionally stores trajectory for adjoint solve
  - Accumulates integral penalty terms (leakage, energy, etc.)
- **Backward propagation:** `solveAdjointODE(rho_T_bar, gradient)`
  - Evolves adjoint terminal condition ρ̄(T) → ρ̄(0)
  - Accumulates gradient contributions at each time step
- Handles output writing via Output object
- Stores `final_states[]` for each local initial condition

#### **OptimProblem** (`optimproblem.hpp/cpp`, ~200 LOC header, ~700 LOC impl)
- Top-level optimization driver using **PETSc TAO** (L-BFGS)
- Manages objective function and gradient evaluation
- **Parallelization:** MPI over initial conditions (perfect speedup)
  - `ninit` - Total number of initial conditions (N², N, or 1)
  - `ninit_local` - Initial conditions per MPI rank
  - `comm_init` - MPI communicator for initial condition distribution
- **Key methods:**
  - `evalF(x, f)` - Evaluates objective function J(x) by forward solve
  - `evalGradF(x, g, f)` - Evaluates both J(x) and ∇J(x) by forward + adjoint solves
- **Objective function components:**
  - `obj_cost` - Final-time fidelity measure J(T)
  - `obj_regul` - Tikhonov regularization γ||x - x₀||²
  - `obj_penal_leakage` - Integral penalty for population in guard levels
  - `obj_penal_energy`, `obj_penal_dpdm`, `obj_penal_variation`, `obj_penal_weightedcost`
- Interfaces with TAO via callback functions: `TaoEvalObjectiveAndGradient`

#### **OptimTarget** (`optimtarget.hpp/cpp`)
- Defines the optimization target (gate or state)
- Computes final-time cost function J(T) for different objective types:
  - `JFROBENIUS` - Weighted Frobenius norm: ½||ρ_target - ρ(T)||²_F / w
  - `JTRACE` - Weighted Hilbert-Schmidt: 1 - Tr(ρ†_target ρ(T)) / w
  - `JMEASURE` - Observable measurement: Tr(O_m ρ(T))
- Computes adjoint terminal condition ρ̄(T) for gradient

#### **ControlBasis** (`controlbasis.hpp/cpp`)
- Parameterizes control pulse envelopes using B-splines
- **Types:**
  - `BSPLINE` (spline) - 2nd order B-splines (smooth)
  - `BSPLINE0` (spline0) - 0th order (piecewise constant)
- Evaluates basis functions and derivatives at runtime
- Handles boundary conditions (zero or free endpoints)

#### **Config** (`config.hpp/cpp`, ~400 LOC header, ~1600 LOC impl)
- **Immutable** configuration object parsed from TOML file
- Uses `toml++` library for parsing
- Validation framework: `config_validators.hpp` provides type-safe extraction
- Grouped settings: system, control, optimization, output, solver
- Example parsing: `Config config = Config::fromFile("config.toml", logger);`

#### **Output** (`output.hpp/cpp`)
- Manages writing simulation data to files
- Observable types: population, expected energy, full state
- Configurable strides for time steps and optimization iterations

---

## Build System

**Build tool:** CMake 3.23+ with **BLT** (Build, Link, Test framework)  
**BLT location:** `blt/` submodule  
**Key files:**
- `CMakeLists.txt` - Main build configuration
- `src/CMakeLists.txt` - Source file listing

**Build process:**
```bash
# BLT submodule required first
git submodule init && git submodule update

# Option 1: Spack (builds PETSc + Quandary)
spack env activate .spack_env/
spack install
pip install -e .  # For Python interface

# Option 2: CMake (requires existing PETSc)
mkdir build && cd build
cmake .. -DPETSC_DIR=/path/to/petsc
make -j
```

**Key CMake options:**
- `BUILD_QUANDARY=ON` - Build Quandary targets
- `ENABLE_TESTS=ON` - Build test suite
- `ENABLE_MPI=ON` - Enable MPI (always on)
- `BLT_CXX_STD=c++17` - C++ standard

---

## Dependencies

### Required
- **PETSc** (3.17+) - Parallel linear algebra, TAO optimization, time-stepping
- **MPI** - Message passing (MPI_COMM_WORLD split into comm_init × comm_petsc)
- **CMake** (3.23+) - Build system
- **C++17** compiler

### Optional
- **SLEPc** - Eigenvalue solvers (compile with `-DWITH_SLEPC`)
- **Spack** - Package manager for dependencies

### Python Interface
- Located in `python/quandary/`
- Example usage in `examples/example_cnot.py`
- Jupyter tutorial: `examples/QuandaryWithPython_HowTo.ipynb`

---

## Configuration Files (TOML)

**Format:** TOML (not JSON or YAML)  
**Template:** `config_template.toml` (complete reference with all options)  

### Key sections:

#### `[system]`
```toml
# Number of levels per subsystem
nlevels = [2, 2]  # Single value or one per subsystem

# Number of essential levels (rest are guard levels). Default: same as nlevels
nessential = [2, 2]  # Single value or one per subsystem

# Final time (ns). Provide either total_time, or both dt and ntime
total_time = 100.0
# dt = 0.1          # Time step size (ns)
# ntime = 1000      # Number of time steps

# Fundamental transition frequencies (ω₀₁, GHz) - multiplies a†a
transition_frequency = [4.10595, 4.81526]  # Single value or one per subsystem

# Self-Kerr frequencies (ξ, GHz) - multiplies a†a†aa. Default: 0.0
selfkerr = [0.2198, 0.2252]  # Single value or one per subsystem

# Cross-Kerr coupling (ξ_kl, GHz) - multiplies a†_k a_k a†_l a_l
# Option 1: Single value for all-to-all connectivity
crosskerr_coupling = 0.0
# Option 2: Per-pair coupling as array of tables
# crosskerr_coupling = [
#   { subsystem = [0,1], value = 0.1 }
# ]

# Dipole-dipole coupling (J_kl, GHz) - multiplies a†_k a_l + a_k a†_l
# Option 1: Single value for all-to-all connectivity
dipole_coupling = 0.0
# Option 2: Per-pair coupling as array of tables
# dipole_coupling = [
#   { subsystem = [0,1], value = 0.005 }
# ]

# Rotating frame frequencies (ω_rot, GHz). Default: 0.0
rotation_frequency = [4.10595, 4.81526]  # Single value or one per subsystem

# Decoherence: "none" (Schrödinger), "decay" (T1), "dephase" (T2), "both"
decoherence = { type = "none" }
# decoherence = { type = "both", 
#                 decay_time = [0.0, 0.0],    # T1 times (ns)
#                 dephase_time = [0.0, 0.0] } # T2 times (ns)

# Initial conditions: "basis", "state", "file", "diagonal", "ensemble", "3states", "nplus1"
initial_condition = { type = "basis" }
# initial_condition = { type = "state", levels = [1, 0] }
# initial_condition = { type = "basis", subsystem = [0, 1] }
# initial_condition = { type = "file", filename = "path/to/initial_state.dat" }

# Optional: Read Hamiltonians from file
# hamiltonian_file_Hsys = "/path/to/system_hamiltonian.dat"
# hamiltonian_file_Hc = "/path/to/control_hamiltonian.dat"
```

#### `[control]`
```toml
# Control parameterization: "spline" (2nd order B-splines) or "spline0" (piecewise constant)
# Option 1: Same parameterization for all subsystems
parameterization = { type = "spline", num = 150 }
# parameterization = { type = "spline0", num = 300, tstart = 0.0, tstop = 10.0 }

# Option 2: Different parameterizations per subsystem
# parameterization = [
#   { subsystem = 0, type = "spline", num = 150, tstart = 0.0, tstop = 10.0 },
#   { subsystem = 1, type = "spline0", num = 300 }
# ]

# Carrier wave frequencies (GHz)
# Option 1: Per-subsystem arrays of frequencies (array of tables)
carrier_frequency = [
  { subsystem = 0, value = [0.0, -0.2198, -0.1] },
  { subsystem = 1, value = [0.0, -0.2252, -0.1] }
]
# Option 2: Same array for all subsystems (table)
# carrier_frequency = { value = [0.0, -0.2252, -0.1] }
# Option 3: Same array for all subsystems (shorthand)
# carrier_frequency = [0.0, -0.2252, -0.1]

# Control parameter initialization: "random", "constant", "file"
# Option 1: Same initialization for all subsystems
initialization = { type = "random", amplitude = 0.005 }
# initialization = { type = "constant", amplitude = 0.003 }
# initialization = { type = "file", filename = "./params.dat" }

# Option 2: Different initialization per subsystem
# initialization = [
#   { subsystem = 0, type = "constant", amplitude = 0.003 },
#   { subsystem = 1, type = "random", amplitude = 0.05 }
# ]

# Maximum amplitude bound (GHz)
amplitude_bound = 0.008  # Single value for all, or array [0.008, 0.010]

# Force control pulses to start and end at zero
zero_boundary_condition = false

# Optional flux control: adds f(t) * a†a per oscillator
# [control.flux]
# enabled = true
# parameterization = { type = "spline", num = 150, tstart = 0.0, tstop = 50.0 }
# initialization = [
#   { subsystem = 0, type = "constant", amplitude = 0.2 },
#   { subsystem = 1, type = "constant", amplitude = 0.1 }
# ]
# amplitude_bound = [1.0, 0.5]
# zero_boundary_condition = false
```

#### `[optimization]`
```toml
# Target: "none", "gate", or "state"
# Gate options: read from file or use standard gates
target = { type = "gate", gate_type = "cnot" }  
# Standard gates: "cnot", "cqnot", "swap", "swap0q", "qft", "xgate", "ygate", "zgate", "hadamard"
# target = { type = "gate", gate_type = "cnot", gate_rot_freq = 0.0 }      # single value
# target = { type = "gate", gate_type = "cnot", gate_rot_freq = [0.0, 0.0] }  # one per subsystem
# target = { type = "gate", filename = "/path/to/target_gate.dat" }
# target = { type = "state", levels = [0, 0] }
# target = { type = "state", filename = "/path/to/target_state.dat" }

# Objective function: "Jtrace", "Jfrobenius", "Jmeasure"
objective = "Jtrace"

# Weights for summing objective over initial conditions (default: uniform)
# weights = [1.0, 0.1, 0.1, 0.1]

# Stopping criteria
tolerance = { 
  grad_abs = 1e-7,      # ||G|| < grad_abs
  grad_rel = 1e-8,      # ||G||/||G0|| < grad_rel
  final_cost = 1e-5,    # J(T) < final_cost
  infidelity = 1e-5     # 1 - F_avg < infidelity
}

maxiter = 200  # Maximum optimization iterations

# Tikhonov regularization: gamma * ||x - x_0||^2
tikhonov = { 
  coeff = 0.00001,   # Regularization coefficient
  use_x0 = false     # Use ||x - x_0||^2 instead of ||x||^2
}

# Penalty terms
penalty = { 
  leakage = 0.0,              # Penalize leakage into guard levels
  energy = 0.0,               # Penalize control pulse energy integral
  dpdm = 0.0,                 # Penalize 2nd derivative of state populations
  variation = 0.0,            # Penalize control pulse variation
  weightedcost = 0.0,         # Penalize time-weighted cost integral
  weightedcost_width = 0.0    # Width parameter for weighted cost
}
```

#### `[output]`
```toml
directory = "./data_out"  # Output directory

# Observables to track during time evolution:
# "expectedEnergy" - expected level occupation per subsystem
# "expectedEnergyComposite" - expected level for full composite system
# "population" - level occupation probabilities per subsystem
# "populationComposite" - level occupation for full composite system
# "fullstate" - full density matrix or state vector (WARNING: large files!)
observables = ["population", "expectedEnergy"]

timestep_stride = 1        # Write output every N time steps
optimization_stride = 1    # Write output every N optimization iterations
```

#### `[solver]`
```toml
# Runtype: "simulation", "gradient", "optimization", "evalControls"
runtype = "optimization"

# Matrix-free solver (only for 2-5 subsystems, no MPI spatial parallelization)
usematfree = true

# Linear solver: "gmres" or "neumann"
linearsolver = { type = "gmres", maxiter = 20 }

# Time-stepping algorithm:
# "IMR" - Implicit Midpoint Rule (2nd order)
# "IMR4" - Compositional IMR (4th order, 3 stages)
# "IMR8" - Compositional IMR (8th order, 15 stages)
# "PETSCTS" - PETSc adaptive time-stepping (5th order explicit RK, ignores dt/ntime)
# "EE" - Explicit Euler (1st order, debugging only)
timestepper = "IMR"

# Random seed for reproducibility (negative or omit for random)
rand_seed = 1234
```

---

## MPI Parallelization

**Strategy:** Parallelization over initial conditions (perfect speedup)

**Communicator splitting:**
```
MPI_COMM_WORLD (size mpisize_world)
   ↓
   ├─ comm_init   (size np_init)   - Distributes initial conditions
   ├─ comm_petsc  (size np_petsc)  - Spatial domain decomposition (PETSc)
   └─ comm_optim  (size np_optim)  - Reserved for parallel optimization (not yet used)
```

**Current parallelization:**
- `np_optim = 1` (always, parallel optimization not implemented)
- `np_init = min(ninit, mpisize_world)` (maximize initial condition distribution)
- `np_petsc = mpisize_world / (np_init * np_optim)` (remaining cores)

**Constraint:** `mpisize_world` must be integer multiple or divisor of `ninit`

**Matrix-free limitation:** `usematfree=true` requires `mpisize_petsc=1` (no spatial parallelization)

---

## Domain-Specific Concepts

### Quantum System Types

**Closed system (Schrödinger):**
- State: ψ ∈ ℂᴺ (complex state vector)
- Evolution: iℏ ∂ψ/∂t = H(t)ψ
- Dimension: N = ∏ₖ nlevels[k]
- Initial conditions: N basis states

**Open system (Lindblad):**
- State: ρ ∈ ℂᴺˣᴺ (density matrix)
- Evolution: ∂ρ/∂t = -i[H(t), ρ] + ∑ⱼ(LⱼρLⱼ† - ½{Lⱼ†Lⱼ, ρ})
- Vectorized dimension: N² 
- Lindblad operators Lⱼ: decay (T1), dephasing (T2)
- Initial conditions: N² basis matrices

### Hamiltonian Structure

**System Hamiltonian:**
```
H_sys = ∑ₖ ωₖ a†ₖaₖ + ∑ₖ ξₖ a†ₖa†ₖaₖaₖ + ∑ₖ<ₗ Jₖₗ(aₖa†ₗ + a†ₖaₗ) + ∑ₖ<ₗ ζₖₗ a†ₖaₖa†ₗaₗ
```
- ωₖ: oscillator k transition frequency (detuning from rotating frame)
- ξₖ: self-Kerr anharmonicity (makes levels non-uniform)
- Jₖₗ: dipole-dipole coupling strength (flip-flop interactions)
- ζₖₗ: cross-Kerr coupling (dispersive coupling)

**Control Hamiltonian (drive):**
```
H_control(t) = ∑ₖ [p_k(t) + iq_k(t)] aₖ + h.c.
```
- p(t), q(t): Real/imaginary control envelopes
- Parameterized as: p(t) = ∑ⱼ αʲ cos(ωⱼt) Bⱼ(t), q(t) = ∑ⱼ βʲ sin(ωⱼt) Bⱼ(t)
- Bⱼ(t): B-spline basis functions
- ωⱼ: Carrier frequencies (typically 0, ±ξₖ for single oscillator)

**Flux Control:**
```
H_flux(t) = ∑ₖ f_k(t) a†ₖaₖ
```
- f(t): Flux control amplitude (tunes oscillator frequency)
- Parameterized with splines: f(t) = ∑ⱼ γʲ Bⱼ(t)

### Rotating Frame
- Physics is in lab frame with frequencies ~GHz
- Simulation is in rotating frame at ω_rot to remove fast oscillations
- Detuning: Δₖ = ωₖ - ω_rot (typically small, ~MHz or less)
- Improves numerical stability and time-step size

### Guard Levels
- `nlevels` - Total levels per oscillator (e.g., 4)
- `nessential` - Computational levels (e.g., 3)
- Guard levels: nlevels - nessential (e.g., 1)
- Purpose: Monitor leakage outside computational space
- Penalty term discourages population in guard levels

---

## Code Locations

### Core Implementation
- `src/main.cpp` - Entry point, MPI setup, main optimization loop
- `src/mastereq.cpp` - RHS evaluation, matrix-vector operations (~1500 LOC)
- `src/optimproblem.cpp` - Objective/gradient, TAO interface (~700 LOC)
- `src/timestepper.cpp` - Time integration base class (~1200 LOC)
- `src/oscillator.cpp` - Control evaluation, oscillator parameters (~500 LOC)
- `src/config.cpp` - TOML parsing, validation (~1600 LOC)

### Headers
- `include/defs.hpp` - Enums, type definitions (DecoherenceType, TargetType, etc.)
- `include/mastereq.hpp` - MasterEq class, MatShellCtx definition
- `include/config.hpp` - Config class, documentation for adding new options

### Tests
- `tests/regression/` - Regression test suite (run via pytest)
- `tests/python/` - Python interface tests
- Each test has: `config.toml`, expected outputs, comparison script

### Examples Submodule
- `examples/` - Example configurations and Python scripts
- Key examples: `example_cnot.py`, `example_swap02.py`, `example_qft.py`

---

## Common Operations

### Running a simulation
```bash
# C++ executable
./quandary config.toml

# With MPI
mpirun -np 4 ./quandary config.toml

# Python interface
python example_cnot.py
```

### Switching between simulation and optimization
In `config.toml`:
```toml
[solver]
runtype = "simulation"     # Just forward solve, no optimization
# runtype = "gradient"     # Forward + backward, prints gradient norm
# runtype = "optimization" # Full optimization
```

### Matrix-free vs sparse matrix
```toml
[solver]
usematfree = true   # Faster for 1-3 oscillators, no MPI support
# usematfree = false  # Sparse matrix, supports MPI, slower assembly
```

### Time-stepping methods
- `IMR` - 2nd order implicit midpoint (default, good balance)
- `IMR4`, `IMR8` - Higher order extrapolation (more accurate, slower)
- `EE` - Explicit Euler (1st order, fast, only for testing)
- `petscts` - PETSc's adaptive TS solvers

---

## Performance Considerations

### Scaling
- **Perfect speedup for parallel initial conditions:** MPI parallelization over initial conditions
- **Spatial parallelization:** Only with sparse matrix (`usematfree=false`)

### Memory
- **Matrix-free:** O(N) memory per initial condition
- **Sparse matrix:** O(N × nnz) where nnz ~ N (tridiagonal-like structure)
- **Trajectory storage:** O(N × ntime) if adjoint needs full trajectory
- **Large N:** N = ∏ₖ nlevels[k] grows exponentially with oscillators

---

## Common Gotchas

1. **BLT submodule:** Always run `git submodule init && git submodule update` after clone
2. **MPI constraint:** `mpisize_world` must divide or be divided by `ninit` evenly
3. **Matrix-free MPI:** Cannot use `usematfree=true` with `mpisize_petsc > 1`
4. **TOML arrays:** Control settings like `carrier_frequency` are **arrays of tables**, not nested arrays
5. **Units:** Frequencies in GHz, times in ns (T, dt, T1, T2)
6. **Initial conditions:** 
   - Lindblad: ninit = N² (all basis matrices)
   - Schrödinger: ninit = N (all basis states)
   - Can override with `initial_condition = {type = "file"}` or other types
7. **Gate rotation frequency:** `gate_rot_freq` in target must match rotating frame setup
8. **PETSc version:** Code handles API differences for PETSc <3.17 and <3.21 (see `optimproblem.hpp`)
9. **Control amplitude bounds:** Be careful with units - typical values ~0.001-0.01 for GHz systems. Note that the user's config input bounds are internally scaled by the number of carrier waves. 
10. **Zero boundary conditions:** `zero_boundary_condition=true` forces p(0)=p(T)=0 (may limit optimization)

---

## Testing

### Regression tests
```bash
# Run all regression tests
cd tests/regression
pytest

# Run specific test
pytest xgate/

# With verbose output
pytest -v -s
```

### Python tests
```bash
cd tests/python
pytest
```

### Unit tests (if compiled with ENABLE_TESTS)
```bash
cd build
ctest
```

---

## Conventions

### Code Style
- C++17 standard
- CamelCase for class names (MasterEq, OptimProblem)
- snake_case for variables and methods
- Member variables with trailing underscore discouraged (older style)
- Comments: Doxygen style (`///` or `/** */`) for API docs

### Git Workflow
- Main branch: `main`
- Feature branches for development
- CI: GitHub Actions (`.github/workflows/test.yml`)
- GitLab mirror with CI (`.gitlab-ci.yml`)

### File Organization
- Headers in `include/`, implementations in `src/`
- One class per file (mostly)
- Configuration in TOML, not code
- Python bindings separate from C++ core

---

## Tips for Claude Code

### When working on optimization code:
- Check which objective function is used (JFROBENIUS, JTRACE, JMEASURE)
- Verify adjoint setup matches the objective type
- Remember gradient is accumulated over ninit initial conditions
- Check MPI reductions for objective/gradient sums

### When debugging time-stepping:
- Verify RHS is assembled at each time step (`assemble_RHS(t)`)
- Check control pulse evaluation (`Oscillator::evalControl(t, ...)`)
- MatShell operations are tricky - verify callback signatures match PETSc expectations
- For matrix-free: check oscillator-specific `applyRHS_matfree_{1-5}Osc()`

### When adding configuration options:
1. Add member variable to `Config` class in `include/config.hpp`
2. Add parsing in `Config::Config(toml::table)` in `src/config.cpp`
3. Add default values in `include/config_defaults.hpp`
4. Add getter method: `T getFoo() const {return foo;}`
5. Add printing in `Config::printConfig()` 
6. Document in `config_template.toml`

### When working with PETSc objects:
- Always check `PetscErrorCode ierr` return values
- Vec/Mat created on `comm_petsc`, not `MPI_COMM_WORLD`
- Use `VecGetArrayRead`/`VecRestoreArrayRead` pairs (never forget restore!)
- MatShell requires explicit setup of MatMult/MatMultTranspose operations

### File reading/writing:
- Output directory specified in config: `config.getOutputDir()`
- Use MPI rank 0 for single-file writes
- Binary files for large data (HDF5 future work)
- Text files for small data (parameters, observables)

---

## Future Directions / TODOs in Code

- Time-parallel optimization (comm_optim currently unused, np_optim=1)
- SLEPc eigenvalue analysis (compiled with `-DWITH_SLEPC`)
- HDF5 output format (mentioned in comments, not yet implemented)
- Finite differences tests for gradient/Hessian (compile-time flags in main.cpp)
- More Lindblad operator types beyond decay/dephase

---

## Key References

- **Internal docs:** `docs/mkdocs/` for user guide, parameter reference
- **Doxygen:** Generated API docs at software.llnl.gov/quandary/doxygen/
- **Examples:** Best learning resource - well-commented Python scripts
- **Tests:** Show expected usage patterns and edge cases
