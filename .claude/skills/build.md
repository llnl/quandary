---
name: build
description: Build the Quandary project using Spack or CMake
---

Build the Quandary project. This skill handles both Spack-based and CMake-based builds.

## Determine Build System

First, check which build system is being used:

1. If `.spack_env/` exists and Spack is available → Use Spack build
2. If `build/` directory exists → Use CMake build
3. Otherwise, ask the user which build system to use

## Spack Build

```bash
# Check if spack env is activated
if spack env status 2>/dev/null | grep -q "quandary"; then
    echo "Spack environment already active"
else
    spack env activate .spack_env/
fi

# Build with Spack
spack install
```

After Spack build, remind user about Python interface:
```bash
pip install -e .
```

## CMake Build

```bash
# If build directory doesn't exist, create it and configure
if [ ! -d "build" ]; then
    mkdir build
    cd build
    
    # Check for PETSc
    if [ -z "$PETSC_DIR" ]; then
        echo "ERROR: PETSC_DIR not set. Please set it or use Spack build."
        exit 1
    fi
    
    cmake .. -DCMAKE_BUILD_TYPE=Release
    cd ..
fi

# Build
cd build
make -j$(nproc)
cd ..
```

## Verify Build

After building, verify the executable exists:
- Spack: Check `.spack_env/.spack-env/view/bin/quandary`
- CMake: Check `quandary` (placed in project root by CMakeLists.txt)

Report the build status to the user, including:
- Build system used
- Build time (if available)
- Location of executable
- Any warnings or errors
- Next steps (e.g., run tests, install Python interface)
