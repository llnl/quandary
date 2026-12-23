---
name: docs
description: Build, view, or open Quandary documentation
---

Access Quandary documentation. This includes online docs, local builds, and code documentation.

## Online Documentation

The main documentation is hosted at:
**https://software.llnl.gov/quandary/**

This includes:
- User guide
- Getting started
- Python API reference
- Configuration reference
- Jupyter notebook tutorial

Open in browser if requested:
```bash
# macOS
open https://software.llnl.gov/quandary/

# Linux with xdg-open
xdg-open https://software.llnl.gov/quandary/
```

## Local Documentation Sources

Point the user to local documentation:

1. **MkDocs source:** `docs/mkdocs/`
   - `index.md` - Main page
   - `user_guide.md` - User guide
   - `getting_started.md` - Getting started
   - `config.md` - Configuration reference
   - `python_api.md` - Python API reference

2. **Example notebooks:** `examples/QuandaryWithPython_HowTo.ipynb`

3. **Configuration template:** `config_template.toml` (complete reference)

4. **Code documentation:** Doxygen comments in headers (`include/*.hpp`)

## Building Local Doxygen Docs

If the user wants to build code documentation locally:

```bash
cd docs/doxygen

# Check if Doxygen is installed
if ! command -v doxygen &> /dev/null; then
    echo "Doxygen not installed. Install with: brew install doxygen (macOS) or apt install doxygen (Linux)"
    exit 1
fi

# Build Doxygen documentation
doxygen Doxyfile

# Open in browser (macOS)
open html/index.html

# Or Linux
xdg-open html/index.html
```

## Quick Documentation Lookup

If the user asks about specific topics:

**Configuration options:** Show them `config_template.toml` or relevant section in CLAUDE.md

**Class documentation:** Read the header file and show the class documentation:
- MasterEq: `include/mastereq.hpp`
- OptimProblem: `include/optimproblem.hpp`
- Oscillator: `include/oscillator.hpp`
- TimeStepper: `include/timestepper.hpp`
- Config: `include/config.hpp`

**Examples:** Point to `examples/` directory:
```bash
ls examples/*.py
```

**Tests:** Show test configurations:
```bash
ls tests/regression/*/config.toml
```

## Documentation by Topic

Help the user navigate to the right docs based on their question:

- **Getting started:** Online docs or `docs/mkdocs/getting_started.md`
- **Configuration:** `config_template.toml` or `docs/mkdocs/config.md`
- **Python interface:** `examples/QuandaryWithPython_HowTo.ipynb` or `docs/mkdocs/python_api.md`
- **Build system:** README.md or `docs/mkdocs/getting_started.md`
- **Code internals:** Doxygen docs or header files
- **Physics/math:** User guide has equations and formulations
- **Examples:** `examples/` directory with many Python scripts

## Documentation Not in Git

Remind the user about docs that might be built but not committed:
- `docs/doxygen/html/` - Generated Doxygen HTML (in .gitignore)
- Published docs at software.llnl.gov are the authoritative reference

## Suggest Next Steps

After showing documentation, suggest:
1. Specific example to try
2. Relevant configuration section to modify
3. Test case to run
4. Code section to explore based on their question
