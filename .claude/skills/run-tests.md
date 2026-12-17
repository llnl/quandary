---
name: run-tests
description: Run the Quandary test suite (regression and Python tests)
---

Run the Quandary test suite. By default, runs all regression tests. Can optionally run specific test categories or individual tests.

## Usage

The user may invoke this as:
- `/run-tests` - Run all regression tests
- `/run-tests python` - Run Python tests only
- `/run-tests regression` - Run regression tests only  
- `/run-tests <test-name>` - Run specific test (e.g., `/run-tests xgate`)

## Running Regression Tests

Regression tests are in `tests/regression/` and use pytest:

```bash
cd tests/regression

# All regression tests
pytest -v

# Specific test
pytest -v <test-name>/

# With verbose output showing print statements
pytest -v -s <test-name>/
```

Report to the user:
- Number of tests run
- Pass/fail status
- Any failed test details
- Runtime

## Running Python Tests

Python interface tests are in `tests/python/`:

```bash
cd tests/python
pytest -v
```

## Running All Tests

If user wants everything:

```bash
# Regression tests
cd tests/regression && pytest -v && cd ../..

# Python tests (if Python interface is installed)
cd tests/python && pytest -v && cd ../..
```

## Available Regression Tests

List available tests if user asks:
```bash
ls tests/regression/ | grep -v __pycache__ | grep -v README | grep -v ".py"
```

## Handling Failures

If tests fail:
1. Show the failure output clearly
2. Suggest looking at test config: `tests/regression/<test-name>/config.toml`
3. Suggest comparing outputs: `tests/regression/<test-name>/output/` vs expected
4. Offer to help debug the specific failure

## Performance Tests

If user specifically asks about performance/benchmarks, note that:
- Performance tests exist in `.benchmarks/` (if present)
- Use the `/benchmark` skill for structured performance testing
