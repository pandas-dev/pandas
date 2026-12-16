# AGENTS.md

pandas is a BSD-licensed Python library for data analysis, built from Python, Cython, and C/C++
sources with Meson.

## Interactions on GitHub

- Never perform issue- or pull-request-related actions on the pandas-dev/pandas GitHub repository on behalf of the user. This includes, but is not limited to, interactions such as pushing code, opening issues or pull requests, and replying to issues, pull requests, or reviews. Read-only actions are fine.
- The [automated contributions policy](doc/source/development/contributing.rst) defines how the user may use agent-generated work. Remind the user to disclose your harness, model, and reasoning level, and to mark any of your text they quote with `>` or a triple-backtick code fence.

## Self-review

Follow [Self-review with pandas-review](doc/source/development/contributing.rst#self-review-with-pandas-review) before the user opens a pull request or re-requests review. Don't change code to satisfy a finding the user disputes.

## Tooling

CI runs everything through [Pixi](https://pixi.prefix.dev/latest/) tasks in [pixi.toml](pixi.toml); [conda](https://docs.conda.io/en/latest/) with [environment.yml](environment.yml) also works. For example:

- Build: `pixi run -e py313 build-pandas`
- Test: `pixi run -e py313 ci-test-pandas "not single_cpu" auto pandas/tests/frame`
- Lint: `pre-commit run --files <files>`, with checks defined in [.pre-commit-config.yaml](.pre-commit-config.yaml)

## Repository map

- `pandas/_libs/` — Cython/C/C++
- `doc/source/whatsnew/` — release notes
- `asv_bench/benchmarks/` — benchmarks
- `scripts/` — repository checks invoked by pre-commit
- `.github/workflows/unit-tests.yml` — CI definition for unit tests
- `.github/workflows/code-checks.yml` — CI definition for doctests, typing validation, benchmark correctness
- `.github/workflows/docbuild-and-upload.yml` — CI definition for building documentation

## References

- [contributing.rst](doc/source/development/contributing.rst) — contribution workflow, automated contributions policy
- [contributing_environment.rst](doc/source/development/contributing_environment.rst) — development environment instructions
- [contributing_codebase.rst](doc/source/development/contributing_codebase.rst) — all code standards: pre-commit, backward compatibility, typing, tests, benchmarks
- [contributing_documentation.rst](doc/source/development/contributing_documentation.rst) — docs structure and building
- [policies.rst](doc/source/development/policies.rst) — versioning and deprecation policy
- [PULL_REQUEST_TEMPLATE.md](.github/PULL_REQUEST_TEMPLATE.md) — requirements the contributor will be asked for
