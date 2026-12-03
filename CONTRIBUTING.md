# Contributing to FluidX

Thanks for your interest. Bug reports, new scenes, validation cases, documentation and fixes are all welcome.

## Before you start

- For anything larger than a small fix, open an issue or a discussion first, so we can agree on the approach.
- Issues labelled [`good first issue`](https://github.com/Ale-Newport/FluidX/labels/good%20first%20issue) are
  small and self-contained.
- Be kind and constructive. This project follows the [Code of Conduct](CODE_OF_CONDUCT.md).

## Building and testing

See [docs/INSTALL.md](docs/INSTALL.md). Before you open a pull request:

```bash
cmake --preset release -DFLUIDX_WERROR=ON
cmake --build --preset release
ctest --preset release
```

CI builds and tests on macOS, Linux and Windows, runs AddressSanitizer, UndefinedBehaviorSanitizer and
ThreadSanitizer, and checks formatting with clang-format 21 (`.clang-format`). Run
`clang-format -i <files>` on the files you changed.

## What a good change looks like

- **Physics changes come with a check.** A new solver feature needs a test against an analytic solution, a
  published measurement or a conservation law (see `tests/` and [docs/VALIDATION.md](docs/VALIDATION.md)). Cite
  the source in the code and in [docs/SOLVERS.md](docs/SOLVERS.md).
- **Solvers stay our own code.** Implement methods from papers and textbooks. Do not copy solver code from other
  projects, whatever its license.
- **New scenes** go in `scenes/` with a description, instructions, the expected result, assumptions and
  references. Keep the default run comfortable on a laptop and set `hardware` honestly. The test suite loads every
  bundled scene and builds its solver.
- **Files from users are untrusted.** Parsers validate their input and enforce size limits. Errors name the field
  or line that caused them.
- **Small, focused pull requests** are easier to review than large ones. Keep unrelated refactoring out.

## Pull requests

1. Fork the repository and create a branch from `main`.
2. Make your change with tests and documentation.
3. Open a pull request and fill in the template. CI must pass.
4. A code owner reviews it. New pushes after an approval need a new approval, and every review thread must be
   resolved before merging.

By contributing you agree that your contribution is licensed under the [MIT License](LICENSE).
