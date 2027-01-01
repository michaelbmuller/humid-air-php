# Contributing

## Reporting incorrect results

Open a [bug report](https://github.com/michaelbmuller/humid-air-php/issues/new/choose) with the call
you made, the result, and the value you expected and where it comes from, such as a table in
IAPWS G8-10 or another humid-air program. Include the package and PHP versions.

## Pull requests

1. Fork the repository and branch from `main`.
2. Add tests. Values should come from the IAPWS releases, with the table or equation cited.
3. Run the checks:

   ```bash
   composer test
   composer analyse
   composer format
   ```

4. Add an entry under `[Unreleased]` in [CHANGELOG.md](CHANGELOG.md).

Changes to the public API (`HumidAir`, `State`, `Constants`, and the exceptions) follow
semantic versioning. Classes and methods marked `@internal` can change freely.
