# Repository notes

Development setup, tests, golden regeneration and releases are in
`CONTRIBUTING.md`; `nox -l` lists every session.

- `nox -s test_min`, `test_latest` and `test_all` run only the golden
  consistency and compatibility-contract tests against other RDKit releases;
  `nox -s test` and `test_reference` run the full suite.
- A change that deliberately alters standardization output must regenerate the
  goldens (`nox -s regenerate_golden`, needs network access to
  `ftp.ebi.ac.uk`) and call out the diff in the PR.
