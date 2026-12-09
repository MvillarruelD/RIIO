# Contributing

Open an issue with the software version (`tfop --version`), operating system, exact command, and a
minimal reproducible input. Remove credentials and private sequences from logs before posting.

For pull requests:
- Explain the intended behavior and confirm whether predictions change.
- Run `ruff check predictor tests tools`, `pytest`, and `pytest -m released_data`.
- Keep reference data (`predictor/data/`) immutable at runtime; caches and outputs belong outside the
  installed package.
- Preserve third-party attribution in `THIRD_PARTY_NOTICES.md` and `LICENSES/`.
- Run `python tools/release_check.py --selftest-timeout 120` for packaging changes. It verifies a
  built wheel installed in a clean virtual environment outside the checkout.
