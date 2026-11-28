# Original paper implementation used as a test oracle

These four source files are retained unchanged from the supplied MIT-licensed
`strip_packing_nanobind_uv_2026-10-10_v2.tar.zst` implementation. See [LICENSE](LICENSE).
They are not linked to the Rust library or executed by normal packing commands.

The C++ kernels generate the independent expectations in
[`../fixtures/native_goldens.json`](../fixtures/native_goldens.json). The Python
frontends document the original preprocessing and are retained for provenance.
The fixture records SHA-256 hashes of all four original sources.

From the repository root, rebuild the C++ oracle and write a new candidate file:

```bash
uv run scripts/generate_paper_golden.py --output output/regenerated_goldens.json
```

This requires a C++17 compiler and Python 3.12 or newer; uv resolves CMake,
Ninja and nanobind from the script's dependency declaration. No supplied wheel
or private file is required. Build-specific binary hashes can change. Compare
the four numerical sections (`continuous_geometry`, `continuous_lines`,
`raster_geometry`, `raster_lines`) and `source_sha256` with the tracked fixture.
Never replace expected values with results computed by the Rust solver.

The normal Rust tests read the tracked JSON and require neither Python nor C++.
