# CPU release provenance

This repository was extracted from the local DGFoam development history.

- Source branch: `gDGFoam_v1.00`
- Source tip: `ea9815027a6d8cbca0f52c587b0e504c0293bd6c`
- Source commits: 150
- Filtered tip before CPU release preparation: `2c92ea1ea8e236d8fd065385c7a3dcecab1205de`
- Tool: git-filter-repo 2.47.0, default empty-commit pruning.

`commit-map.txt` maps original commit IDs to filtered IDs. All-zero IDs denote
removed commits. Author/committer names, email addresses and timestamps are
retained for surviving commits. Messages are retained subject to filter-repo's
normal rewriting of references to other commit IDs. Commit signatures cannot
be retained when commit contents change. SHA mapping supports traceability;
Git metadata by itself is not independent proof of authorship.

The allowlist in `keep-paths.txt` was applied to every source commit. GPU
libraries, GPU solvers, CUDA tests, the historical `src/gpuInterface/`,
generated documentation, build products and source archives were excluded.
Device dispatch headers and their umbrella include were removed throughout
history; the CPU model-ID macro remains. The extraction rule and blob callback
are included for review. `extract.py` records the original local paths and is
an extraction record; adjust paths before reusing it elsewhere.

CPU-side host configuration headers, model manifests and packing methods in
`src/` remain because current CPU libraries depend on them. Shared numerical
formulas used by CPU remain as well, including conditional host/device
annotations. This is an extraction of CPU-buildable sources, not an assertion
that every retained file or historical message lacks the word GPU.

A final preparation commit updates the build entry points and documentation.
Older filtered snapshots preserve development history and are not individually
certified to build. No compilation or numerical validation was performed for
this extraction. Shell syntax checks passed for 12 CPU build/clean entry points, and all explicit
source paths listed in `Make/files` exist. See `verification.json` for the
historical metadata, path and blob checks. No remote is configured and nothing
has been published.

Do not merge the unfiltered development branch into this repository: doing so
would reintroduce its original GPU history. Transfer future CPU changes as
reviewed patches or repeat the extraction in an independent clone.
