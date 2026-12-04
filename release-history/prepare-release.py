from pathlib import Path
import subprocess,shutil,json,re
root=Path('/tmp/DGFoam-cpc-cpu')
audit=Path('/tmp/DGFoam-cpc-cpu-provenance')
def git(*args): return subprocess.check_output(['git','-C',str(root),*args]).decode().strip()
subprocess.run(['git','-C',str(root),'branch','-m','release/cpc-cpu'],check=True)
for name in ['Allwmake','Allwclean']:
 p=root/'applications/solvers/compressible'/name
 s=p.read_text();s=re.sub(r'\nif \[ "\$\{DG_BUILD_GPU_SOLVERS:-0\}".*?\nfi\n','\n',s,flags=re.S);p.write_text(s)
for name in ['AllwmakeCPU','AllwcleanCPU']:
 p=root/name;p.write_text(p.read_text().replace('DG_BUILD_GPU_SOLVERS=0 ',''))
p=root/'README.md';s=p.read_text().replace('- future GPU-oriented solver architecture.','- CPU execution using OpenFOAM libraries and `wmake`.')
s=s.replace('## Quick Start','## Build the CPU release\n\nSource your OpenFOAM environment, then run:\n\n```bash\nsource etc/bashrc\n./AllwmakeCPU\n```\n\nUse `./AllwcleanCPU` to clean the CPU build. See [release provenance](release-history/README.md) for the history extraction and source commit mapping.\n\n## Quick Start',1);p.write_text(s)
p=root/'docs/installation.md';s=p.read_text();start=s.index('This script builds the CPU libraries');end=s.index('If the compilation finishes',start);s=s[:start]+'This script builds the CPU libraries, utilities and CPU solvers with OpenFOAM `wmake`.\n\n'+s[end:];p.write_text(s)
p=root/'docs/developer-guide/build-system.md';p.write_text('''# CPU build system

Source OpenFOAM, then source `etc/bashrc` from this repository.

```bash
BUILD_JOBS=8 ./AllwmakeCPU
./AllwcleanCPU
```

`AllwmakeCPU` builds the libraries in `src/`, then the utilities and solvers in
`applications/`. The CPU solvers are `DGCompressibleFoam` and
`DGCompressibleScalarTransportFoam`. Builds use OpenFOAM `wmake` and the active
OpenFOAM precision, label size and compile mode. Outputs are placed under
`platforms/$WM_OPTIONS/`.
''')
p=root/'mkdocs.yml';s=p.read_text();start=s.index('  - Developer Guide (GPU):');end=s.index('#  - API Notes:',start);s=s[:start]+s[end:];p.write_text(s)
p=root/'.gitignore';s=p.read_text().replace('# Local CUDA test artifacts\nbuild/\nbuild-profile/\ntestCUDA/build/\ntestCUDA/.vscode/','# Local build artifacts\nbuild/\nbuild-profile/');p.write_text(s)
# Keep complete SHA correspondence as data, without any original Git objects.
history=root/'release-history';history.mkdir()
shutil.copy2(root/'.git/filter-repo/commit-map',history/'commit-map.txt')
shutil.copy2(audit/'source.json',history/'source.json')
shutil.copy2(audit/'extract.py',history/'extract.py')
shutil.copy2(audit/'blob-callback.py',history/'blob-callback.py')
shutil.copy2(audit/'keep-paths.txt',history/'keep-paths.txt')
shutil.copy2(audit/'prepare-release.py',history/'prepare-release.py')
source=json.loads((audit/'source.json').read_text())
(history/'README.md').write_text(f'''# CPU release provenance

This repository was extracted from the local DGFoam development history.

- Source branch: `{source['branch']}`
- Source tip: `{source['commit']}`
- Source commits: {source['commits']}
- Filtered tip before CPU release preparation: `{git('rev-parse','HEAD')}`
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
this extraction. No remote is configured and nothing has been published.

Do not merge the unfiltered development branch into this repository: doing so
would reintroduce its original GPU history. Transfer future CPU changes as
reviewed patches or repeat the extraction in an independent clone.
''')
print('CPU release preparation written; filtered commits:',git('rev-list','--count','HEAD'))
