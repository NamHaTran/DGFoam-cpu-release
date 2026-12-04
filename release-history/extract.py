from pathlib import Path
import subprocess, re, json
source=Path('/home/namhtran/DGFoam')
audit=Path('/tmp/DGFoam-cpc-cpu-provenance')
def git(*args): return subprocess.check_output(['git', '-C',str(source),*args])
paths=sorted(set(git('-c','diff.renames=false','log','HEAD','--format=','--name-only').decode().splitlines())-{''})
roots={'src','applications','tutorials','OFCustomizedSolvers','thirdPartySources','pythonCodes','etc','docs'}
files={'.gitignore','README.md','mkdocs.yml','Allwmake','Allwclean','Allclean','AllwmakeCPU','AllwcleanCPU','Couette_Case8x4x4_setup.svg','cylinder_Kn0_05_setup.svg','dgfoam_architecture.svg','dgfoam_architecture.png','plotCylinderRawEnergyResiduals.gp','plotCylinderRawResiduals.gp','refHexBasisDomain.svg'}
def keep(p):
 parts=p.split('/')
 if parts[0] not in roots and p not in files: return False
 if any(x in {'lnInclude','.vscode','__pycache__','backup','backupCode','backupCode_2_field','reference_2DCode'} or x.startswith('linux64') for x in parts): return False
 if p.endswith(('.o','.so','.a','.dep','.pyc','.zip','.tar','.xz','.gz','.7z','.cu','.cuh')): return False
 if parts[-1] in {'CMakeLists.txt','gpuModelIdDispatch.H','idRegistry.md'}: return False
 if p.startswith(('src/gpuInterface/','docs/developer-guide-gpu/','docs/cpu-gpu-communication/')): return False
 if p in {'etc/miscellaneous/check_gpu_precision.py','docs/developer-guide/gpu-data-layout-optimization.md','src/DGMethod/dgBoundaryFields/README.md'}: return False
 if any(x.startswith('gDG') for x in parts): return False
 return True
kept=[p for p in paths if keep(p)]
(audit/'keep-paths.txt').write_text(''.join('literal:'+p+'\n' for p in kept))
(audit/'excluded-paths.txt').write_text('\n'.join(p for p in paths if not keep(p))+'\n')
(audit/'source.json').write_text(json.dumps({'repository':str(source),'branch':git('branch','--show-current').decode().strip(),'commit':git('rev-parse','HEAD').decode().strip(),'commits':int(git('rev-list','--count','HEAD'))},indent=2)+'\n')
print('Paths retained:',len(kept),'excluded:',len(paths)-len(kept))
