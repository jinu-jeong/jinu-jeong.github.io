"""Refresh the browser subset from the local DiffGLE v2 paper archive."""
from pathlib import Path
import subprocess, zipfile, io, struct
here=Path(__file__).resolve().parent
rev='c10b3e4b60b3474a8aa2c8917159979dd2f951e4'
def read(path):
    return subprocess.check_output(['git','show',rev+':'+path],cwd=here.parents[1]/'Differentiable_GLE')
archive=zipfile.ZipFile(io.BytesIO(read('paper_data/optimization_histories/h2o_original_fromscratch/history_arrays.npz')))
h=struct.unpack('<1000d',archive.read('filters.npy')[-8000:])
force=[float(row.split()[3]) for row in read('Data/H2O/CG/CG_CG.pot').splitlines()[3:] if row.strip()]
assert len(force)==450
memory=[sum(a*b for a,b in zip(h,h[j:]))*18/48.88821/(.001987191*300) for j in range(1000)]
print('FDT kernel at lag zero:',memory[0])
(here/'water.bin').write_bytes(struct.pack('<2450f',*force,*h,*memory))
