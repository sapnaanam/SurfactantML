"""Regenerate private intermediate tables from two hash-verified files."""
import hashlib,zipfile,sys,shutil,subprocess,os
from pathlib import Path
csv,j=[Path(x).resolve() for x in sys.argv[1:]]
for f,h in [(csv,'8aef8b25aa0e6b1568c4edacd1c75263b71c8518000f2fcb8d0daec406fce400'),(j,'748a29d08341bd8e868247d609401301495e24b3c1d88ed3b0ec065e2cdb12f3')]:
 if hashlib.sha256(f.read_bytes()).hexdigest()!=h:raise ValueError(f)
p=Path('../private/input').resolve();p.mkdir(exist_ok=True,parents=True)
z=p/'snapshot.zip'
with zipfile.ZipFile(z,'w') as f:f.write(csv,'SurfPro-main/data/surfpro_literature.csv')
os.environ.update(PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
for k,args in dict(run=[z,j],extend=[],advanced=[],thermo=[z,j],integrated=[j],refine=[],full_phase=[j],data=[z,j]).items():
 f=p/(k+'.py');shutil.copy(Path('preparation')/f.name,f)
 with open(p/(k+'.log'),'w') as log:subprocess.run([sys.executable,f,*args],cwd=p,stdout=log,stderr=subprocess.STDOUT,check=True)
for name in ['equation_candidates','isothermal_equations']:shutil.copy(Path('preparation')/(name+'.csv'),p)
subprocess.run([sys.executable,'corrected.py',p,z,j],check=True)
subprocess.run([sys.executable,'figures.py'],check=True)
