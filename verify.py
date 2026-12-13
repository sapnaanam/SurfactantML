import csv,hashlib,sys,zipfile
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
def read(f):
 with open(f,encoding='utf-8-sig') as h:return list(csv.DictReader(h))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
r=read('regression.csv');p=read('phase.csv');c=read('coefficients.csv')
m=Path('FINAL_MANUSCRIPT.md').read_text(encoding='utf-8-sig')
assert len(r)==18 and len(p)==22 and len(c)==9
for t in r:
 if t['model'] in ('iso','mixed','group_RF','family_RF','source_RF','similarity_RF'):
  assert format(float(t['R2']),'.4f') in m,t
for t in p:
 if t['model'] in ('structure','ratio') and not(t['sample']=='restricted' and t['model']=='structure'):
  assert format(float(t['accuracy']),'.2%') in m,t
for t in c:assert format(abs(float(t['estimate'])),'.8f' if t['term']=='TPSA' else '.6f') in m,t
assert all(float(t['recall'])==0 for t in read('classes.csv') if t['sample']=='restricted' and t['label']=='H1')
with zipfile.ZipFile('FINAL_MANUSCRIPT.docx') as z:
 assert z.testzip() is None
 for f in Path('figures').glob('*.png'):
  assert f.name in m and ('--private' in sys.argv or any(z.read(n)==f.read_bytes() for n in z.namelist() if n.startswith('word/media/')))
if Path('SHA256SUMS').exists() and '--private' not in sys.argv:
 for line in Path('SHA256SUMS').read_text().splitlines():assert sha(Path(line[66:]))==line[:64],line
if '--private' in sys.argv:
 import numpy as np,pandas as pd
 root=Path('../private')
 lines=Path('folds.sha256').read_text().splitlines()
 assert len(lines)==23
 for line in lines:
  f=root/line[66:]
  assert hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==line[:64],f
  d=pd.read_csv(f);assert d.uid.is_unique
  if f.stem[-1].isdigit():
   outer=pd.read_csv(root/(f.stem[:-1]+'.folds'))
   assert set(d.uid)==set(outer.uid[outer.fold!=int(f.stem[-1])])
 for t in r:
  d=pd.read_csv(root/(t['model']+'.csv'))
  assert len(d)==int(t['n']) and np.allclose([abs(d.y-d.p).mean(),1-((d.y-d.p)**2).sum()/((d.y-d.y.mean())**2).sum()],[float(t['MAE']),float(t['R2'])])
 for t in p:
  d=pd.read_csv(root/(t['sample']+'.csv'))
  pred=d[t['model']]
  a=pd.crosstab(d.y,pred).reindex(index=sorted(d.y.unique()),columns=sorted(d.y.unique()),fill_value=0).values
  h=np.diag(a)
  assert np.allclose([(d.y==pred).mean(),(h/a.sum(1)).mean(),(2*h/(a.sum(1)+a.sum(0))).mean()],[float(t[k]) for k in ['accuracy','balanced','macroF1']])
print('Verification passed')


if '--private' in sys.argv:
 d=pd.read_csv(root/'restricted.csv').merge(pd.read_csv(root/'restricted.folds'),on='uid',validate='one_to_one')
 assert len(d)==664
 assert all(d.loc[d.fold!=i,'y'].mode().iat[0]=='L1' for i in range(5))
 assert (d.y=='L1').sum()==518 and '78.01%' in m
 print('Restricted baseline verified')

