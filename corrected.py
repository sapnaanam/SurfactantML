"""Run from the candidate root with a private prior-stage results directory."""
import sys,hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.ensemble import RandomForestRegressor,RandomForestClassifier,ExtraTreesRegressor
from sklearn.linear_model import LinearRegression,Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.dummy import DummyRegressor
from sklearn.metrics import mean_absolute_error,r2_score,accuracy_score,balanced_accuracy_score,f1_score,classification_report,confusion_matrix
from rdkit import Chem,DataStructs
from rdkit.Chem import rdFingerprintGenerator
from scipy.sparse.csgraph import connected_components
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
base=Path(sys.argv[1])
out=Path('../private');out.mkdir(exist_ok=True)
def read(k):return pd.read_csv(base/(k+'.csv'))
def digest(s):return hashlib.sha256(str(s).encode()).hexdigest()
def order(d):
 assert d.uid.is_unique
 return d.sort_values('uid').reset_index(drop=True)
def folds(d,key,name,n=5):
 def assign(g):
  counts=g.value_counts().to_dict()
  load=[0]*n;mapping={}
  for k in sorted(counts,key=lambda k:(-counts[k],digest(k),str(k))):
   f=load.index(min(load));load[f]+=counts[k];mapping[k]=f
  return g.map(mapping)
 v=assign(d[key])
 assert v.nunique()==n and v.equals(assign(d[key].iloc[::-1]).iloc[::-1])
 pd.DataFrame(dict(uid=d.uid,fold=v)).sort_values('uid').to_csv(out/(name+'.folds'),index=False)
 for i in range(n):
  tr=d[v!=i];te=d[v==i]
  assert not set(tr[key])&set(te[key])
  yield tr,te
a=read('advanced_cmc');s=read('sources')
assert (a.group==s.group).all() and np.allclose(a.pCMC,s.pCMC)
raw=pd.read_csv(zipfile.ZipFile(sys.argv[2]).open('SurfPro-main/data/surfpro_literature.csv'))
raw=raw.dropna(subset=['pCMC','Temp_Celsius']).reset_index(drop=True)
assert (raw.SMILES.map(lambda x:Chem.MolToSmiles(Chem.MolFromSmiles(x)))==s.full).all()
a['uid']=s.full.map(digest);a['source']=s.source;a['clean']=(s.net==0)&(raw.Surfactant_Type!='mixture')
a['saltMW']=s.mw;a=order(a)
cols='MW logP TPSA HBD HBA rotatable carbon charge rings T'.split()
fp=[rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048).GetFingerprint(Chem.MolFromSmiles(x)) for x in a.group]
a['similarity']=connected_components(np.array([DataStructs.BulkTanimotoSimilarity(f,fp) for f in fp])>=.8,directed=False)[1]
rows=[]
def report(label,d,p):
 rows.append([label,len(d),mean_absolute_error(d.pCMC,p),r2_score(d.pCMC,p)])
 pd.DataFrame(dict(uid=d.uid,y=d.pCMC,p=p)).to_csv(out/(label+'.csv'),index=False)
 print(rows[-1],flush=True)
def rf():return RandomForestRegressor(n_estimators=100,min_samples_leaf=3,random_state=42,n_jobs=4)
def ridge():return make_pipeline(StandardScaler(),Ridge(alpha=10))
def regress(d,key,name,models):
 d=order(d);p={k:np.zeros(len(d)) for k in models}
 for tr,te in folds(d,key,name):
  for k,(m,x,target) in models.items():
   q=m.fit(tr[x],tr[target]).predict(te[x])
   if target=='G':q=-1000*q/(8.314462618*(te['T']+273.15)*np.log(10))-np.log10(55.5)
   p[k][te.index]=q
 for k,y in p.items():report(name+'_'+k,d,y)
for key in ['group','family','source','similarity']:
 models={'RF':(rf(),cols,'pCMC')}
 if key in ['group','family']:models.update(mean=(DummyRegressor(),cols,'pCMC'),ridge=(ridge(),cols,'pCMC'))
 if key=='family':
  models['salt']=(rf(),cols+['saltMW'],'pCMC')
  bits=list(map(str,range(128)))
  gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=128)
  a=pd.concat([a,pd.DataFrame([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(x)) for x in a.group],columns=bits)],axis=1)
  for k,x in [('ET',cols),('FP',cols+bits)]:models[k]=(ExtraTreesRegressor(n_estimators=35,min_samples_leaf=3,random_state=42,n_jobs=4),x,'pCMC')
 regress(a,key,key,models)
regress(a[a.clean],'family','clean',{'RF':(rf(),cols,'pCMC')})
d=read('thermo_predictions');d['uid']=d.full.map(digest);d=order(d)
regress(d,'family','energy',{t:(ridge(),cols,t) for t in ['G','pCMC']})
d['t']=d['T']-25;d['polar_per_C']=d.TPSA/d.carbon.clip(lower=1);d['logP2']=d.logP**2
rng=np.random.default_rng(42);coef=[]
for tag,b,file in [('iso',order(d[d['T']==25]),'isothermal_equations'),('mixed',d,'equation_candidates')]:
 forms=[k.split('+') for k in sorted(read(file).terms)]
 p=np.zeros(len(b));fixed=p.copy();terms=['logP','TPSA','HBD']+(['t'] if tag=='mixed' else [])
 def fit(u,v,x):return LinearRegression().fit(u[x],u.pCMC).predict(v[x])
 for i,(tr,te) in enumerate(folds(b,'family',tag)):
  inner=list(folds(tr,'family',tag+str(i),4))
  best=min(forms,key=lambda x:np.mean([mean_absolute_error(v.pCMC,fit(u,v,x)) for u,v in inner]))
  print(tag,i,best)
  p[te.index]=fit(tr,te,best);fixed[te.index]=fit(tr,te,terms)
 report(tag,b,p);report(tag+'_fixed',b,fixed)
 gs=list(b.groupby('family').indices.values())
 def params(ix):
  m=LinearRegression().fit(b[terms].values[ix],b.pCMC.values[ix]);return np.r_[m.intercept_,m.coef_]
 boot=[params(np.concatenate([gs[i] for i in rng.integers(len(gs),size=len(gs))])) for _ in range(1000)]
 for k,t in enumerate(['intercept']+terms):coef.append([tag,t,params(slice(None))[k],*np.percentile(np.array(boot)[:,k],[2.5,97.5]),*( [b[t].min(),b[t].max()] if k else [None,None])])
pd.DataFrame(coef,columns='fit term estimate low high min max'.split()).to_csv('coefficients.csv',index=False)
pd.DataFrame(rows,columns='model n MAE R2'.split()).to_csv('regression.csv',index=False)
ph=json.load(open(sys.argv[3],encoding='utf8'))
b=read('full_phase_predictions')
aux=a[~a.family.isin(b.family)]
reg=RandomForestRegressor(n_estimators=60,min_samples_leaf=3,n_jobs=4,random_state=42).fit(aux[cols],aux.pCMC)
b['pc']=reg.predict(b[cols]);b['lr']=np.log10(10*b.wt.clip(lower=1e-6)/b.MW)+b.pc
r=read('refined_predictions');r['pc']=r.pCMC;r['lr']=r.log_ratio_proxy
rows=[];classes=[]
for name,v in [('restricted',r),('expanded',b),('source_phase',b),('screen',b[~b.record.isin([68,83])&b['T'].between(0,100)]),('range',b[~b.record.isin([68,83])&b['T'].between(20,40)&(b.wt>0)])]:
 v=v.copy();v['uid']=[digest((int(i),float(t),float(w))) for i,t,w in zip(v.record,v['T'],v.wt)]
 v['source']=v.record.map(lambda i:str(ph[str(i)]['Source']))
 v=order(v);x=['T','wt']+cols[:-1]
 models={'conditions':x[:2],'structure':x,'cmc':x+['pc'],'ratio':x+['pc','lr']}
 if name=='restricted':models.update(salt=x+['pc','log_salt_ratio'],mole=x+['pc','log_Xratio'])
 preds={k:np.empty(len(v),object) for k in models}
 for tr,te in folds(v,'source' if name=='source_phase' else 'family',name):
  for k,f in models.items():
   preds[k][te.index]=RandomForestClassifier(n_estimators=100 if name=='restricted' else 60,min_samples_leaf=5,n_jobs=4,random_state=42).fit(tr[f],tr.phase).predict(te[f])
 pd.DataFrame(dict(uid=v.uid,y=v.phase,**preds)).to_csv(out/(name+'.csv'),index=False)
 for k,p in preds.items():
  rows.append([name,k,len(v),v.family.nunique(),accuracy_score(v.phase,p),balanced_accuracy_score(v.phase,p),f1_score(v.phase,p,average='macro')])
  for lab,z in classification_report(v.phase,p,output_dict=True,zero_division=0).items():
   if lab in set(v.phase):classes.append([name,k,lab,*z.values()])
 ix=list(v.groupby('family').indices.values())
 delta=(preds['ratio']==v.phase).astype(int)-(preds['structure']==v.phase).astype(int)
 print(name,rows[-1],np.percentile([delta.values[np.concatenate([ix[j] for j in rng.integers(len(ix),size=len(ix))])].mean() for _ in range(1000)],[2.5,97.5]),flush=True)
 pd.DataFrame(rows,columns='sample model n families accuracy balanced macroF1'.split()).to_csv('phase.csv',index=False)
pd.DataFrame(classes,columns='sample model label precision recall F1 support'.split()).to_csv('classes.csv',index=False)
