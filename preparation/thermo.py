from pathlib import Path
import json,zipfile,sys
import numpy as np,pandas as pd
from rdkit import Chem,RDLogger
from sklearn.model_selection import GroupKFold,cross_val_predict
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_absolute_error,r2_score
RDLogger.DisableLog('rdApp.*');p=Path(__file__).parent
z=zipfile.ZipFile(sys.argv[1]);s=pd.read_csv(z.open('SurfPro-main/data/surfpro_literature.csv')); ph=json.load(open(sys.argv[2]));a=pd.read_csv(p/'family_cmc_predictions.csv')
def canon(x,parent=False):
 m=Chem.MolFromSmiles(str(x));return None if m is None else Chem.MolToSmiles(max(Chem.GetMolFrags(m,asMols=True),key=lambda m:m.GetNumHeavyAtoms()) if parent else m)
s['full']=s.SMILES.map(canon);s['group']=s.SMILES.map(lambda x:canon(x,True));s['T']=s.Temp_Celsius
# preserve only unambiguous original row matches
keys=['group','T','pCMC'];s1=s.dropna(subset=keys).drop_duplicates(keys,keep=False);n=a.merge(s1[keys+['Surfactant_Type','full']],on=keys);n=n[n.Surfactant_Type.isin(['non-ionic','sugar-based non-ionic'])].copy();n=n[n.charge==0].copy();n['G']=-8.314462618*(n['T']+273.15)*np.log(10)*(n.pCMC+np.log10(55.5))/1000
# compare direct pCMC regression with G regression back-transformed to pCMC, same features and folds
rows=[];cv=GroupKFold(5)
for name,cols in [('carbon',['carbon']),('physical',['carbon','TPSA','logP','T']),('all',['MW','logP','TPSA','HBD','HBA','rotatable','carbon','charge','rings','T'])]:
 for target in ['pCMC','G']:
  pred=cross_val_predict(make_pipeline(StandardScaler(),Ridge(alpha=10)),n[cols],n[target],groups=n.family,cv=cv);pc=pred if target=='pCMC' else -pred*1000/(8.314462618*(n['T']+273.15)*np.log(10))-np.log10(55.5);n[name+'_'+target]=pc;rows.append([name,target,len(n),n.family.nunique(),mean_absolute_error(n.pCMC,pc),r2_score(n.pCMC,pc)])
print(pd.DataFrame(rows).to_string(index=False));pd.DataFrame(rows,columns=['features','target','n','families','pCMC_MAE','pCMC_R2']).to_csv(p/'thermo_metrics.csv',index=False);n.to_csv(p/'thermo_predictions.csv',index=False)
# exact whole canonical SMILES (including counterions), match phase record and nearest grid temperature, no extrapolation
q=pd.DataFrame([{'record':k,'name':v['Name'],'full':canon(v['SMILES']),'phase_type':v['Type'],'source':v['Source']} for k,v in ph.items()]);j=s.dropna(subset=['full']).merge(q.dropna(subset=['full']),on='full');out=[]
for _,r in j.iterrows():
 if pd.isna(r.CMC) or pd.isna(r['T']):continue
 v=ph[r.record];d=v['Data'];t=np.array(json.loads(d['temperature_(degC)']));w=np.array(json.loads(d['composition_(wt%)']));delta=np.abs(t-r['T']);ix=np.flatnonzero(delta==delta.min());
 # report grid proximity only, not CMC-derived phase boundary
 out.append([r.record,r['name'],r.full,r.Surfactant_Type,r.phase_type,r.CMC,r['T'],float(t[ix[0]]),float(delta.min()),len(ix),r.Ref_CMC,r.source])
f=pd.DataFrame(out,columns=['record','name','full','surfpro_type','phdat_type','CMC_M','CMC_T_C','nearest_phase_T_C','delta_T_C','grid_points','CMC_reference','phase_source']);f.to_csv(p/'exact_identity_overlap.csv',index=False);print('exact all',len(j),j.full.nunique(),'with cmc temp',len(f),f.full.nunique(),'within 1C',sum(f.delta_T_C<=1));print(f[['name','delta_T_C']].to_string(index=False))
