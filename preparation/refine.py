from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from sklearn.model_selection import GroupKFold,cross_val_predict
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score,f1_score,balanced_accuracy_score,recall_score
p=Path(__file__).parent;a=pd.read_csv(p/'integrated_predictions.csv');j=pd.read_csv(p/'exact_identity_overlap.csv');j['salt_MW']=j.full.map(lambda s:Descriptors.MolWt(Chem.MolFromSmiles(s)));j=j[['record','CMC_T_C','salt_MW']].drop_duplicates();assert not j.duplicated(['record','CMC_T_C']).any();a=a.merge(j,left_on=['record','T'],right_on=['record','CMC_T_C'],validate='many_to_one');assert len(a)==664
# mass fraction to formula-unit mole fraction, no density needed; dilute CMC mole fraction proxy
ns=a.wt/a.salt_MW;nw=(100-a.wt)/18.01528;a['X']=ns/(ns+nw);a['log_Xratio']=np.log10(a.X)+a.pCMC+np.log10(55.5);a['log_salt_ratio']=np.log10(10*a.wt/a.salt_MW)+a.pCMC
cols=['MW','logP','TPSA','HBD','HBA','rotatable','carbon','charge','rings'];base=['T','wt','pCMC']+cols;rows=[];labels=['L1','La','H1'];cv=GroupKFold(5)
for name,features in [('conditions',['T','wt']),('ratio_parent',['T','wt','pCMC','log_ratio_proxy']+cols),('ratio_salt',['T','wt','pCMC','log_salt_ratio']+cols),('ratio_mole_fraction',['T','wt','pCMC','log_Xratio']+cols),('ratio_only',['T','log_Xratio'])]:
 for weight in [None,'balanced']:
  pred=cross_val_predict(RandomForestClassifier(n_estimators=100,min_samples_leaf=5,random_state=42,n_jobs=4,class_weight=weight),a[features],a.phase,groups=a.family,cv=cv);key=name+('_balanced' if weight else '');a[key]=pred;rows.append([key,accuracy_score(a.phase,pred),f1_score(a.phase,pred,average='macro'),balanced_accuracy_score(a.phase,pred),*recall_score(a.phase,pred,labels=labels,average=None,zero_division=0)])
r=pd.DataFrame(rows,columns=['model','accuracy','macro_F1','balanced_accuracy','recall_L1','recall_La','recall_H1']);print(r.to_string(index=False));r.to_csv(p/'refined_metrics.csv',index=False);a.to_csv(p/'refined_predictions.csv',index=False)
