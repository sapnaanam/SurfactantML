import pandas as pd,numpy as np,json,zipfile,sys
from rdkit import Chem,RDLogger
from rdkit.Chem import Descriptors
RDLogger.DisableLog('rdApp.*')
s=pd.read_csv(zipfile.ZipFile(sys.argv[1]).open('SurfPro-main/data/surfpro_literature.csv'))
print(s.shape,s.duplicated().sum(),s.isna().sum(),s.Surfactant_Type.value_counts(),s.Ref_CMC.nunique(),s.SubRef_CMC.nunique())
print(s[['CMC','pCMC','Temp_Celsius']].describe())
err=(s.pCMC+np.log10(s.CMC)).abs()
print('error',err.max(),(err>1e-6).sum())
def ident(x):
 m=Chem.MolFromSmiles(str(x))
 if not m:return [None]*6
 fs=Chem.GetMolFrags(m,asMols=True)
 p=max(fs,key=lambda f:f.GetNumHeavyAtoms())
 return [Chem.MolToSmiles(m),Chem.MolToSmiles(p),len(fs),Chem.GetFormalCharge(m),Chem.GetFormalCharge(p),Descriptors.MolWt(m)]
def audit(df):
 a=pd.DataFrame(df.SMILES.map(ident).tolist(),columns=['full','group','pieces','net','charge','mw'])
 print('invalid',a.full.isna().sum(),'unique',a.nunique(),'multifragment',sum(a.pieces>1),a.net.value_counts(),a.charge.value_counts())
 return a
a=audit(s)
print('MW discrepancies >0.1',((a.mw-s.Molecular_Weight).abs()>.1).sum())
a['source']=s.SubRef_CMC.fillna(s.Ref_CMC).fillna('missing')
a['T']=s.Temp_Celsius
a['pCMC']=s.pCMC
a.dropna().to_csv('sources.csv',index=False)
ph=json.load(open(sys.argv[2],encoding='utf8'))
b=pd.DataFrame(ph.values())
print(len(b),b.drop(columns='Data').isna().sum(),b.Type.value_counts(),b.Source.astype(str).nunique())
audit(b)
rows=[]
for v in ph.values():
 d=v['Data']
 t,w=[np.array(json.loads(d[k])) for k in ['temperature_(degC)','composition_(wt%)']]
 m=np.array([json.loads(d[k]) for k in d if k not in ['temperature_(degC)','composition_(wt%)']])
 valid=(m==1).sum(0)==1
 rows.append([len(t),valid.sum(),(valid & ((m>0).sum(0)>1)).sum(),len(t)-len(set(zip(t,w))),np.isnan(m).sum(),t.min(),t.max(),w.min(),w.max()])
r=np.array(rows)
print('total, hard, mixedHard, repeat, nan, ranges',r[:,:5].sum(0),r[:,5:].min(0),r[:,5:].max(0))
