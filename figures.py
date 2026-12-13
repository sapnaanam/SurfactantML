from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
from sklearn.metrics import confusion_matrix
r=pd.read_csv('regression.csv').set_index('model')
p=pd.read_csv('phase.csv')
c=pd.read_csv('coefficients.csv')
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':12,'axes.titleweight':'bold'})
def save(k):
 plt.tight_layout()
 plt.savefig('figures/'+k+'.png',dpi=400)
 plt.close()
fig,ax=plt.subplots(1,2,figsize=(8.4,3.7))
v=r.loc[['group_RF','family_RF','similarity_RF','source_RF'],'R2']
ax[0].barh(['Parent','Family','Similarity','Source'],v,color='#146862')
ax[0].set(xlabel='Pooled held-out R²',title='A   Forest transfer',xlim=(0,.78))
for i,y in enumerate(v):ax[0].text(y+.01,i,f'{y:.3f}',va='center')
q=p.pivot(index='sample',columns='model',values='accuracy').loc[['restricted','expanded','screen','range'],['structure','ratio']]
q.index=['Restricted','Expanded','Screen','Range'];q.columns=['Structure','Ratio'];q.plot.barh(ax=ax[1],color=['#146862','#b24d2a'])
ax[1].set(title='B   Phase accuracy',ylabel='',xlim=(0,1));ax[1].legend(loc='lower center',bbox_to_anchor=(.5,-.31),ncol=2,fontsize=10,frameon=False)
save('transfer')
d=pd.read_csv('../private/iso.csv')
fig,ax=plt.subplots(1,2,figsize=(8.4,3.7))
for i,(x,y) in enumerate([(d.y,d.p),(d.p,d.p-d.y)]):
 bins=np.array_split(np.argsort(x.values),10);ax[i].errorbar([x.iloc[j].mean() for j in bins],[y.iloc[j].mean() for j in bins],yerr=[y.iloc[j].std() for j in bins],fmt='o',capsize=3,color=['#146862','#b24d2a'][i])
ax[0].plot([0,7],[0,7],'k--')
ax[0].set(xlabel='Observed pCMC',ylabel='Predicted pCMC',title='A   Nested selection at 25 °C')
ax[1].axhline(0,color='black',ls='--');ax[1].set(xlabel='Predicted pCMC',ylabel='Predicted minus observed',title='B   Held-out errors')
save('residuals')
fig,ax=plt.subplots(1,2,figsize=(8.5,4.5))
for a,name in zip(ax,['restricted','expanded']):
 d=pd.read_csv('../private/'+name+'.csv');labs=sorted(d.y.unique())
 mat=confusion_matrix(d.y,d.ratio,labels=labs,normalize='true')
 a.imshow(mat,cmap='Blues',vmin=0,vmax=1)
 a.set_xticks(range(len(labs)),labs,rotation=90,fontsize=9);a.set_yticks(range(len(labs)),labs,fontsize=9)
 a.set(title=name.capitalize(),xlabel='Predicted',ylabel='Observed')
 for (i,j),v in np.ndenumerate(mat):
  if v>=.005:a.text(j,i,round(v*100),ha='center',va='center',fontsize=8.5,color='white' if v>.55 else 'black')
save('confusion')
fig,axes=plt.subplots(1,4,figsize=(8.5,2.9),sharey=True)
for ax,t in zip(axes,['logP','TPSA','HBD','t']):
 for z in c[c.term==t].itertuples():
  j=int(z.fit=='iso');ax.plot([z.low,z.high],[j,j],color='#146862',lw=3);ax.scatter(z.estimate,j,c='k',zorder=3)
 ax.set(title='T − 25' if t=='t' else t,ylim=(-.5,1.5));ax.set_yticks([0,1],['Mixed','25 °C']);ax.tick_params(axis='x',rotation=25)
save('coefficients')

