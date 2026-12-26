from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
p=argparse.ArgumentParser(); p.add_argument('--input',type=Path,default=Path('.')); p.add_argument('--output',type=Path,default=Path('experiment10_results')); a=p.parse_args(); a.output.mkdir(parents=True,exist_ok=True)
axes={'100':np.array([1,0,0]),'110':np.array([1,1,0])/np.sqrt(2),'111':np.ones(3)/np.sqrt(3)}
rows=[]; shells=[]; labels={'dumbbell100':'Dumbbell <100>','dumbbell111':'Dumbbell <111>','crowdion111':'Crowdion <111>'}
for key,label in labels.items():
 d=pd.read_csv(a.input/f'{key}_atomic_displacement.csv'); u=d[['Displacement_X_A','Displacement_Y_A','Displacement_Z_A']].to_numpy(); r=d.Distance_A.to_numpy(); mag=np.linalg.norm(u,axis=1); assert np.allclose(mag,d.Displacement_A); assert d.Atom_ID.is_unique
 for name,n in axes.items():
  q=u@n; t=np.linalg.norm(u-q[:,None]*n,axis=1); d[f'parallel_{name}_A']=q; d[f'transverse_{name}_A']=t
  rows.append(dict(defect=label,axis=name,N=len(u),parallel_RMS=np.sqrt(np.mean(q*q)),transverse_RMS=np.sqrt(np.mean(t*t)),parallel_fraction=np.sum(q*q)/np.sum(mag*mag)))
  for k in range(14):
   m=(r>=k)&(r<k+1)
   if m.any(): shells.append(dict(defect=label,axis=name,radius=k+.5,N=m.sum(),parallel_RMS=np.sqrt(np.mean(q[m]**2)),transverse_RMS=np.sqrt(np.mean(t[m]**2)),parallel_max=np.max(abs(q[m]))))
 d.to_csv(a.output/f'{key}_directional.csv',index=False)
s=pd.DataFrame(rows); b=pd.DataFrame(shells); s.to_csv(a.output/'directional_summary.csv',index=False); b.to_csv(a.output/'directional_shells.csv',index=False)
for metric in ['parallel_RMS','transverse_RMS','parallel_max']:
 for axis in axes:
  fig,ax=plt.subplots(figsize=(8,5));
  for label,g in b[b.axis==axis].groupby('defect',sort=False): ax.plot(g.radius,g[metric],'-o',label=label)
  ax.set(xlabel='Reference distance from defect (Å)',ylabel=metric.replace('_',' ')+' (Å)',title=f'[{axis}] displacement projection'); ax.legend(); ax.grid(alpha=.25); fig.tight_layout(); fig.savefig(a.output/f'{metric}_{axis}.png',dpi=180); plt.close(fig)
fig,ax=plt.subplots(figsize=(8,5)); s.pivot(index='defect',columns='axis',values='parallel_fraction').plot.bar(ax=ax,rot=0); ax.axhline(1/3,ls='--',color='gray',label='Isotropic reference'); ax.set(ylabel='Fraction of squared displacement',ylim=(0,1),title='Directional displacement anisotropy'); ax.legend(); fig.tight_layout(); fig.savefig(a.output/'anisotropy.png',dpi=180); plt.close(fig)
print(s.to_string(index=False))
