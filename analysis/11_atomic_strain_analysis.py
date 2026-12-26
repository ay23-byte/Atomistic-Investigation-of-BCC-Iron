from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ovito.io import import_file, export_file

p=argparse.ArgumentParser()
p.add_argument('--input',type=Path,default=Path('outputs'))
p.add_argument('--output',type=Path,default=Path('outputs/11_atomic_strain_analysis'))
p.add_argument('--size',type=int,default=10)
a=p.parse_args()
a.output.mkdir(parents=True,exist_ok=True)
keys=['dumbbell100','dumbbell111','crowdion111']
cutoffs=[3.0,3.2,3.5,4.2]

def load(path):
    pipe=import_file(str(path)); d=pipe.compute(pipe.source.num_frames-1)
    ids=np.asarray(d.particles['Particle Identifier']).copy()
    xyz=np.asarray(d.particles.positions).copy()
    cell=np.asarray(d.cell).copy()
    if not all(d.cell.pbc) or not np.allclose(cell[:,:3],np.diag(np.diag(cell[:,:3]))):
        raise ValueError('Expected orthogonal fully periodic cell')
    if len(np.unique(ids))!=len(ids): raise ValueError('Duplicate IDs')
    order=np.argsort(ids)
    return ids[order],xyz[order],cell,d

def mic(x,L): return x-L*np.rint(x/L)

def fit(x,y,L,M,cut):
    n=len(x); F=np.empty((n,3,3)); residual=np.empty(n); counts=np.empty(n,int)
    for i in range(n):
        X=mic(x-x[i],L); r=np.linalg.norm(X,axis=1)
        sel=(r>1e-8)&(r<=cut)
        A=X[sel]; B=mic(y[sel]-y[i],M)
        G,_,rank,_=np.linalg.lstsq(A,B,rcond=None)
        if rank!=3: raise ValueError(f'Rank deficient neighborhood at {i}')
        F[i]=G.T; residual[i]=np.sum((B-A@G)**2); counts[i]=len(A)
    E=(F.transpose(0,2,1)@F-np.eye(3))/2
    tr=np.trace(E,axis1=1,axis2=2); dev=E-tr[:,None,None]*np.eye(3)/3
    return F,E,np.linalg.det(F)-1,np.sqrt(np.sum(dev**2,axis=(1,2))/2),residual,counts

summary=[]; frames={}
for key in keys:
    ids,x,c,_=load(a.input/f'08_perfect_{key}_{a.size}.dump')
    rid,y0,b,data=load(a.input/f'08_relaxed_{key}_{a.size}.dump')
    if len(ids)!=2*a.size**3 or len(rid)!=len(ids)+1 or not np.isin(ids,rid).all(): raise ValueError('Unexpected atom counts or unmatched reference IDs')
    y=y0[np.searchsorted(rid,ids)]; L=np.diag(c[:,:3]); M=np.diag(b[:,:3])
    center=c[:,3]+L/2; r=np.linalg.norm(mic(x-center,L),axis=1)
    for cut in cutoffs:
        F,E,V,S,D,N=fit(x,y,L,M,cut)
        summary.append(dict(defect=key,cutoff_A=cut,atoms=len(ids),neighbors_min=N.min(),neighbors_max=N.max(),volume_RMS=np.sqrt(np.mean(V**2)),shear_RMS=np.sqrt(np.mean(S**2)),max_abs_volume=np.max(np.abs(V)),max_shear=S.max(),max_D2min_A2=D.max(),nonpositive_J=np.sum(V<=-1)))
        if cut!=3.2: continue
        df=pd.DataFrame(dict(Atom_ID=ids,Distance_A=r,Reference_X=x[:,0],Reference_Y=x[:,1],Reference_Z=x[:,2],Volume_Strain=V,Shear_Strain=S,D2min_A2=D,Neighbors=N,Trace_E=np.trace(E,axis1=1,axis2=2)))
        for i,j,name in [(0,0,'xx'),(1,1,'yy'),(2,2,'zz'),(0,1,'xy'),(0,2,'xz'),(1,2,'yz')]: df['E_'+name]=E[:,i,j]
        for i in range(3):
            for j in range(3): df[f'F_{i+1}{j+1}']=F[:,i,j]
        df.to_csv(a.output/f'{key}_atomic_strain.csv',index=False); frames[key]=df
        # Export all relaxed atoms; added atom has no reference strain.
        orig=np.asarray(data.particles['Particle Identifier']); lookup=df.set_index('Atom_ID').reindex(orig)
        data.particles_.create_property('Matched',data=np.isin(orig,ids).astype(int))
        for name in ['Volume_Strain','Shear_Strain','D2min_A2','E_xx','E_yy','E_zz','E_xy','E_xz','E_yz']:
            data.particles_.create_property(name,data=lookup[name].to_numpy())
        export_file(data,str(a.output/f'{key}_strain.dump'),'lammps/dump',columns=['Particle Identifier','Particle Type','Position.X','Position.Y','Position.Z','Matched','Volume_Strain','Shear_Strain','D2min_A2','E_xx','E_yy','E_zz','E_xy','E_xz','E_yz'])
    print(key,'completed')
s=pd.DataFrame(summary); s.to_csv(a.output/'strain_summary.csv',index=False)
for col in ['Volume_Strain','Shear_Strain','D2min_A2','E_xx','E_yy','E_zz','E_xy','E_xz','E_yz']:
    fig,ax=plt.subplots()
    for key,df in frames.items(): ax.scatter(df.Distance_A,df[col],s=7,alpha=.4,label=key)
    ax.set(xlabel='Reference distance from box center (Å)',ylabel=col); ax.legend(); fig.tight_layout(); fig.savefig(a.output/f'{col}_radial.png',dpi=220); plt.close(fig)
for col in ['Volume_Strain','Shear_Strain']:
    fig,ax=plt.subplots()
    for key,df in frames.items(): ax.hist(df[col],bins=60,histtype='step',label=key)
    ax.set(xlabel=col,ylabel='Atom count',yscale='log'); ax.legend(); fig.tight_layout(); fig.savefig(a.output/f'{col}_distribution.png',dpi=220); plt.close(fig)
fig,ax=plt.subplots()
for key,g in s.groupby('defect'): ax.plot(g.cutoff_A,g.shear_RMS,'o-',label=key)
ax.set(xlabel='Reference cutoff (Å)',ylabel='Shear strain RMS'); ax.legend(); fig.tight_layout(); fig.savefig(a.output/'cutoff_sensitivity.png',dpi=220); plt.close(fig)
print(s.to_string(index=False))
