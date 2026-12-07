#!/usr/bin/env python3
"""Replot M11.11 aperture fractions and spectral convergence from numerical NPZ.

No simulation reading or new synthesis; profiles are luminosity per km/s,
not peak normalized. The plotted errors concern binning, not hydro convergence.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from chianti_tools.synth.plotting import pretty_line_label, save_publication

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('npz',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--dpi',type=int,default=300);p.add_argument('--formats',nargs='+',choices=['png','pdf','eps'],default=['png','pdf','eps'])
    a=p.parse_args()
    with np.load(a.npz,allow_pickle=False) as f:
        if json.loads(str(f['metadata_json']))['schema']!='chianti-tools-m11-closure-v1':raise ValueError('Expected M11.11 science diagnostics NPZ')
        meta=json.loads(str(f['metadata_json']));labels=[pretty_line_label(i,w) for i,w in zip(f['ions'],f['wavelengths_A'])];keys=f['map_labels'].astype(str)
        source=f['source_luminosities_erg_s']; x=f['map_luminosities_erg_s'];
        # One resolution per aperture. The first central_y entry is finest.
        seen=set();rows=[];names=[]
        for j,key in enumerate(keys):
            k=key.rsplit('_',1)[0]
            if k in seen:continue
            seen.add(k);rows.append(j);names.append(k.replace('_',' '))
        frac=np.divide(x[rows],source,out=np.full_like(x[rows],np.nan),where=source>0)
        fig,ax=plt.subplots(figsize=(11,5.3),layout='constrained')
        t=np.arange(len(rows));width=.78/len(labels)
        for j,label in enumerate(labels):ax.bar(t+(j-(len(labels)-1)/2)*width,frac[:,j],width,label=label)
        ax.set_xticks(t,names,rotation=28,ha='right');ax.set_ylabel('Calculated luminosity / full-source calculated luminosity');ax.set_ylim(0,1.06);ax.legend(ncol=3,fontsize=8);ax.grid(axis='y',alpha=.22);ax.set_title('Multiscale aperture fractions — '+meta['scope'])
        save_publication(fig,str(a.out)+'_apertures',dpi=a.dpi,formats=a.formats);plt.close(fig)
        indices=f['line_indices']; fig,axes=plt.subplots(len(indices),2,squeeze=False,figsize=(11,3.2*len(indices)),layout='constrained')
        for row,i in enumerate(indices):
            key=f'line_{i}';ax,bx=axes[row];entries=[]
            for kind in ('wide','standard','narrow'):
                pre=key+'_'+kind; edges=f[pre+'_velocity_edges_kms']; profile=f[pre+'_profile_erg_s'];ax.stairs(profile/np.diff(edges),edges,label=kind)
            ax.set_xlabel('LOS velocity (km/s)');ax.set_ylabel(r'Luminosity per km/s (erg s$^{-1}$ (km/s)$^{-1}$)');ax.set_title(labels[i]);ax.legend(fontsize=8)
            for name in f.files:
                if not(name.startswith(key+'_channels_') or name.startswith(key+'_standard_')) or not name.endswith('_continuous_moments'):continue
                pre=name[:-len('_continuous_moments')];edges=f[pre+'_velocity_edges_kms']; got=f[pre+'_moments'];ref=f[name];entries.append((np.max(np.diff(edges)),abs(got[1]-ref[1]),abs(got[2]-ref[2])))
            z=np.asarray(sorted(entries));bx.plot(z[:,0],z[:,1],'o-',label='Centroid error');bx.plot(z[:,0],z[:,2],'s-',label='Dispersion error');bx.plot(z[:,0],z[:,0]/2,'--',label='Half-bin bound');bx.set_xlabel('Channel width (km/s)');bx.set_ylabel('Absolute error (km/s)');bx.legend(fontsize=8);bx.grid(alpha=.22)
        fig.suptitle('Finite-window spectral diagnostics — '+meta['scope']);save_publication(fig,str(a.out)+'_spectra',dpi=a.dpi,formats=a.formats);plt.close(fig)
if __name__=='__main__':main()
