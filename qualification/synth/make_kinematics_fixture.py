"""Deterministic synthetic M11.10 fixture. Not BlackHoleWeather or CHIANTI."""
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
import sys
out=Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True); nside=32; n=nside**3; width=20e3*PC/nside
rng=np.random.default_rng(1110)
xyz=(np.indices((nside,)*3).reshape(3,-1).T+.5-nside/2)*width
r=np.linalg.norm(xyz,axis=1)/(1000*PC)
# Artificial multiphase cells: varied temperatures, density and velocities.
logt=np.clip(6.8+1.4*rng.normal(size=n)-1.4*np.exp(-r/2),1,10)
t=10**logt; rho=10**(-25.5-.55*(logt-6)-.12*r+.4*rng.normal(size=n)); vol=np.full(n,width**3)
vel=rng.normal(size=(n,3))*(50+17*r[:,None])+np.column_stack([55*np.tanh(xyz[:,0]/(3e3*PC)),80*np.sin(xyz[:,2]/(3e3*PC)),100*np.tanh(xyz[:,2]/(3e3*PC))]);
c=synth.HydroCells(tuple(xyz.T),(np.full(n,width),)*3,tuple(vel.T*1e5),rho,rho*t*1.35e8,t,vol,0.,'synthetic diagnostic fixture; not BHW',.61)
def evaluate(ch):
    l=np.log10(ch.temperature); status=np.where(l<4,2,np.where(l>9,3,1)).astype('u1'); mt=np.where(status==1,ch.temperature,np.nan); rs=[]
    for ion,wave,peak,amp in [('o_3',5008.239,4.8,1.),('o_3',4960.29,4.8,.346),('n_2',6585.27,4.5,.5),('o_6',1031.912,5.5,2.),('o_7',21.6015,6.3,3.)]:
        eps=np.where(status==1,amp*1e-26*(ch.mass_density/1e-25)**2*np.exp(-.5*((l-peak)/.3)**2),np.nan)
        rs.append(synth.SelectedEmission(ch,eps,status,mt,dict(ion=ion,matched_wavelength_A=wave,requested_wavelength_A=wave,nlevels_used=5,bounds='mask',kind='artificial weights; not CIE or real line emissivity')))
    return tuple(rs)
p=out/'synthetic.h5'; synth.write_multiline_store(p,c,evaluate,chunk_size=4096)
edges=np.linspace(-10,10,129)*1000*PC
m=synth.project_multiline(synth.iter_multiline_store(p,chunk_size=4096),axis='y',horizontal_edges_cm=edges,vertical_edges_cm=edges)
synth.write_multiline_maps_npz(out/'synthetic_maps.npz',m)
