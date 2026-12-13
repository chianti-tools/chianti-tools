"""Furlanetto & Stoever (2010) primary-electron energy deposition.

Original data: MNRAS 404, 1869, doi:10.1111/j.1365-2966.2010.16401.x.
The tables describe an H/He IGM mixture, not arbitrary metal-rich gas.
Original C interpolation is retained as a diagnostic, separately from the
energy-conserving grouped deposition model used for charge balance.
"""
from __future__ import annotations
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import numpy as np
from .sed import EV_ERG
from .state import RadiationField
from .spectral import PhotoCrossSections, _fit, _native
from .auger import PhotoTransitionKernels

# Exact coordinates hard-coded in the original C implementation.
_C_X = np.array([1e-4,2.318e-4,4.677e-4,1e-3,2.318e-3,4.677e-3,
                 1e-2,2.318e-2,4.677e-2,.1,.5,.9,.99,.999])
ION_EV = np.array([13.6,24.6,54.4])
# Deposition channels (Ly-alpha is a subset of excitation, not additive).
CHANNELS = ('HI','HeI','HeII','heat','excitation','Lya')


def _readonly(a):
    a=np.array(a, dtype=float, copy=True); a.setflags(write=False);return a


def _interp_axis(nodes, values):
    i=np.clip(np.searchsorted(nodes,values,side='right')-1,0,len(nodes)-2)
    return i,(values-nodes[i])/(nodes[i+1]-nodes[i])


class FS10Deposition:
    """Read original 14x258 tables from ``atomic/sec``.

    ``raw`` reproduces bilinear C-style interpolation of printed fractions
    and event yields; the physical model uses header-derived H II fractions.
    For coupling, below 10.2 eV assume local thermalization; above the last
    energy node use ``high_energy='unresolved'`` (default) or explicit
    ``'asymptotic'`` continuation of the final energy *fractions*.
    ``ionized_outside='clip'`` (default) uses nearest x node, or ``'raise'``.
    The original IGM mixture assumes neutral H and He fractions are equal.
    Actual target densities enter a documented suppression-only correction.
    No electron transport, metals, or Auger kinetic energies are modeled.
    """
    def __init__(self, root, *, high_energy='unresolved', ionized_outside='clip',
                 reference_helium_per_H=.083):
        if high_energy not in ('unresolved','asymptotic') or ionized_outside not in ('clip','raise'):
            raise ValueError('unknown FS10 boundary policy')
        if not np.isfinite(reference_helium_per_H) or reference_helium_per_H<=0:
            raise ValueError('positive reference helium abundance required')
        root=Path(root); directory=root/'x_int_tables'
        rows=[];headers=[];hashes={};energy=None
        for x in _C_X:
            name=f'log_xi_{np.log10(x):.1f}.dat' if x<.3 else f'xi_{x:.3f}.dat'
            p=directory/name
            lines=p.read_text().splitlines()
            head=np.array(lines[1].split(),float);v=np.loadtxt(p,skiprows=3)
            if head.shape!=(5,) or not np.isfinite(head).all() or np.any((head[:3]<0)|(head[:3]>1)):
                raise ValueError(f'invalid FS10 header: {name}')
            if v.shape!=(258,9) or not np.isfinite(v).all() or np.any(v<0) or np.any(np.diff(v[:,0])<=0):
                raise ValueError(f'invalid FS10 table: {name}')
            if energy is None:energy=v[:,0]
            elif not np.array_equal(energy,v[:,0]):raise ValueError('FS10 energy grids differ')
            if np.any(v[:,1:4]>1.0001) or np.max(abs(v[:,1:4].sum(axis=1)-1))>1e-4:
                raise ValueError(f'FS10 printed budget mismatch: {name}')
            rows.append(v[:,1:]);headers.append(head);hashes['x_int_tables/'+name]=sha256(p.read_bytes()).hexdigest()
        self.energy_eV=_readonly(energy);self.headers=_readonly(headers)
        self.ionized_fraction=_readonly(1-self.headers[:,0]);self.reference_x=_readonly(_C_X)
        if np.any(np.diff(self.ionized_fraction)<=0):raise ValueError('FS10 x grid not increasing')
        self.values=_readonly(rows);self.source_sha256=hashes
        self.high_energy=high_energy;self.ionized_outside=ionized_outside
        self.reference_helium_per_H=float(reference_helium_per_H)
        # At printed nodes quantify the source energy/yield mismatch, not a physics error.
        ion=self.values[:,:,4:7]@ION_EV/self.energy_eV[None,:]
        self.diagnostics=dict(max_printed_fraction_closure=float(np.max(abs(self.values[:,:,:3].sum(axis=2)-1))),
            max_ion_fraction_yield_difference=float(np.max(abs(ion-self.values[:,:,0]))),
            max_yield_budget_excess=float(np.max(ion+self.values[:,:,1]+self.values[:,:,2]-1)),
            max_x_header_reference_difference=float(np.max(abs(self.ionized_fraction-self.reference_x))))

    @property
    def electron_edges_eV(self):
        """Thresholds needed for the grouped physical deposition prescription."""
        return np.array([0.,10.,10.2,*ION_EV,self.energy_eV[-1],np.inf])

    def _all_x(self, energy):
        """Linear interpolation in energy at all table x nodes, (..., nx, 8)."""
        i,w=_interp_axis(self.energy_eV,np.clip(energy,self.energy_eV[0],self.energy_eV[-1]))
        v=self.values.transpose(1,0,2)
        return v[i]*(1-w[...,None,None])+v[i+1]*w[...,None,None]

    def raw(self, energy_eV, ionized_fraction, *, reference=True):
        """Printed columns f_ion, f_heat, f_exc, n_Lya, n_HI, n_HeI,
        n_HeII, Shull heating. ``reference=True`` uses the original C x
        coordinates and endpoint offsets (also for the unused C columns).
        Diagnostic only: values are not normalized or target corrected.
        """
        e,x=np.broadcast_arrays(np.asarray(energy_eV,float),np.asarray(ionized_fraction,float))
        if not np.isfinite(e).all() or np.any(e<0) or not np.isfinite(x).all() or np.any((x<0)|(x>1)):
            raise ValueError('invalid FS10 energy or ionized fraction')
        axis=self.reference_x if reference else self.ionized_fraction
        if reference:
            # Match float arguments, original boundary offsets, and the
            # historical analytic energy locator (one index behind the
            # actual grid above 1008.88 eV). Never use it for physical rates.
            ee=e.astype(np.float32);xx=x.astype(np.float32)
            axis=self.reference_x.astype(np.float32);eg=self.energy_eV.astype(np.float32)
            q=np.minimum(ee,.999*float(eg[-1])).astype(np.float32)
            xx=np.where(xx<axis[0],1.001*float(axis[0]),np.minimum(xx,.999*float(axis[-1]))).astype(np.float32)
            q0=np.maximum(q,eg[0]).astype(float)
            j=np.where(q0<1008.88,np.log(q0/10)/.0198026273,232+np.log(q0/1008.88)/.0953101798).astype(int)
            j=np.clip(j,0,len(eg)-2);wE=(q-eg[j])/(eg[j+1]-eg[j]);vv=self.values.astype(np.float32).transpose(1,0,2)
            v=vv[j]+(vv[j+1]-vv[j])*wE[...,None,None]
        else:
            q=np.clip(e,self.energy_eV[0],self.energy_eV[-1]);xx=np.clip(x,axis[0],axis[-1]);v=self._all_x(q)
        i,w=_interp_axis(axis,xx)
        a=np.take_along_axis(v,i[...,None,None],axis=-2)[...,0,:]
        b=np.take_along_axis(v,(i+1)[...,None,None],axis=-2)[...,0,:]
        out=a+(b-a)*w[...,None]
        return np.where((e<self.energy_eV[0])[...,None],np.array([0,1,0,0,0,0,0,1]),out)

    def node_energy(self, energy_eV, *, interval_energy_eV=None):
        """Conservative deposited energies (eV/electron), (..., nx, 6).

        The interval midpoint may select one-sided limits at a threshold,
        avoiding a spurious contribution across a discontinuous boundary.
        Printed yields are converted to ionization energies. If the source
        budget slightly exceeds unity, proportionally rescale additive
        channels; unallocated energy is retained as unresolved. Ly-alpha is
        capped by excitation, not counted twice. No below-threshold yields.
        """
        e=np.asarray(energy_eV,float)
        mid=e if interval_energy_eV is None else np.broadcast_to(np.asarray(interval_energy_eV,float),e.shape)
        if not np.isfinite(e).all() or np.any(e<0) or not np.isfinite(mid).all() or np.any(mid<0):raise ValueError('invalid electron energy')
        v=self._all_x(e)
        out=np.empty(v.shape[:-1]+(6,))
        # Energy fractions at the final table energy are explicitly held
        # constant for the optional high-energy continuation.
        scale=np.divide(e,np.minimum(e,self.energy_eV[-1]),out=np.ones_like(e),where=e>0)
        out[...,:3]=v[...,4:7]*ION_EV*scale[...,None,None]
        out[...,3]=v[...,1]*e[...,None];out[...,4]=v[...,2]*e[...,None]
        out[...,5]=v[...,3]*10.2*scale[...,None]
        out[...,:3]=np.where((mid[...,None]<ION_EV)[...,None,:],0,out[...,:3])
        soft=mid<10.2;out=np.where(soft[...,None,None],0,out)
        out[...,3]=np.where(soft[...,None],e[...,None],out[...,3])
        if self.high_energy=='unresolved':out=np.where((mid>self.energy_eV[-1])[...,None,None],0,out)
        total=out[...,:5].sum(axis=-1)
        factor=np.minimum(1,np.divide(e[...,None],total,out=np.ones_like(total),where=total>0))
        out*=factor[...,None];out[...,5]=np.minimum(out[...,5],out[...,4])
        return out

    def interpolate_nodes(self, nodes, x):
        """Interpolate a (cell, x-node, channel) power array in physical x."""
        x=np.asarray(x,float)
        if not np.isfinite(x).all() or np.any((x<0)|(x>1)):raise ValueError('invalid H II fraction')
        lo,hi=self.ionized_fraction[[0,-1]]
        if self.ionized_outside=='raise' and np.any((x<lo)|(x>hi)):raise ValueError('H II fraction outside FS10 table')
        xx=np.clip(x,lo,hi);i,w=_interp_axis(self.ionized_fraction,xx);c=np.arange(len(x))
        return nodes[c,i]*(1-w[:,None])+nodes[c,i+1]*w[:,None],xx


@dataclass(frozen=True)
class FS10PreparedRates:
    """Per-ion primary power and x-node channel powers, erg/s/ion."""
    primary_power: np.ndarray  # cell, stage
    channel_power: np.ndarray  # cell, x-node, stage, channel


class FS10PrimaryKernels:
    """Group-endpoint deposition using photon and energy moments.

    Cross sections remain constant at the M12.3 group midpoint. The energy
    deposited per electron is approximated linearly between group endpoints;
    photon and energy moments integrate that linear function exactly. This
    avoids a dense cell/group/stage/electron-energy tensor. Accuracy requires
    photon-grid convergence; it is not exact for arbitrary within-group SEDs.
    Channel powers at the 14 x nodes are prepared once per field/batch, then
    reused by the nonlinear feedback iteration. No Auger kinetic energy.
    """
    def __init__(self,data,branches,deposition,*,library=None,max_output_bytes=256*1024**2):
        if not isinstance(data,PhotoCrossSections) or not isinstance(branches,PhotoTransitionKernels) or not isinstance(deposition,FS10Deposition):raise TypeError('require FS10 model and subshell branches')
        from .coupled import primary_electron_thresholds
        self.base=branches.base;self.deposition=deposition
        if self.base.model!='subshell' or tuple(sorted(data.source_sha256.items()))!=self.base.source_sha256:raise ValueError('FS10 source mismatch')
        self.edges=self.base.grid.edges_eV
        if not np.array_equal(self.edges,self.base.grid.with_thresholds(primary_electron_thresholds(data,branches.layout,deposition.electron_edges_eV)).edges_eV):raise ValueError('insert FS10 electron thresholds before grouping')
        from .state import _integer
        self.max_output_bytes=_integer(max_output_bytes)
        if self.max_output_bytes<=0:raise ValueError('positive output limit required')
        lib=_native(library);mid=np.sqrt(self.edges[:-1])*np.sqrt(self.edges[1:]);shells=[]
        for z in branches.layout.atomic_numbers:
            for q in range(z):
                i=branches.layout.stage_index(z,q)
                for _,l,p in data._partial[z,q]:
                    sig=_fit(lib,mid,p,95,l);idx=np.flatnonzero(sig>0)
                    if len(idx):shells.append((i,float(p[0]),idx,_readonly(sig[idx])))
        self.shells=tuple(shells)

    @classmethod
    def prepare(cls,*args,**kwargs):return cls(*args,**kwargs)

    def rates(self,field):
        if not isinstance(field,RadiationField) or field.energy_intensity_erg_cm2_s is None or not np.array_equal(field.energy_edges_eV,self.edges):raise ValueError('FS10 requires matching photon and energy moments')
        p=field.photon_intensity_cm2_s;nc=len(p);ns=self.base.layout.nstages;nx=len(self.deposition.ionized_fraction)
        if 8*nc*ns*(1+nx*6)>self.max_output_bytes:raise ValueError('FS10 output exceeds limit; process bounded cell batches')
        # Endpoint photon weights integrate a linear function of incident E.
        delta=np.maximum(field.energy_intensity_erg_cm2_s-p*(self.edges[:-1]*EV_ERG),0)
        upper=np.minimum(p,delta/(np.diff(self.edges)*EV_ERG));lower=p-upper
        channels=np.zeros((nc,nx,ns,6));primary=np.zeros((nc,ns))
        for stage,I,idx,sig in self.shells:
            # Limit temporary shell matrices independently of the number of cells.
            for part in range(0,len(idx),512):
                j=idx[part:part+512];s=sig[part:part+512];lo=np.maximum(self.edges[j]-I,0);hi=np.maximum(self.edges[j+1]-I,0)
                mid=(lo+hi)*.5;wl=lower[:,j]*s;wh=upper[:,j]*s
                a=self.deposition.node_energy(lo,interval_energy_eV=mid);b=self.deposition.node_energy(hi,interval_energy_eV=mid)
                channels[:,:,stage,:]+=(wl@a.reshape(len(j),-1)+wh@b.reshape(len(j),-1)).reshape(nc,nx,6)*EV_ERG
                primary[:,stage]+=(wl@lo+wh@hi)*EV_ERG
        if not np.isfinite(channels).all() or np.any(channels<0) or not np.isfinite(primary).all() or np.any(channels[...,:5].sum(axis=-1)>primary[:,None,:]*(1+2e-12)):
            raise ValueError('FS10 grouped energy budget invalid')
        return FS10PreparedRates(_readonly(primary),_readonly(channels))

    def feedback(self,state,rates):
        """Self-consistent H/He target correction and energy ledger."""
        from .coupled import SecondaryFeedback, _densities
        if state.layout!=self.base.layout or not isinstance(rates,FS10PreparedRates):raise ValueError("FS10 state/rate layout mismatch")
        n=_densities(state);x=state.fractions[:,1]
        if rates.primary_power.shape!=n.shape or rates.channel_power.shape!=(len(n),len(self.deposition.ionized_fraction),n.shape[1],6):raise ValueError('FS10 prepared rate shape mismatch')
        nominal,xx=self.deposition.interpolate_nodes(np.einsum('cxsk,cs->cxk',rates.channel_power,n),x)
        total=np.sum(rates.primary_power*n,axis=1);freq=np.zeros_like(n);pows=np.zeros((len(n),3));nh=state.hydrogen_density_cm3;y=self.deposition.reference_helium_per_H
        targets=[(0,nh*(1-xx))]
        if 2 in state.layout.atomic_numbers:
            targets.extend([(state.layout.stage_index(2,0),nh*y*(1-xx)),(state.layout.stage_index(2,1),nh*y*xx)])
        for k,(j,reference) in enumerate(targets):
            # Suppress missing target populations without boosting yields or
            # imposing a density floor. Any suppressed energy stays unresolved.
            den=np.maximum(n[:,j],reference)*ION_EV[k]*EV_ERG
            freq[:,j]=np.divide(nominal[:,k],den,out=np.zeros(len(n)),where=(den>0)&(n[:,j]>0))
            pows[:,k]=n[:,j]*freq[:,j]*ION_EV[k]*EV_ERG
        neutral=np.divide(n[:,0],nh*(1-xx),out=np.zeros(len(n)),where=nh>0);neutral=np.minimum(neutral,1)
        exc=nominal[:,4]*neutral;lya=nominal[:,5]*neutral;heat=nominal[:,3]
        remainder=total-pows.sum(axis=1)-heat-exc
        if not np.isfinite(freq).all() or not np.isfinite(remainder).all() or np.any(remainder<-2e-12*total):raise ValueError('FS10 feedback energy budget invalid')
        arrays=(freq,total[:,None],pows[:,0],pows[:,1],heat,np.maximum(remainder,0),pows[:,2],exc,lya)
        return SecondaryFeedback(*map(_readonly,arrays))
