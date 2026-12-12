"""Same-population, optically thin low-density CIE cooling comparisons.

Coefficients are per ne*nH, not emitted luminosities. Published elemental
CIE columns are a separate reference with their original ion balance.
"""
from pathlib import Path
import numpy as np
from .state import PlasmaState
from .thermal_losses import free_free_coefficients

PROCESSES = ('cel', 'di', 'ea', 'rr', 'dr', 'ff')


def read_superwind_abundance(path, name='ism'):
    """Read the original 30-element abundance row in atomic-number order."""
    rows = [s.split(':', 1)[1].split() for s in Path(path).read_text().splitlines()
            if s.strip().startswith(name + ':')]
    if len(rows) != 1:
        raise ValueError('expected exactly one abundance row')
    a = np.asarray(rows[0], float)
    if a.shape != (30,) or not np.isfinite(a).all() or np.any(a < 0) or a[0] != 1:
        raise ValueError('invalid H–Zn abundance row')
    return a


def superwind_cie_fractions(layout, temperature_K, root):
    """Interpolate archived bound-electron tables linearly in log10(T).

    Reverse N=0..Z to q=0..Z; normalize printed decimal fractions.
    Do not extrapolate beyond the original tables.
    """
    t = np.asarray(temperature_K, float)
    if t.ndim != 1 or not len(t) or not np.isfinite(t).all() or np.any(t <= 0):
        raise ValueError('invalid temperature grid')
    x = np.log10(t); blocks = []
    for z in layout.atomic_numbers:
        a = np.loadtxt(Path(root)/f'cie_Z{z:02d}.dat', ndmin=2)
        if (a.shape[1] != z+2 or len(a)<2 or not np.isfinite(a).all() or
                np.any(np.diff(a[:,0])<=0) or np.any(a[:,1:]<0) or
                np.any(abs(a[:,1:].sum(1)-1)>1e-6) or x.min()<a[0,0] or x.max()>a[-1,0]):
            raise ValueError(f'invalid or out-of-range CIE table Z={z}')
        f = np.stack([np.interp(x,a[:,0],a[:,1+z-q]) for q in range(z+1)],axis=1)
        blocks.append(f/f.sum(1,keepdims=True))
    return np.concatenate(blocks,axis=1)


def compare_cooling(state, gf, *, baseline=None, recombination=None, gaunt=None,
                    mao_used=None, gaunt_outside=None, abundance_30=None):
    """Return same-state coefficient arrays and explicit coverage masks.

    ``gf`` is a GnatFerlandCooling provider. All modern inputs must be supplied
    together. Published CIE columns are never added to the modern ledger.
    The coefficient contraction remains defined even when ne=0.
    """
    if not isinstance(state, PlasmaState): raise TypeError('expected PlasmaState')
    l=state.layout; t=state.temperature_K
    weight=state.fractions*np.repeat(state.abundance_per_H,np.diff(l.offsets))
    q=np.concatenate([np.arange(z+1) for z in l.atomic_numbers])
    ne=state.hydrogen_density_cm3*(weight@q)
    gf_ion=weight*gf.prepare_table(l).evaluate(t)
    gf_element=np.add.reduceat(gf_ion,l.offsets[:-1],axis=1)
    published=np.stack([a*gf.cie_coefficient(z,t) for z,a in zip(l.atomic_numbers,state.abundance_per_H)],axis=1)
    out=dict(temperature_K=t, electron_density_cm3=ne, fractions=state.fractions,
             gf_ion=gf_ion,gf_element=gf_element,gf_same=gf_element.sum(1),
             gf_published=published.sum(1))
    if abundance_30 is not None:
        a=np.asarray(abundance_30,float)
        if a.shape!=(30,) or not np.isfinite(a).all() or np.any(a<0) or not np.array_equal(a[np.array(l.atomic_numbers)-1],state.abundance_per_H):
            raise ValueError('30-element abundance mismatch')
        extra=sum(a[z-1]*gf.cie_coefficient(z,t) for z in range(1,31) if z not in l.atomic_numbers)
        out.update(gf_published_30=out['gf_published']+extra,gf_same_plus_published_extra=out['gf_same']+extra)
    if baseline is None and recombination is None and gaunt is None: return out
    if baseline is None or recombination is None or gaunt is None: raise ValueError('all modern inputs required')
    if baseline.layout!=l or recombination.layout!=l or not np.array_equal(recombination.temperature_K,t) or baseline.density_cm3 is not None:
        raise ValueError('require matching low-density modern tables')
    coeff=np.concatenate([baseline.evaluate(t),recombination.rr_loss[:,:,None],recombination.dr_loss[:,:,None],free_free_coefficients(l,t,gaunt_factor=gaunt)[:,:,None]],axis=2)
    ion=weight[:,:,None]*coeff; process=ion.sum(1); modern=process.sum(1)
    if not np.isfinite(ion).all() or np.any(ion<0): raise ValueError('invalid modern coefficients')
    out.update(modern_ion=ion,modern_element=np.add.reduceat(ion,l.offsets[:-1],axis=1),modern_process=process,modern_total=modern,
               ratio=modern/out['gf_same'],missing_cel=baseline.missing_cel,partial_cel=getattr(baseline,'partial_cel',np.zeros(l.nstages,bool)),
               missing_moment=recombination.missing_moment,total_override=recombination.total_override)
    for name,mask in [('mao_used',mao_used),('gaunt_outside',gaunt_outside)]:
        if mask is not None:
            mask=np.asarray(mask,bool)
            if mask.shape!=weight.shape: raise ValueError(f'invalid {name} shape')
            out[name]=mask
    return out
