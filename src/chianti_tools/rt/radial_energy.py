"""M12.6e: direct radiation energy ledger and optional FS10 deposition.

Constant cross sections within each aligned group; photon number and first
energy moment transported independently. No diffuse retransport or thermal solve.
"""
from dataclasses import dataclass
from pathlib import Path
import operator
import numpy as np
from .energy import EnergyGrid, GroupedSED
from .state import PlasmaState, RadiationField
from .radial_opacity import PreparedIonicOpacity
from .radial_photoionization import evaluate_primary_photoionization, PrimaryPhotoionizationResult
from .radial_transport import SphericalShellGrid, transport_photons
from .spectral import PhotoCrossSections
from .sed import EV_ERG
from .auger import AugerProbabilities
from .fluorescence import FluorescenceYields
from .relaxation import IonizationPotentials, RelaxationEnergyKernels
from .auger_energy import AugerEnergyKernels
from .fs10 import FS10Deposition, FS10PrimaryKernels
from .auger_deposition import FS10AugerKernels
from .coupled import primary_electron_thresholds

_TABLE2="80a7898f8e66c96434b21743ef9add26cc50c61d58e2b47d559ed3adfd8ed913"
_TABLE3="5cede26e567ea6434fb4a13a023c169654d31b3132394b7ede20c55a8410c3c2"
_IP="c39f95522a0ac86965c2a283d64db142945aa310f3da10e35842dadee136445e"
# Frozen FS10 file identities from M12.4, not user-controlled policies.
_FS10={
    'x_int_tables/log_xi_-1.0.dat':'771458627c9f9a99773c3454d9ad370996e1b86030f71e82c011403a6572a974',
    'x_int_tables/log_xi_-1.3.dat':'06ce3e987c2004a4c7bfa20a1e5df9df56dc27161ad0931425e33637bd437053',
    'x_int_tables/log_xi_-1.6.dat':'5cc1d661d4eb9ada6a8650021923af6577a767fb0da65c441ea087cd7a9159db',
    'x_int_tables/log_xi_-2.0.dat':'33d74ea86afe901330bfa21883582ddbb7a8c362627318abeac5d678af4d1593',
    'x_int_tables/log_xi_-2.3.dat':'d4a4265aeefdaf1f42f13a58337ed43ae50729eede825278b8e7a03a557889e4',
    'x_int_tables/log_xi_-2.6.dat':'427cbbc4bc4dcc1f0222009b2224c177194f3bd0d57b3a24b38ef30b9f132fd5',
    'x_int_tables/log_xi_-3.0.dat':'b12d4674b38f1f49418d469e627473810a9e832b636c683693bdd02347b85591',
    'x_int_tables/log_xi_-3.3.dat':'4bc981ead5ffc308d9b16764529c093f6cf90f450b258e548012368541d6ad2a',
    'x_int_tables/log_xi_-3.6.dat':'56388fb1d427d72e5a4c0c43b3ca4c117915f9d1b493499145b865e9da71df4b',
    'x_int_tables/log_xi_-4.0.dat':'1f27ca3a704d467e2b6330001b4b01601accef54f44c1e939d101ace5156e5ad',
    'x_int_tables/xi_0.500.dat':'cc636504fc11fc36eee4613aaa7c6da4f29ff3243a5b85d1d4cd129d88482175',
    'x_int_tables/xi_0.900.dat':'0573894809fb51c4588980d7b0882bdefc6ee654026d62a022a9c94e1f96b543',
    'x_int_tables/xi_0.990.dat':'f4469f4441814efb1392874c7ace827102e8ba3fee5633fd2fcfc0add5d3bed4',
    'x_int_tables/xi_0.999.dat':'315a6bb16c7f579f3e5dd56dc5771813e484e8772cf2c4b5e782534e6fa897e5',
}

@dataclass(frozen=True)
class RadialEnergyResult:
    """CGS luminosities/powers (erg/s), unless suffix says otherwise.

    Per-species absorbed, primary and binding arrays are shell by stage.
    Direct face energy, group absorption and group closures are shell/group.
    Electron kinetic inputs (primary/Auger) are NOT additive with their
    heat/secondary/excitation/unresolved partitions. Ly-alpha is a subset
    of excitation. Signed relaxation remainder is not heat.
    """
    primary: PrimaryPhotoionizationResult
    face_energy_erg_s: np.ndarray
    absorbed_group_erg_s: np.ndarray
    absorbed_species_erg_s: np.ndarray
    primary_kinetic_species_erg_s: np.ndarray
    binding_species_erg_s: np.ndarray
    ionic_potential_erg_s: np.ndarray
    fluorescence_erg_s: np.ndarray
    auger_kinetic_erg_s: np.ndarray
    signed_relaxation_remainder_erg_s: np.ndarray
    heat_erg_s: np.ndarray
    secondary_ionization_erg_s: np.ndarray  # shell x HI, HeI, HeII
    excitation_erg_s: np.ndarray
    lya_erg_s: np.ndarray
    unresolved_electron_erg_s: np.ndarray
    missing_auger_events_s: np.ndarray
    missing_fluorescence_events_s: np.ndarray
    rejected_auger_events_s: np.ndarray
    shell_group_species_energy_closure: np.ndarray
    shell_energy_relative_closure: np.ndarray
    global_energy_relative_closure: np.ndarray
    provenance: tuple
    mode: str

    @property
    def relaxation_evaluated(self):
        """False means zero placeholders for unknown relaxation channels."""
        return self.mode=="detailed"

    @property
    def electron_deposition_evaluated(self):
        return self.mode!="primary"

    @property
    def escaped_energy_erg_s(self):
        return self.face_energy_erg_s[-1]


class PreparedRadialEnergy:
    """Persistent atomic preparation. Modes: primary, fs10, detailed.

    primary: any accepted opacity model; all binding and kinetic energy
    explicitly unresolved beyond the primary/binding split.
    fs10: subshell only, FS10 primary deposition; binding unresolved.
    detailed: subshell, accepted CHIANTI IP and KM93+FS10, explicit
    single/partial missing-data policies and energy_balance/partial Auger.
    FS10 threshold insertion occurs before source binning. Use .grid.
    """
    def __init__(self, atomic_root, layout, grid, *, mode="primary",
                 model="subshell", chianti_root=None, library=None):
        if mode not in ("primary","fs10","detailed"):
            raise ValueError("invalid energy mode")
        if mode!="primary" and model!="subshell":
            raise ValueError("FS10 and detailed energy require subshell opacity")
        if mode=="detailed" and chianti_root is None:
            raise ValueError("detailed energy requires qualified CHIANTI ionization potentials")
        if not isinstance(grid,EnergyGrid):
            raise TypeError("expected EnergyGrid")
        root=Path(atomic_root)
        dep=None;data=PhotoCrossSections(root)
        provenance=dict(data.source_sha256)
        if mode!="primary":
            dep=FS10Deposition(root/"sec")
            if dep.source_sha256!=_FS10:raise ValueError("unqualified FS10 atomic identity")
            grid=grid.with_thresholds(primary_electron_thresholds(data,layout,dep.electron_edges_eV))
            provenance.update({"fs10/"+k:v for k,v in dep.source_sha256.items()})
        opacity=PreparedIonicOpacity(root,layout,grid,model=model,align_thresholds=True,library=library)
        if tuple(sorted(data.source_sha256.items()))!=opacity.source_sha256:
            raise ValueError("opacity and energy atomic identities differ")
        self.opacity=opacity;self.mode=mode;self.library=library
        self.bands=None
        if mode!="primary":
            ap=AugerProbabilities(root/"auger/table2")
            if ap.sha256!=_TABLE2:raise ValueError("unqualified Auger atomic identity")
            provenance["table2"]=ap.sha256
            if mode=="fs10":
                branches=ap.kernels(data,layout,opacity.grid,missing="single",library=library)
                self.bands=FS10PrimaryKernels.prepare(data,branches,dep,library=library)
            else:
                fl=FluorescenceYields(root/"auger/table3");ip=IonizationPotentials(chianti_root)
                if fl.sha256!=_TABLE3 or ip.sha256!=_IP:
                    raise ValueError("unqualified fluorescence or ionization potential identity")
                self.bands=_prepare_detailed(data,ap,fl,ip,opacity,dep,library)
                provenance.update({"table3":fl.sha256,"chianti.ip":ip.sha256})
            if not np.array_equal(self.bands.base.sigma_cm2,opacity.sigma_cm2):
                raise ValueError("deposition and transport cross sections differ")
        self.provenance=tuple(sorted(provenance.items()))

    @property
    def grid(self):return self.opacity.grid

    def evaluate(self,shells,state,source,*,backend="native",threads=1,batch_cells=8):
        return _evaluate(self,shells,state,source,backend,threads,batch_cells)


def _prepare_detailed(data,ap,fl,ip,opacity,dep,library):
    rel=RelaxationEnergyKernels.prepare(data,ap,fl,ip,opacity.layout,opacity.grid,
                  missing_auger="single",missing_fluorescence="partial",library=library)
    kin=AugerEnergyKernels.prepare(data,ap,rel,prescription="energy_balance",
                                  invalid="partial",library=library)
    return FS10AugerKernels.prepare(data,kin,dep,library=library)


def _evaluate(prepared,shells,state,source,backend,threads,batch_cells):
    if not isinstance(shells,SphericalShellGrid) or not isinstance(state,PlasmaState) or not isinstance(source,GroupedSED):
        raise TypeError("expected spherical grid, prescribed state and grouped source")
    if isinstance(batch_cells,(bool,np.bool_)):raise ValueError("invalid batch size")
    try:batch=operator.index(batch_cells)
    except TypeError as e:raise ValueError("invalid batch size") from e
    if not 1<=batch<=256:raise ValueError("batch_cells must be in 1..256")
    s=PlasmaState(state.layout,state.temperature_K,state.hydrogen_density_cm3,state.abundance_per_H,state.fractions,state.temperature_origin)
    source=GroupedSED(EnergyGrid(source.grid.edges_eV),source.luminosity_erg_s,source.photon_rate_s)
    op=prepared.opacity
    r=evaluate_primary_photoionization(op,shells,s,source,backend=backend,threads=threads)
    grid=r.radial.photons.grid
    e=transport_photons(grid,r.radial.opacity_cm1,source.luminosity_erg_s)
    l=e.face_photon_rate_s;abs_e=e.absorbed_photon_rate_s
    ns,ni=r.ionic_density_cm3.shape;sig=op.sigma_cm2
    # Accepted lower-edge primary excess, then use the actual source first
    # energy moment (constant group cross sections preserve spectral shape).
    low=op.grid.edges_eV[:-1]*EV_ERG
    avg=np.divide(source.luminosity_erg_s,source.photon_rate_s,out=low.copy(),where=source.photon_rate_s>0)
    excess=np.divide(op._kernels.primary_excess_lower_erg_cm2,sig,out=np.zeros_like(sig),where=sig>0)
    frac=np.divide(excess+np.maximum(avg-low,0),avg,out=np.zeros_like(sig),where=sig>0)
    if np.any(frac>1+1e-12) or not np.isfinite(frac).all():raise ValueError("invalid primary energy fraction")
    frac=np.minimum(frac,1.)
    a=np.empty((ns,ni));p=np.empty_like(a);b=np.empty_like(a)
    local=np.empty_like(abs_e);inc=source.luminosity_erg_s
    cumulative=np.zeros_like(inc)
    for i in range(ns):
        k=r.radial.opacity_cm1[i]
        w=np.divide(r.ionic_density_cm3[i,:,None]*sig,k,out=np.zeros_like(sig),where=k>0)
        part=w*abs_e[i];total=part.sum(axis=0)
        delta=total-abs_e[i]
        if np.any(np.abs(delta)>1e-12*abs_e[i]+ni*np.nextafter(0.,1.)):
            raise ValueError("species energy partition fails closure")
        local[i]=np.divide(delta,inc,out=np.zeros_like(inc),where=inc>0)
        cumulative+=np.divide(total,inc,out=np.zeros_like(inc),where=inc>0)
        a[i]=part.sum(axis=1);p[i]=(part*frac).sum(axis=1);b[i]=(part*(1-frac)).sum(axis=1)
    global_err=cumulative+np.divide(l[-1],inc,out=np.zeros_like(inc),where=inc>0)-(inc>0)
    total_primary=p.sum(axis=1);total_binding=b.sum(axis=1)
    ion,fl,auger,heat,exc,lya,ma,mf,rejected=(np.zeros(ns) for _ in range(9))
    sec=np.zeros((ns,3));unresolved=total_primary.copy()
    if prepared.bands is not None:
        # Independent direct energy moment volume-average; never recover
        # energy flux by multiplying a face photon count by a midpoint.
        tau=e.optical_depth
        phi=np.divide(-np.expm1(-tau),tau,out=np.ones_like(tau),where=tau>0)
        ef=(l[:-1]*phi)*(grid.widths_cm/grid.volumes_cm3)[:,None]
        pf=r.mean_photon_flux_cm2_s
        # Extremely subnormal fluxes cannot retain a physical mean to
        # relative accuracy. Omit those moment pairs only from deposition;
        # their direct absorbed/primary energy remains in unresolved budget.
        tiny=np.finfo(float).tiny
        valid=(pf>=tiny)&(ef>=tiny)
        pf=np.where(valid,pf,0.);ef=np.where(valid,ef,0.)
        for j in range(0,ns,batch):
            sl=slice(j,min(j+batch,ns));v=grid.volumes_cm3[sl]
            ss=PlasmaState(s.layout,s.temperature_K[sl],s.hydrogen_density_cm3[sl],s.abundance_per_H,s.fractions[sl],s.temperature_origin)
            field=RadiationField(op.grid.edges_eV,pf[sl],ef[sl])
            rates=prepared.bands.rates(field)
            if prepared.mode=="detailed":
                led=prepared.bands.ledger(ss,field,rates,threads=threads,library=prepared.library)
                rr=led.energy.relaxation
                ion[sl]=rr.ionic_potential_power*v;fl[sl]=rr.known_fluorescence_power*v
                auger[sl]=led.energy.auger_power*v
                ma[sl]=rr.missing_auger_events*v;mf[sl]=rr.missing_fluorescence_events*v
                rejected[sl]=led.energy.rejected_events*v
                parts=(led.primary,led.auger)
            else:parts=(prepared.bands.feedback(ss,rates),)
            for f in parts:
                heat[sl]+=f.heat_power*v
                sec[sl]+=np.column_stack((f.hydrogen_ionization_power,f.helium_ionization_power,f.helium_ii_ionization_power))*v[:,None]
                exc[sl]+=f.excitation_power*v;lya[sl]+=f.lya_power*v
            rem=total_primary[sl]+auger[sl]-heat[sl]-sec[sl].sum(axis=1)-exc[sl]
            if np.any(rem < -1e-10*(total_primary[sl]+auger[sl])):
                raise ValueError("electron channels exceed kinetic budget")
            unresolved[sl]=np.maximum(rem,0)
    remainder=total_binding-ion-fl-auger
    total=a.sum(axis=1)
    err=total-(ion+fl+remainder+heat+sec.sum(axis=1)+exc+unresolved)
    shell=np.divide(err,total,out=np.zeros_like(err),where=total>0)
    if max(np.max(abs(local)),np.max(abs(global_err)),np.max(abs(shell)))>1e-10:
        raise ValueError("radial energy closure failure")
    if np.any(lya>exc*(1+1e-10)):raise ValueError("Ly-alpha exceeds excitation")
    arrays=(l,abs_e,a,p,b,ion,fl,auger,remainder,heat,sec,exc,lya,unresolved,ma,mf,rejected,local,shell,global_err)
    for x in arrays:
        if not np.isfinite(x).all():raise ValueError("nonrepresentable energy ledger")
        x.setflags(write=False)
    return RadialEnergyResult(r,*arrays,prepared.provenance,prepared.mode)
