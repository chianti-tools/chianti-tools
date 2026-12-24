"""PIE-fed optically thin line and band free-free power, never recompute ionization.

Units: angle-integrated erg cm^-3 s^-1; multiply by eligible volume for power.
Unknown upstream/atomic support stays NaN, never silently replaced by CIE.
"""
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from .. import cie, emissivity, io, solver
from .bhw_prepare import digest, require
from .thermal_losses import FF_CONSTANT
from .continuum_losses import RY_EV

K_EV=8.617333262145e-5
# Wavelength tolerances allow standard CHIANTI air/vacuum conventions, not blends.
# The frozen CHIANTI 11.0.2 SII_6716 transition is at 6718.295 A (1 -> 3).
DEFAULT_LINES=(
    ("OIII_5007","o_3",5007.,5,2.),("OIII_4363","o_3",4363.,5,2.),
    ("NII_6584","n_2",6584.,5,2.),("SII_6716","s_2",6716.,5,2.5),
    ("SII_6731","s_2",6731.,5,2.),
    ("CIV_1548","c_4",1548.2,3,.15),("OVI_1032","o_6",1031.93,3,.15),
    ("OVII_21p60","o_7",21.602,7,.025),("OVIII_18p97","o_8",18.969,10,.025),
)
BANDS=(("optical",1.5,3.1),("UV",3.1,13.6),("Xray_0p1_10keV",100.,10000.))
STATUS={0:"upstream excluded",1:"calculated",2:"outside atomic support",
        3:"singular or invalid level solve",4:"partial free-free spectral support"}

class CollisionalGroup:
    """One truncated ion model; vectorized cells, transition loop only.

    Reuses the accepted scalar collisional rate formula and atomic parsers.
    A bounded batch of matrices is solved by NumPy's compiled LAPACK backend.
    No interpolation of emissivity coefficients, no per-cell Python solve loop
    except diagnostic fallback if batched linear algebra encounters singularity.
    """
    def __init__(self,root,lines):
        name=lines[0][1];levels=lines[0][3]
        self.root=Path(root); self.lines=lines
        self.elj,self.omij,self.aij=emissivity._load_ion_data_for_emissivity(name,nlevels=levels,root=root)
        self.n=min(len(self.elj["level"]),self.aij["aij"].shape[0],levels)
        require(self.n>=2,"level support")
        z,stage,element=cie.ion_to_z_stage(name);self.z=z;self.q=stage-1
        self.g=np.asarray(self.elj["g"],float)[:self.n]
        self.e=np.asarray(self.elj["ej"],float)[:self.n]
        require(np.isfinite(self.g).all() and np.all(self.g>0) and np.isfinite(self.e).all(),"atomic levels")
        t=np.asarray(self.omij["temperature"],float)
        require(t.ndim==1 and len(t)>=2 and np.all(t>0) and np.all(np.diff(t)>0),"collision grid")
        self.bounds=(float(t[0]),float(t[-1]));self.logt=np.log10(t)
        self.A=np.asarray(self.aij["aij"],float)[:self.n,:self.n].T.copy()
        require(np.isfinite(self.A).all() and np.all(self.A>=0) and np.all(np.diag(self.A)==0),"radiative matrix")
        l1=np.asarray(self.omij["level1"]);l2=np.asarray(self.omij["level2"])
        ups=np.asarray(self.omij["strength"],float)
        self.transitions=[]
        for l in range(self.n):
            for u in range(l+1,self.n):
                hit=np.flatnonzero((l1==l+1)&(l2==u+1))
                if not len(hit):hit=np.flatnonzero((l1==u+1)&(l2==l+1))
                if len(hit):
                    row=ups[hit[0]];valid=np.isfinite(row)
                    require(valid.all() and np.all(row>=0),"collision coefficient")
                    self.transitions.append((l,u,row,1.438776877*max(self.e[u]-self.e[l],0.)))
        require(bool(self.transitions),"no collisional transitions")
        self.matches=[]
        for label,ion,wave,n,tol in lines:
            m=emissivity.match_wavelengths_in_aij(wave,self.aij,nlevels=self.n,max_delta=tol)[0]
            l,u=m["lower_level"]-1,m["upper_level"]-1
            require(0<=l<u<self.n and self.A[u,l]>0,"line transition")
            self.matches.append((l,u,solver.HC_ERG_A/m["matched_wavelength"]*self.A[u,l],m))
        d=io.ion_path(self.root,element,stage);stem=io.ion_basename(element,stage)
        coll,fmt=io.find_collision_file(self.root,element,stage)
        self.hashes={str(Path(p).relative_to(self.root)):digest(p) for p in (d/(stem+".elvlc"),d/(stem+".wgfa"),coll)}
        self.provenance=[dict(label=x[0],ion=name,charge=self.q,requested_wavelength_A=x[2],
            matched_wavelength_A=m[3]["matched_wavelength"],lower_level=m[0]+1,upper_level=m[1]+1,
            nlevels=self.n,collision_format=fmt,numerical_temperature_bounds_K=list(self.bounds),
            atomic_sha256=self.hashes,process="electron impact excitation + spontaneous decay; no recombination/pumping")
            for x,m in zip(lines,self.matches)]

    def populations(self,t,ne):
        n=len(t);R=np.broadcast_to(self.A,(n,self.n,self.n)).copy()
        sq=np.sqrt(t);lt=np.log10(t)
        for l,u,row,de in self.transitions:
            ups=np.interp(lt,self.logt,row)
            common=solver.COLL_COEFF*ups/sq*ne
            R[:,l,u]+=common/self.g[l]*np.exp(-de/t)
            R[:,u,l]+=common/self.g[u]
        M=R.transpose(0,2,1).copy();ii=np.arange(self.n)
        M[:,ii,ii]=-R.sum(axis=2);M[:,-1,:]=1.
        rhs=np.zeros((n,self.n,1));rhs[:,-1,0]=1.
        good=np.ones(n,bool)
        try:p=np.linalg.solve(M,rhs)[...,0]
        except np.linalg.LinAlgError:
            p=np.full((n,self.n),np.nan)
            for i in range(n):
                try:p[i]=np.linalg.solve(M[i],rhs[i,:,0])
                except np.linalg.LinAlgError:good[i]=False
        good &= np.isfinite(p).all(1)&(np.min(p,axis=1)>=-1e-12)
        p=np.maximum(p,0);s=p.sum(1);good&=s>0
        np.divide(p,s[:,None],out=p,where=s[:,None]>0)
        # Local normalized residual: net transition flow relative to largest flow.
        inflow=np.einsum("bi,bij->bj",p,R);outflow=p*R.sum(2)
        res=np.max(np.abs(inflow-outflow),axis=1)/np.maximum(np.max(inflow+outflow,axis=1),1e-300)
        good &= np.isfinite(res)&(res<=1e-9)
        return p,good,res

    def evaluate(self,t,ne,ni):
        status=np.full((len(t),len(self.lines)),2,np.uint8)
        power=np.full(status.shape,np.nan)
        ok=(t>=self.bounds[0])&(t<=self.bounds[1])
        # Even a zero ion abundance outside coefficient support is exactly zero.
        zero=ni==0;status[zero]=1;power[zero]=0
        ix=np.flatnonzero(ok&~zero)
        maxparity=0.;maxres=0.
        if len(ix):
            p,g,res=self.populations(t[ix],ne[ix])
            status[ix]=3;status[ix[g]]=1
            for j,(_,u,photon,_) in enumerate(self.matches):power[ix[g],j]=ni[ix[g]]*p[g,u]*photon
            if g.any():
                maxres=float(res[g].max());sample=np.flatnonzero(g)
                # Deterministic controls incl. extreme T/ne and first/last good.
                pick=np.unique([sample[0],sample[-1],sample[np.argmin(t[ix[sample]])],
                    sample[np.argmax(t[ix[sample]])],sample[np.argmin(ne[ix[sample]])],sample[np.argmax(ne[ix[sample]])]])
                # Scalar reference uses existing exact rate construction.
                for k in pick:
                    ref=solver.calc_populations(float(t[ix[k]]),float(ne[ix[k]]),self.elj,self.omij,self.aij,nlevels=self.n,pop_solver="numpy")
                    err=float(np.max(np.abs(p[k]-ref)));maxparity=max(maxparity,err)
                    require(err<=1e-9,"batched/scalar level population mismatch")
                    for _,u,_,_ in self.matches:
                        require(abs(p[k,u]-ref[u])<=1e-7*max(p[k,u],ref[u],1e-14),"batched/scalar line mismatch")
        return power,status,dict(max_scalar_population_abs=maxparity,max_level_residual=maxres)

class HRecombination:
    """Explicit SH95 Case A/B H-alpha/H-beta, no extrapolation or clipping."""
    def __init__(self,root,case):
        from .. import rc
        require(case in ("a","b"),"recombination case")
        path=rc.rc_path(root,"sh95",f"h_ii_aeff_{case}.dat")
        d=rc.read_sh95_file(path,all_info=True)
        T=np.unique(d["temperature"]);N=np.unique(d["density"])
        require(len(T)>=2 and len(N)>=2 and np.all(T>0) and np.all(N>0) and len(d["temperature"])==len(T)*len(N),"SH95 lattice")
        it=np.searchsorted(T,d["temperature"]);jn=np.searchsorted(N,d["density"])
        require(len(np.unique(it*len(N)+jn))==len(T)*len(N),"duplicate SH95 nodes")
        self.T=T;self.N=N;self.interp=[]
        self.provenance=[]
        for label,upper,wave in (("Halpha",3,6562.8),("Hbeta",4,4861.33)):
            col=rc.find_aeff_sh95_column(upper,2,25)-3
            require(0<=col<d["aeff"].shape[1],"SH95 transition column")
            grid=np.empty((len(T),len(N)));grid[it,jn]=d["aeff"][:,col]
            require(np.isfinite(grid).all() and np.all(grid>0),"SH95 energy emissivity")
            self.interp.append(RegularGridInterpolator((T,np.log10(N)),grid,bounds_error=True))
            self.provenance.append(dict(label=label,ion="h_1",parent_ion="h_2",case=case.upper(),
                 wavelength_label_A=wave,atomic_sha256=digest(path),temperature_bounds_K=[float(T[0]),float(T[-1])],
                 density_bounds_cm3=[float(N[0]),float(N[-1])],process="SH95 recombination energy coefficient"))
    def evaluate(self,t,ne,np_):
        status=np.full((len(t),2),2,np.uint8);power=np.full(status.shape,np.nan)
        zero=np_==0;status[zero]=1;power[zero]=0
        ok=(t>=self.T[0])&(t<=self.T[-1])&(ne>=self.N[0])&(ne<=self.N[-1])&~zero
        status[ok]=1
        for j,fn in enumerate(self.interp):power[ok,j]=ne[ok]*np_[ok]*fn(np.column_stack((t[ok],np.log10(ne[ok]))))
        return power,status

class FreeFreeBands:
    """Integrate nonrelativistic Sutherland spectral Gaunt factors over energy bands."""
    def __init__(self,path,bands=BANDS):
        self.path=Path(path);self.sha=digest(self.path);self.bands=tuple(bands)
        data=np.loadtxt(self.path,skiprows=5,max_rows=41*81)
        require(data.shape==(41*81,3) and np.isfinite(data).all() and np.all(data>0),"spectral Gaunt table")
        # CHIANTI gffgu header labels are transposed relative to its data:
        # first (41-node) coordinate is gamma^2, second (81-node) is u.
        # Verify via integration against the accepted gffint table in tests.
        g,u=np.unique(data[:,0]),np.unique(data[:,1])
        require(len(u)==81 and len(g)==41 and np.allclose(np.log10(u),np.linspace(-4,4,81),atol=1e-6) and
                np.allclose(np.log10(g),np.linspace(-4,4,41),atol=1e-6),"Gaunt axes")
        iu=np.searchsorted(u,data[:,1]);ig=np.searchsorted(g,data[:,0])
        require(len(np.unique(iu*41+ig))==41*81,"Gaunt duplicate nodes")
        v=np.empty((81,41));v[iu,ig]=data[:,2]
        self.bounds=(float(u[0]),float(u[-1]),float(g[0]),float(g[-1]))
        self.fn=RegularGridInterpolator((np.log10(u),np.log10(g)),v,bounds_error=True)
        self.nodes,self.weights=np.polynomial.legendre.leggauss(16)
        require(all(0<a<b for _,a,b in self.bands),"energy bands")
    def evaluate(self,t,ne,charge_density):
        """charge_density[:,q] is sum of ionic number densities of charge q.
        Partial bands return known contribution only; status=4 is not a total.
        """
        out=np.zeros((len(t),len(self.bands)));status=np.ones(out.shape,np.uint8)
        ulo,uhi,glo,ghi=self.bounds
        kt=K_EV*t
        for q in range(1,charge_density.shape[1]):
            ni=charge_density[:,q];active=ni>0;gamma=RY_EV*q*q/kt
            valid=(gamma>=glo)&(gamma<=ghi)
            for j,(_,a,b) in enumerate(self.bands):
                low=a/kt;high=b/kt
                status[active&(~valid|(low<ulo)|(high>uhi)),j]=4
                ix=np.flatnonzero(active&valid&(high>ulo)&(low<uhi))
                if not len(ix):continue
                lo=np.maximum(low[ix],ulo);hi=np.minimum(high[ix],uhi)
                integ=np.zeros(len(ix))
                # Split broad dimensionless energy intervals to resolve exp(-u).
                for left,right in zip((ulo,.01,.1,1.,4.,16.,64.,256.),(.01,.1,1.,4.,16.,64.,256.,uhi)):
                    L=np.maximum(lo,left);H=np.minimum(hi,right);w=np.maximum(H-L,0)/2
                    hit=np.flatnonzero(w>0)
                    if not len(hit):continue
                    U=(L[hit]+H[hit])[:,None]/2+w[hit,None]*self.nodes
                    G=np.broadcast_to(np.log10(gamma[ix[hit]])[:,None],U.shape)
                    vals=self.fn(np.stack((np.log10(U),G),axis=-1))
                    integ[hit]+=w[hit]*np.sum(vals*np.exp(-U)*self.weights,axis=1)
                out[ix,j]+=FF_CONSTANT*np.sqrt(t[ix])*ne[ix]*ni[ix]*q*q*integ
        require(np.isfinite(out).all() and np.all(out>=0),"free-free numerical output")
        return out,status

class PIEEmission:
    def __init__(self,root,layout,abund,*,lines=DEFAULT_LINES,rc_root=None,rc_case="a"):
        self.layout=layout;self.ab=np.asarray(abund,float);self.root=Path(root)
        require(len(self.ab)==len(layout.atomic_numbers) and np.isfinite(self.ab).all() and np.all(self.ab>=0),"abundances")
        require((self.root/"VERSION").read_text().strip()=="11.0.2","CHIANTI 11.0.2 required")
        groups={}
        for i,s in enumerate(lines):groups.setdefault((s[1],s[3]),[]).append((i,s))
        self.groups=[([i for i,_ in v],CollisionalGroup(root,[s for _,s in v])) for v in groups.values()]
        self.rc=HRecombination(rc_root,rc_case) if rc_root is not None else None
        self.ff=FreeFreeBands(self.root/"continuum/gffgu.dat")
        self.line_provenance=[None]*len(lines)
        for idx,g in self.groups:
            for j,p in zip(idx,g.provenance):self.line_provenance[j]=p
        if self.rc:self.line_provenance+=self.rc.provenance
        require(len({p["label"] for p in self.line_provenance})==len(self.line_provenance),"duplicate line labels")
    def evaluate(self,a):
        ids=a["ids"];mask=a["solve_flags"]==0;st=a["states"];f=a["fractions"];ne=a["electron_density"]
        require(np.array_equal(ids[mask],a["solved_ids"]) and len(st)==len(ne)==len(f)==mask.sum(),"population alignment")
        t,nh,_=st.T;N=len(ids);L=len(self.line_provenance);B=len(self.ff.bands)
        lp=np.full((N,L),np.nan);ls=np.zeros((N,L),np.uint8)
        fp=np.full((N,B),np.nan);fs=np.zeros((N,B),np.uint8)
        charge=np.zeros((len(t),max(self.layout.atomic_numbers)+1))
        for ai,l,u in zip(self.ab,self.layout.offsets[:-1],self.layout.offsets[1:]):charge[:,:u-l]+=nh[:,None]*ai*f[:,l:u]
        ix=np.flatnonzero(mask);maxparity=maxres=0.
        if len(ix):
            for cols,g in self.groups:
                ii=self.layout.atomic_numbers.index(g.z);ni=nh*self.ab[ii]*f[:,self.layout.stage_index(g.z,g.q)]
                p,s,d=g.evaluate(t,ne,ni);lp[np.ix_(ix,cols)]=p;ls[np.ix_(ix,cols)]=s
                maxparity=max(maxparity,d["max_scalar_population_abs"]);maxres=max(maxres,d["max_level_residual"])
            if self.rc:
                ii=self.layout.atomic_numbers.index(1)
                p,s=self.rc.evaluate(t,ne,nh*self.ab[ii]*f[:,self.layout.stage_index(1,1)])
                lp[ix,-2:]=p;ls[ix,-2:]=s
            fp[ix],fs[ix]=self.ff.evaluate(t,ne,charge)
        for p,s in ((lp,ls),(fp,fs)):
            known=(s==1)|(s==4);require(np.array_equal(np.isfinite(p),known) and np.all(p[known]>=0),"emission status/value integrity")
        return dict(ids=ids,solve_flags=a["solve_flags"],eligible_volume_cm3=a["eligible_volume_cm3"],
                    line_emissivity=lp,line_status=ls,free_free_band_emissivity=fp,free_free_status=fs),dict(max_scalar_population_abs=maxparity,max_level_residual=maxres)
