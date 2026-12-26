"""M12.10.6 adapter; existing strict and extended workflows remain untouched."""
import numpy as np
from extended_coverage import Recovery,bound_model,sample_bound
from extended_integration import ResidualPopulation
from chianti_tools.rt.bhw_atomic_recovery import MixedIron,midpoint_interpolation,cold_forbidden
from chianti_tools.rt import high_temperature_policy as hp
from chianti_tools.rt.bhw_xray_lines import NE_MAX,T_CLASSICAL_MAX

TARGETS=("SiXIV","SXVI","FeXXVI")

def target_samples(root,sxvi):
    return {"SiXIV":sample_bound(bound_model(root,"SiXIV"),np.geomspace(1e4,T_CLASSICAL_MAX,129)),
            "SXVI":sxvi}

class TargetResidual(ResidualPopulation):
    def __init__(self,root,cie,layout,abundance,warm):
        super().__init__(root,cie,layout,abundance)
        self.iron=MixedIron(self.model,warm)
    def update(self,t,nh,f):
        f=f.copy()
        use=(t>hp.SEAM)&(t<=hp.LIMIT)&self.iron.usable
        lo=self.cie.layout.stage_index(26,0)
        if use.any():f[use,lo:lo+27]=self.iron.evaluate(t[use])
        ne=nh*(f@self.cie.weights)
        return f,ne,use

class TargetRecovery(Recovery):
    def __init__(self,model,sxvi,sources,targets):
        super().__init__(model,sxvi)
        self.source_nodes=sources;self.targets=targets
    def evaluate(self,t,nh,ne,f,vol,known):
        p,ok=super().evaluate(t,nh,ne,f,vol,known)
        code=np.where(known,1,np.where(ok,np.where(self.last_source,3,2),0)).astype(np.uint8)
        b=self.model.b
        for inds,op in self.model.groups:
            if op.z not in (7,16) or op.q!=1:continue
            use=(t<op.bounds[0])&np.any(~known[:,inds],axis=1)
            if not use.any():continue
            idx=np.flatnonzero(use)
            ni=nh[use]*b.ab[b.lay.atomic_numbers.index(op.z)]*f[use,b.lay.stage_index(op.z,op.q)]
            w,s=cold_forbidden(op,t[use],ne[use],ni)
            for i,j in enumerate(inds):
                take=s[:,i]&~known[idx,j]
                row=idx[take];p[row,j]=w[take,i]*vol[row];ok[row,j]=True;code[row,j]=5
        for tab,(start,n,z,q,_) in zip(self.model.refresh.tables,self.model.refresh.ions):
            if tab.label not in self.targets:continue
            grid,values=self.targets[tab.label]
            parent=nh*b.ab[b.lay.atomic_numbers.index(z)]*f[:,b.lay.stage_index(z,q)]
            for i in range(n):
                j=15+start+i
                c,_,_=midpoint_interpolation(t,grid,values[:,i])
                use=~known[:,j]&(ne<=NE_MAX)&(t<=T_CLASSICAL_MAX)&np.isfinite(c)
                p[use,j]=ne[use]*parent[use]*c[use]*vol[use];ok[use,j]=True;code[use,j]=4
        if np.any(p[known]) or np.any(p[~ok]) or not np.all(np.isfinite(p)&(p>=0)):
            raise ValueError("overlap or invalid recovered power")
        return p,ok,code

def transition_review(root,recipe):
    """Exact absorption/emission identity and pinned RR inventory, no RR promotion."""
    from chianti_tools.rt.moving_absorption import accepted_transition
    from chianti_tools.io import read_aij_raw
    result={}
    for ion in recipe["xray_ions"]:
        if ion["label"] not in TARGETS:continue
        files={str(x["path"]).rsplit(".",1)[-1]:x for x in ion["files"]}
        rows=read_aij_raw(root/files["wgfa"]["path"])
        rrfile=files["reclvl"]
        # The caller has already authenticated every listed file. Preserve
        # a compact source inventory for follow-up, without guessing schema.
        raw=(root/rrfile["path"]).read_text(errors="replace").splitlines()
        rr_inventory=dict(rrfile,nonempty_rows=sum(bool(x.strip()) for x in raw),
                          source_comments=[x.strip()[:300] for x in raw if x.lstrip().startswith(("%","#"))][:30])
        for c in ion["components"]:
            t,gamma,prov=accepted_transition(root,ion["Z"],ion["charge"],c["lower"],c["upper"])
            a=[r for r in rows if (r.lower,r.upper)==(c["lower"],c["upper"])]
            if len(a)!=1 or a[0].a_value!=c["A_s_1"] or t.wavelength_A!=c["wavelength_A"]:
                raise ValueError("absorption and emission component mismatch")
            result[c["label"]]=dict(wavelength_A=t.wavelength_A,f_lu=t.f_lu,A_s_1=c["A_s_1"],
                damping_s=gamma,lower=t.lower,upper=t.upper,provenance=t.provenance,
                recombination_file=rr_inventory,recombination_line_added=False,
                recombination_reason="level-resolved file present but its parent, support and cascade completeness not qualified by the frozen emission workflow; total RR cannot substitute")
    return result
