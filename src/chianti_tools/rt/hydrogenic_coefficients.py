"""Portable, hash-bound private hydrogenic coefficient tables.

All rates retain their source scope. Zero is not a missing coefficient.
No extrapolation, interpolation across scopes, or silent physical fallback.
"""
from dataclasses import dataclass
from functools import lru_cache
from types import MappingProxyType
import hashlib,json,math
from pathlib import Path
import numpy as np

SCHEMA="chianti-tools.hydrogenic-coefficients/1"
VERSION="0.6.8-m12.8k1c7.1"
# exact node status: 1 externally benchmarked, 2 finite model, 3 diagnostic,
# 4 externally benchmarked total (not a line); interpolation status: 5/6.
STATUS={0:"unsupported",1:"external_line_node",2:"finite_model_node",
        3:"diagnostic_node",4:"external_total_node",
        5:"sampled_interpolation_external_line_endpoints",6:"sampled_interpolation_finite_model"}
def digest(b):return hashlib.sha256(b).hexdigest()
def canonical(obj):return (json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode("ascii")
def _check(ok,msg):
    if not ok:raise ValueError(msg)
@dataclass(frozen=True)
class Series:
    temperature: np.ndarray
    coefficient: np.ndarray
    status: np.ndarray
    intervals: np.ndarray
    unit: str
@dataclass(frozen=True)
class Tables:
    series: MappingProxyType
    manifest_sha256: str
    version: str
    def evaluate(self,key,temperature,*,interpolate=False):
        """Return shaped coefficient and status arrays. NaN/status=0 means unsupported."""
        t=np.asarray(temperature,float);v=np.full(t.shape,np.nan);s=np.zeros(t.shape,np.uint8)
        if key not in self.series:return v,s
        a=self.series[key];flat=t.ravel();out=v.ravel();st=s.ravel()
        j=np.searchsorted(a.temperature,flat,side="left")
        safe=np.minimum(j,len(a.temperature)-1)
        exact=np.isfinite(flat)&(j<len(a.temperature))&(a.temperature[safe]==flat)
        out[exact]=a.coefficient[safe[exact]];st[exact]=a.status[safe[exact]]
        if interpolate and len(a.temperature)>1:
            lo=np.clip(j-1,0,len(a.temperature)-2)
            use=np.isfinite(flat)&(flat>0)&~exact&(j>0)&(j<len(a.temperature))&a.intervals[lo]
            i=lo[use];x=flat[use]
            w=np.log(x/a.temperature[i])/np.log(a.temperature[i+1]/a.temperature[i])
            out[use]=np.exp((1-w)*np.log(a.coefficient[i])+w*np.log(a.coefficient[i+1]))
            st[use]=np.where(a.status[i]==1,5,6)
        return v,s

def _readonly(x,dtype):
    # immutable bytes backing: caller cannot re-enable write flag
    a=np.asarray(x,dtype=dtype);return np.frombuffer(a.tobytes(),dtype=a.dtype)
@lru_cache(maxsize=4)
def _decode(manifest_bytes,table_bytes):
    m=json.loads(manifest_bytes);p=json.loads(table_bytes)
    _check(canonical(m)==manifest_bytes and canonical(p)==table_bytes,"noncanonical table encoding")
    _check(m["schema"]==p["schema"]==SCHEMA and m["version"]==p["version"]==VERSION,"schema/version")
    _check(m["data_sha256"]==digest(table_bytes) and m["redistribution_cleared"] is False,"payload identity/rights")
    data={}
    for key,row in p["series"].items():
        t=_readonly(row["T_K"],"<f8");v=_readonly(row["coefficient"],"<f8");s=_readonly(row["status"],"u1")
        mask=_readonly(row["interpolation_intervals"],"?")
        _check(t.ndim==1 and len(t)>0 and len(v)==len(s)==len(t) and len(mask)==len(t)-1,"series shape")
        _check(np.all(np.isfinite(t)) and np.all(t>0) and np.all(np.diff(t)>0) and np.all(np.isfinite(v)) and np.all(v>0),"series domain")
        _check(np.all(np.isin(s,[1,2,3,4])) and np.all(~mask|((s[:-1]==s[1:])&np.isin(s[:-1],[1,2]))),"interval scope")
        _check(row["unit"] in ("erg cm3 s-1","cm3 s-1"),"units")
        data[key]=Series(t,v,s,mask,row["unit"])
    return Tables(MappingProxyType(data),digest(manifest_bytes),m["version"])

def load(directory,expected_manifest_sha256):
    """Verify trusted caller-supplied manifest digest and table digest every load.
    Parsing/arrays are cached by immutable content; never trust a file's own hash.
    """
    root=Path(directory)
    m=(root/"manifest.json").read_bytes()
    _check(digest(m)==expected_manifest_sha256,"untrusted coefficient manifest")
    info=json.loads(m)
    _check(info["data_file"]=="coefficients.json","unexpected table file")
    d=(root/"coefficients.json").read_bytes()
    _check(digest(d)==info["data_sha256"],"changed coefficient payload")
    # Bind implementation to manifest; a new evaluator requires a new manifest.
    _check(digest(Path(__file__).read_bytes())==info["evaluator_sha256"],"evaluator identity")
    return _decode(m,d)
def cache_info():return _decode.cache_info()
def clear_cache():_decode.cache_clear()
