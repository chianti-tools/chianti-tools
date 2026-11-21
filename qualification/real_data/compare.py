"""Compare real-data captures; partial runs cannot qualify full science."""
import argparse,json
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser()
p.add_argument("baseline",type=Path);p.add_argument("candidate",type=Path)
p.add_argument("--partial",action="store_true")
a=p.parse_args()
x,y=[json.loads(f.read_text()) for f in (a.baseline,a.candidate)]
for key in ("nsample","rc_manifest","chianti_manifest","partial"):
    assert x[key]==y[key],key
for d in (x,y):
    assert all(d["backend_status"][b]["usable"] for b in ("cpp","f90"))
    if not a.partial: assert not d["partial"] and not d["errors"],d["errors"]
assert x["errors"].keys()==y["errors"].keys(),(x["errors"],y["errors"])
count=0; exact=True
def check(u,v,path):
    global count,exact
    if isinstance(u,dict):
        assert isinstance(v,dict) and u.keys()==v.keys(),path
        for k in u: check(u[k],v[k],path+"/"+k)
    elif isinstance(u,list):
        assert isinstance(v,list) and len(u)==len(v),path
        for i,(m,n) in enumerate(zip(u,v)):check(m,n,path+"/"+str(i))
    elif isinstance(u,(float,int)):
        count+=1;exact &= u==v
        np.testing.assert_allclose(u,v,rtol=1e-10,atol=1e-13 if path.startswith(("/pop/","/pie_fractions")) else 0,err_msg=path)
    else: assert u==v,path
check(x["science"],y["science"],"")
print(json.dumps({"status":"PARTIAL PARITY ONLY" if a.partial else "CAPTURE PARITY PASS","numeric_leaves":count,"exact":exact,"errors":y["errors"]},indent=2))
