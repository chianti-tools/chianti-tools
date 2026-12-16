"""MPI emission fixture: actual I.2 pilot populations, synthetic CEL data,
actual accepted CHIANTI continuum. Never an actual production line run."""
import argparse, json, tempfile, tarfile
from pathlib import Path
import numpy as np
from mpi4py import MPI
from test_m12_8j import tree,LINE
from chianti_tools.rt.bhw_prepare import digest,require
from chianti_tools.rt.bhw_uniform_population import atomic,write_json,inventory
from chianti_tools.rt.bhw_pie_emission import PIEEmission
from chianti_tools.rt.state import IonLayout
from qualify_m12_8j import read_population,summarise,compare

SHA="2d092ea2bc07dd12a79884139c9980dee3f803aca923d0f32ec7256b36731b93"

def main(comm):
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pilot",type=Path);ap.add_argument("--out-dir",type=Path)
    ap.add_argument("--resume",action="store_true");ap.add_argument("--stop-after",type=int)
    ap.add_argument("--compare",type=Path,nargs=2)
    a=ap.parse_args()
    if a.compare:require(comm.size==1,"serial compare");compare(*a.compare);return
    require(a.pilot and a.out_dir,"pilot and output required")
    if comm.rank==0:
        require(digest(a.pilot)==SHA,"accepted I.2 pilot archive")
        tmp=tempfile.TemporaryDirectory(prefix="j-fixture-",dir=a.out_dir.resolve().parent)
        root=Path(tmp.name);pop=root/"population";pop.mkdir()
        with tarfile.open(a.pilot) as t:
            for k in ["run.json"]+[f"chunk-{i:06d}.{ext}" for i in range(8) for ext in ("npz","json")]:
                (pop/k).write_bytes(t.extractfile("m12_8i2-uniform64-resumed/"+k).read())
        ident=json.loads((pop/"run.json").read_text());rows=[]
        for i in range(8):
            p=pop/f"chunk-{i:06d}.npz";r=json.loads(p.with_suffix(".json").read_text())
            rows.append(dict(chunk=i,sha256=digest(p),receipt_sha256=digest(p.with_suffix(".json")),rows=r["rows"],solved=r["solved"]))
        audit=dict(identity=ident,chunk_receipts=rows)
        r=tree(root)
        a.out_dir.mkdir(exist_ok=a.resume)
        identity=dict(fixture=True,pilot=SHA,limit=8,description="synthetic CEL and physical free-free")
        if a.resume:require(json.loads((a.out_dir/"run.json").read_text())==identity,"fixture identity")
        else:write_json(a.out_dir/"run.json",identity)
        done=inventory(a.out_dir,8);todo=[i for i in range(8) if i not in done][:a.stop_after]
        payload=(str(r),str(pop),audit,identity,done,todo)
    else:payload=None
    r,pop,audit,identity,done,todo=comm.bcast(payload,root=0)
    lay=IonLayout(tuple(audit["identity"]["atomic_numbers"]));ab=np.array(audit["identity"]["abundance_per_H"])
    model=PIEEmission(Path(r),lay,ab,lines=[LINE])
    reports=[]
    for i in sorted(done+todo):
        if i%comm.size!=comm.rank:continue
        z=read_population(Path(pop),i,audit,lay,ab)
        p=a.out_dir/f"chunk-{i:06d}.npz";rec=p.with_suffix(".json")
        if i in todo:
            out,d=model.evaluate(z);s=summarise(out)
            atomic(p,lambda f:np.savez(f,**out))
            write_json(rec,dict(identity=identity,chunk=i,sha256=digest(p),summary=s,diagnostics=d))
        x=json.loads(rec.read_text());require(x["identity"]==identity and x["sha256"]==digest(p),"receipt")
        with np.load(p,allow_pickle=False) as v:require(summarise(v)==x["summary"],"persisted summary")
        reports.append((i,comm.rank))
    allr=comm.gather(reports,root=0)
    if comm.rank==0:
        rows=sorted(x for r in allr for x in r)
        require(rows==[(i,i%comm.size) for i in sorted(done+todo)],"fixture ownership")
        print(f"PASS: {len(rows)} MPI fixture chunks; {len(done)} reused; {comm.size} ranks",flush=True)
    comm.Barrier()
    if comm.rank==0:tmp.cleanup()

if __name__=="__main__":
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)
