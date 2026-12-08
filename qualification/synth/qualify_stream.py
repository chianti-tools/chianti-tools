#!/usr/bin/env python3
"""M11.5 streamed read, disk emissivity replay and projection qualification."""
import argparse,json,tempfile,time
from pathlib import Path
import numpy as np
from chianti_tools import synth

def qualify(factory,reference,work_dir,chunk_size=65536,bins=128):
    lo,hi=np.asarray(reference["domain_left_cm"]),np.asarray(reference["domain_right_cm"])
    he=np.linspace(lo[0],hi[0],bins+1); ve=np.linspace(lo[2],hi[2],bins+1)
    kw=dict(axis="y",horizontal_edges_cm=he,vertical_edges_cm=ve)
    max_rows=0; calls=0
    def evaluator(c):
        nonlocal max_rows,calls
        calls+=1; max_rows=max(max_rows,len(c.cell_volume))
        return c.mass_density # unit specific power, not CIE
    start=time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="m11_5_",dir=work_dir) as tmp:
        path=Path(tmp)/"emissivity.h5"
        meta=synth.write_emission_store(path,factory(chunk_size),evaluator,
            label="mass proxy (1 erg/s/g)",chunk_size=chunk_size,compression="lzf")
        write_s=time.perf_counter()-start
        nbytes=path.stat().st_size
        t=time.perf_counter()
        replay=synth.project_amr(synth.iter_emission_store(path,chunk_size=max(1,chunk_size//2+7)),**kw)
        replay_s=time.perf_counter()-t
        direct=synth.project_amr(factory(chunk_size+13),lambda c:c.mass_density,**kw)
        rel=lambda x,y:abs(x-y)/abs(y)
        err=float(np.abs(replay.luminosity_map-direct.luminosity_map).sum()/direct.total_luminosity)
        verr=float(np.abs(replay.volume_map_cm3-direct.volume_map_cm3).sum()/direct.input_volume_cm3)
        gates=dict(count=meta["cells"]==reference["cells"]==replay.cells==direct.cells,
            mass=rel(meta["mass_g"],reference["mass_g"])<1e-10,
            volume=rel(meta["volume_cm3"],reference["volume_cm3"])<1e-10,
            emitted_power=rel(meta["luminosity_erg_s"],replay.total_luminosity)<1e-9,
            replay_map=err<1e-10,replay_volume=verr<1e-10,
            bounded_evaluation=max_rows<=chunk_size)
        return dict(status="PASS" if all(gates.values()) else "FAIL",
            gates={k:bool(v) for k,v in gates.items()},cells=meta["cells"],evaluator_calls=calls,max_chunk_rows=max_rows,
            store_bytes=nbytes,write_seconds=write_s,replay_seconds=replay_s,
            normalized_map_L1=err,normalized_volume_L1=verr,seconds=time.perf_counter()-start)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("athenapp","athenak","athenapk","blackholeweather"): p.add_argument("--"+k,type=Path)
    p.add_argument("--reference-json",type=Path,required=True)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--work-dir",type=Path,default=Path("."))
    p.add_argument("--out",type=Path,default=Path("stream_qualification.json"))
    a=p.parse_args(); refs=json.loads(a.reference_json.read_text()); results={}
    for k in ("athenapp","athenak","athenapk","blackholeweather"):
        path=getattr(a,k)
        if path is None: continue
        try:
            reference=refs[k]
            if reference["status"]!="PASS": raise ValueError("M11.3 geometry must have passed")
            results[k]=qualify(lambda size:synth.iter_snapshot(path,format=k,chunk_size=size,allow_eager=True),
                reference,a.work_dir,a.chunk_size)
        except Exception as e: results[k]=dict(status="FAIL",error=f"{type(e).__name__}: {e}")
        print(k,results[k]["status"],flush=True)
    if not results: p.error("Supply at least one input")
    a.out.write_text(json.dumps(results,indent=2)+"\n"); print(json.dumps(results,indent=2))
    return int(any(r["status"]!="PASS" for r in results.values()))
if __name__=="__main__": raise SystemExit(main())
