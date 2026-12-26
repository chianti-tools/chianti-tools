#!/usr/bin/env python3
"""Validate matched scaling receipts and write a compact CSV/JSON report."""
import argparse,csv,json
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run-dir',type=Path,required=True);a=p.parse_args()
    d=a.run_dir;strong=[(1,1),(2,1),(4,1),(8,1),(4,2),(2,4),(1,8)]
    weak=[(r,1) for r in (1,2,4,8)]
    def load(mode,r,t):
        x=json.loads((d/f'{mode}-{r}x{t}'/'REPORT.json').read_text())
        if x['status']!='PASS_MATCHED_TRANSPORT' or (x['mode'],x['ranks'],x['threads'])!=(mode,r,t) or x['observed_openmp_threads']!=[t]*r:
            raise ValueError('invalid benchmark receipt')
        return x
    base=load('strong',1,1);wb=load('weak',1,1);rows=[]
    invariant=('workload','groups','ions','shield_leaves','locator_side','sparse_bytes','dense_opacity_bytes')
    for mode,configs,b in [('strong',strong,base),('weak',weak,wb)]:
        for r,t in configs:
            x=load(mode,r,t)
            if any(x[k]!=b[k] for k in invariant) or x['native_library']['library_sha256']!=b['native_library']['library_sha256']:
                raise ValueError('configuration changed scientific workload or library')
            if mode=='strong':
                if x['workload_sha256']!=b['workload_sha256'] or x['result_sha256']!=b['result_sha256'] or x['rays']!=b['rays']:
                    raise ValueError('strong workload or bitwise result changed')
            elif x['rays']!=b['rays']*r:raise ValueError('weak workload per rank changed')
            native=x['median_seconds']['native'];factor=b['median_seconds']['native']/native
            row=dict(mode=mode,ranks=r,threads=t,total_rays=x['rays'],groups=x['groups'],shield_leaves=x['shield_leaves'],
                numpy_seconds=x['median_seconds']['numpy'],native_seconds=native,geometry_seconds=x['geometry_seconds'],
                compression_seconds=x['compression_seconds'],warm_speedup_vs_numpy=x['warm_speedup_vs_numpy'],
                cold_speedup_vs_numpy=x['cold_speedup_vs_numpy'],rays_per_second=x['native_rays_per_second'],
                strong_speedup=factor if mode=='strong' else '',efficiency=factor/(r*t) if mode=='strong' else factor,
                sparse_bytes=x['sparse_bytes'],dense_opacity_bytes=x['dense_opacity_bytes'],max_rank_cache_bytes=x['geometry_bytes_max_rank'],
                reference_gather_bytes=x['max_reference_density_gather_bytes'],native_batch_bytes=x['max_native_batch_output_bytes'],
                peak_rss_kib_max_rank=x['peak_rss_kib_max_rank'],peak_rss_kib_sum_ranks=x['peak_rss_kib_sum_ranks'],
                max_tau_relative_error=x['max_errors'][1])
            rows.append(row)
    with (d/'scaling.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (d/'scaling_summary.json').write_text(json.dumps(dict(status='PASS_MATCHED_SCALING',workload=base['workload'],
        strong_workload_sha256=base['workload_sha256'],strong_result_sha256=base['result_sha256'],
        scope='weak efficiency compares equal rays/rank with fixed replicated geometry and one thread; not domain-size weak scaling',rows=rows),indent=2)+'\n')
    print('PASS matched scaling: 7 strong and 4 weak runs')
if __name__=='__main__':main()
