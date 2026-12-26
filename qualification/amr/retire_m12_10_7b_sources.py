#!/usr/bin/env python3
"""Overlay migration: remove only the five unmodified retired 7a sources.
Full source archive already excludes them. Validate every file first.
"""
from pathlib import Path
import hashlib
ROOT=Path(__file__).resolve().parents[2]
CPP=ROOT/'src/chianti_tools/cpp'
EXPECTED={'ct_rt_amr_transport.cpp': '7cde1ae29749a69b6dba469bd2f3a04f020898a0c07a4ecf929db4c428d52a18', 'ct_rt_amr_pie.cpp': 'cf71db2d78e78ba49051dfa7a6b29863c130c0989671d5175eac056a3508a5f2', 'ct_rt_rates.cpp': 'e1392b0868a897368179f3a0e75c6383adaf59e43184895ebcc8a6b2751099f2', 'ct_rt_absorption.cpp': 'ab7d91b0feb78b8e435c2e78e50b49c2942436ca384c7715384999dd7659f8f4', 'ct_rt_emergent.cpp': '47ef5d8f613e595c0668bde21b8f96bff8116a41dbf10897edc8f7840c80d8ac'}
def main():
    if not (CPP/'ct_rt_transfer.cpp').is_file() or not (CPP/'ct_rt_amr.hpp').is_file():
        raise SystemExit("Apply the M12.10.7b overlay first.")
    retire=[]
    for name,digest in EXPECTED.items():
        p=CPP/name
        if p.is_symlink():
            raise SystemExit(f"Refusing symlink: {p}; inspect and preserve your modifications.")
        if p.exists():
            if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:
                raise SystemExit(f"Refusing modified source: {p}; back up and merge your changes manually.")
            retire.append(p)
    for p in retire:
        p.unlink()
        print("Retired:",p.name)
    print(f"PASS M12.10.7b migration: {len(retire)} obsolete source(s) removed.")
if __name__=='__main__':main()
