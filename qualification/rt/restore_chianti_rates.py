#!/usr/bin/env python3
"""Inventory or non-destructively restore CHIANTI rate files from a full tree."""
import argparse,json
from pathlib import Path
from chianti_tools import rt

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--chianti-root',required=True,type=Path)
    p.add_argument('--source-root',type=Path,help='full database, same exact VERSION')
    p.add_argument('--apply',action='store_true',help='copy missing files; default dry run')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.apply and not a.source_root: p.error('--apply requires --source-root')
    result={'restoration':rt.restore_chianti_rates(a.source_root,a.chianti_root,dry_run=not a.apply) if a.source_root else None,
            'inventory':rt.inventory_chianti_rates(a.chianti_root)}
    a.out.write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result['inventory']['counts'],indent=2))
    if result['restoration']: print('Missing:',len(result['restoration']['missing']),'Copied:',len(result['restoration']['copied']))
if __name__=='__main__': main()
