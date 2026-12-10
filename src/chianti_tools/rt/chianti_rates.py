"""CHIANTI rate-file inventory and restoration; no rate evaluation or download."""
import hashlib
from pathlib import Path
import shutil

RATE_SUFFIXES=frozenset(('.diparams','.easplups','.easplom','.rrparams','.drparams',
    '.trparams','.cilvl','.reclvl','.rrlvl','.dilvl','.ealvl','.rrcoeffs',
    '.drcoeffs','.ctilvl','.ctrlvl','.models','.ions'))

def _hash(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def inventory_chianti_rates(root):
    """Count and hash relevant files in a full or previously cleaned tree.

    File presence does not prove atomic validity, completeness, or CIE parity.
    Includes the ionization-potential directory. No interpretation of fit types.
    """
    root=Path(root).resolve(strict=True)
    version=(root/'VERSION').read_text().strip()
    files={}; counts={s[1:]:0 for s in sorted(RATE_SUFFIXES)}
    counts['ip']=0
    for p in sorted(root.rglob('*')):
        if not p.is_file(): continue
        rel=p.relative_to(root)
        key='ip' if rel.parts[0]=='ip' else p.suffix.lower()[1:]
        if key not in counts: continue
        if not p.resolve().is_relative_to(root): raise ValueError(f'file outside database: {p}')
        files[rel.as_posix()]=_hash(p);counts[key]+=1
    return {'version':version,'counts':counts,'files':files,
            'scope':'inventory only; missing records and physical validity not inferred'}

def restore_chianti_rates(source_root,dest_root,*,dry_run=True):
    """Copy only missing rate/ip files from a complete same-version database.

    Defaults to dry run; checks every existing destination before any copy;
    refuses version mismatch or conflicting bytes. Does not replace emissivity
    data, abundance files, or existing rate files. Use an external full tree.
    """
    src=Path(source_root).resolve(strict=True); dst=Path(dest_root).resolve(strict=True)
    if src==dst or src.is_relative_to(dst) or dst.is_relative_to(src): raise ValueError('require distinct nonnested database trees')
    inv=inventory_chianti_rates(src)
    if inv['version']!=(dst/'VERSION').read_text().strip(): raise ValueError('CHIANTI version mismatch')
    if not inv['files']: raise ValueError('source has no rate files')
    missing=[]; same=[]
    for rel,h in inv['files'].items():
        p=dst/rel
        if not p.resolve().is_relative_to(dst) or p.is_symlink(): raise ValueError(f'unsafe destination {p}')
        if p.exists():
            if not p.is_file() or _hash(p)!=h: raise ValueError(f'conflicting existing file: {p}')
            same.append(rel)
        else: missing.append(rel)
    if not dry_run:
        for rel in missing:
            p=dst/rel;p.parent.mkdir(parents=True,exist_ok=True)
            # Exclusive creation; never overwrite a concurrently created file.
            with (src/rel).open('rb') as inp,p.open('xb') as out: shutil.copyfileobj(inp,out)
            if _hash(p)!=inv['files'][rel]: raise IOError(f'copied file digest mismatch: {p}')
    return {'version':inv['version'],'dry_run':bool(dry_run),'missing':missing,
            'already_identical':same,'copied':[] if dry_run else missing,'source_counts':inv['counts']}
