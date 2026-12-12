"""M12.5k.3: persistent cache for the accepted warm cooling table.

The cache is a single NPZ with canonical little-endian, C-order arrays and
canonical UTF-8 JSON metadata stored as uint8. The accepted M12.5k.2 array
hashes are pinned independently of the cache, not trusted from its contents.
No pickle, cache regeneration, or direct atomic evaluation occurs on load.
"""
import hashlib
import io
import json
import os
from pathlib import Path
import tarfile
import tempfile
import zipfile
import numpy as np
from .cooling_table import ModernCoolingNodes, POLICY
from ._cooling_cache_reference import REFERENCE as _REFERENCE

_KEYS = ('temperature_K', 'coefficients', 'missing_cel', 'partial_cel',
         'missing_moment', 'total_override', 'mao_used', 'gaunt_outside')


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _file_digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def _metadata():
    return dict(_REFERENCE, policy=dict(POLICY))


def _json_bytes():
    return json.dumps(_metadata(), sort_keys=True, separators=(',', ':'),
                      ensure_ascii=True, allow_nan=False).encode('ascii')


def _check_kernels():
    root = Path(__file__).resolve().parents[1]
    for name, expected in _REFERENCE['kernel_sha256'].items():
        if _file_digest(root/name) != expected:
            raise ValueError('incompatible cooling kernel: '+name)


def verify_modern_cooling_atomic_sources(chianti_root):
    """Rehash all accepted source files (including VERSION); fail closed.

    The inventory identifies the actual files read by the accepted provider.
    It is not a whole-database audit of unrelated or newly added files.
    """
    root = Path(chianti_root).resolve()
    for name, expected in _REFERENCE['source_sha256'].items():
        try:
            actual = _file_digest(root/name)
        except OSError as exc:
            raise ValueError('missing/unreadable atomic source: '+name) from exc
        if actual != expected:
            raise ValueError('stale atomic source: '+name)
    if (root/'VERSION').read_text().strip() != _REFERENCE['chianti_version']:
        raise ValueError('incompatible CHIANTI version')
    return len(_REFERENCE['source_sha256'])


def _arrays(nodes):
    if not isinstance(nodes, ModernCoolingNodes):
        raise TypeError('require ModernCoolingNodes')
    if (nodes.source_sha256 != _REFERENCE['source_sha256'] or
        list(nodes.layout.atomic_numbers) != _REFERENCE['atomic_numbers'] or
        list(nodes.processes) != _REFERENCE['processes']):
        raise ValueError('unqualified provenance or ordering')
    result = {}
    for name in _KEYS:
        spec = _REFERENCE['arrays'][name]
        a = np.ascontiguousarray(getattr(nodes, name), dtype=spec['dtype'])
        if list(a.shape) != spec['shape'] or _digest(a.tobytes()) != spec['sha256']:
            raise ValueError('unqualified coefficient or mask payload: '+name)
        result[name] = a
    return result


def _construct(arrays):
    nodes = ModernCoolingNodes(*(arrays[k] for k in _KEYS), _REFERENCE['source_sha256'])
    _arrays(nodes)
    return nodes


def import_modern_cooling_evidence(archive):
    """Import only the pinned accepted M12.5k.2 archive, without recomputation.

    Archive identity and selected export identity are checked before loading.
    This is an offline evidence import, not live atomic-source verification.
    """
    _check_kernels()
    # Hash and parse the same bytes; archive is a small immutable input.
    raw = Path(archive).read_bytes()
    if _digest(raw) != _REFERENCE['evidence_archive_sha256']:
        raise ValueError('wrong accepted M12.5k.2 archive identity')
    with tarfile.open(fileobj=io.BytesIO(raw), mode='r:gz') as tf:
        prefix = 'm12_5k2-convergence/'
        report = json.load(tf.extractfile(prefix+'m12_5k2.json'))
        selected = report['selected']
        if (report['pass'] is not True or len(report['gates']) != 12 or
            not all(v is True for v in report['gates'].values()) or
            report['context']['source_sha256'] != _REFERENCE['source_sha256'] or
            any(selected[k] != _REFERENCE[k] for k in ('base_nodes','guarded_nodes','method'))):
            raise ValueError('wrong acceptance record')
        payload = tf.extractfile(prefix+'selected_nodes_evidence.npz').read()
    if _digest(payload) != _REFERENCE['evidence_export_sha256'] or selected['sha256'] != _REFERENCE['evidence_export_sha256']:
        raise ValueError('wrong selected export identity')
    with np.load(io.BytesIO(payload), allow_pickle=False) as data:
        if (data['atomic_numbers'].tolist() != _REFERENCE['atomic_numbers'] or
            data['processes'].tolist() != _REFERENCE['processes']):
            raise ValueError('wrong evidence ordering')
        return _construct({k:data[k] for k in _KEYS})


def _read_array(z, name, shape, dtype):
    """Validate bounded NPY header before NumPy can allocate an array."""
    entry = z.getinfo(name+'.npy')
    size = int(np.prod(shape, dtype=np.int64))*np.dtype(dtype).itemsize
    if not size+10 <= entry.file_size <= size+4096:
        raise ValueError('invalid cache member size: '+name)
    data = z.read(entry)
    stream = io.BytesIO(data)
    version = np.lib.format.read_magic(stream)
    if version != (1,0):
        raise ValueError('unsupported NPY header version')
    dims, fortran, actual_dtype = np.lib.format.read_array_header_1_0(stream)
    if dims != tuple(shape) or fortran or actual_dtype.str != np.dtype(dtype).str or len(data)-stream.tell()!=size:
        raise ValueError('invalid cache array layout: '+name)
    return np.frombuffer(data, dtype=dtype, offset=stream.tell()).reshape(shape)


def save_modern_cooling_cache(nodes, path):
    """Atomically write the exact qualified table; return the cache Path.

    Temporary file lives beside destination. File data are flushed and fsynced
    before replacement. No partially written destination is exposed. Existing
    readers retain their old file. Save validates evidence, not live CHIANTI.
    """
    _check_kernels()
    arrays = _arrays(nodes)
    arrays['metadata'] = np.frombuffer(_json_bytes(), dtype=np.uint8)
    path = Path(path)
    fd, temp = tempfile.mkstemp(prefix='.'+path.name+'.', suffix='.tmp', dir=path.parent)
    try:
        with os.fdopen(fd,'wb') as f:
            np.savez_compressed(f, **arrays)
            f.flush(); os.fsync(f.fileno())
        load_modern_cooling_cache(temp, verify=False)
        os.replace(temp,path)
    finally:
        if os.path.exists(temp):
            os.unlink(temp)
    return path


def load_modern_cooling_cache(path, *, chianti_root=None, verify=True):
    """Read a qualified table, validating schema, payload and kernel identity.

    Default requires live CHIANTI root and all 672 source hashes. Explicit
    verify=False is for offline evidence inspection only; it never bypasses
    payload, metadata or kernel verification. No silent cache rebuilding.
    """
    if type(verify) is not bool:
        raise TypeError('verify must be bool')
    if verify and chianti_root is None:
        raise ValueError('chianti_root required for live cache verification')
    if not verify and chianti_root is not None:
        raise ValueError('offline verification cannot take chianti_root')
    _check_kernels()
    try:
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
            expected = {k+'.npy' for k in (*_KEYS,'metadata')}
            if len(names)!=len(expected) or set(names)!=expected:
                raise ValueError('unexpected or duplicate cache members')
            meta = _read_array(z,'metadata',(len(_json_bytes()),),'|u1')
            if meta.tobytes()!=_json_bytes():
                raise ValueError('incompatible cache metadata')
            arrays = {k:_read_array(z,k,**{n:_REFERENCE['arrays'][k][n] for n in ('shape','dtype')}) for k in _KEYS}
            nodes = _construct(arrays)
    except (zipfile.BadZipFile, EOFError, RuntimeError, KeyError) as exc:
        raise ValueError('invalid or corrupt cooling cache') from exc
    if verify:
        verify_modern_cooling_atomic_sources(chianti_root)
    return nodes
