#!/usr/bin/env python3
"""Independent raw-file alignment qualification for the three 128^3 superwind snapshots."""
import argparse
import json
from pathlib import Path
import numpy as np
from chianti_tools import synth

N = 128
L = 3.0856775814913673e18
T = 3.15576e13
M = 1.98847e33
MH = 1.6735575e-24
KB = 1.380649e-16
DX = 50 / N
FIELDS = ("rho", "pressure", "vx", "vy", "vz")

def indices(x, y, z):
    ids = []
    for a in (x, y, z):
        i = np.rint((a + 25) / DX - .5).astype(np.int64)
        if np.any((i < 0) | (i >= N)):
            raise ValueError("Cell outside expected domain")
        np.testing.assert_allclose(a, -25 + (i + .5) * DX, rtol=0, atol=1e-6)
        ids.append(i)
    return ids[0] + N * (ids[1] + N * ids[2])

def raw_hdf(path, kind):
    import h5py
    ref = np.empty((5, N**3))
    seen = np.zeros(N**3, dtype=bool)
    with h5py.File(path, "r") as f:
        pp = kind == "athenapp"
        faces = [f[k][...] for k in (("x1f","x2f","x3f") if pp else
                                      ("Locations/x","Locations/y","Locations/z"))]
        prim = f["prim"]
        for b in range(faces[0].shape[0]):
            axes = []
            for a in faces:
                np.testing.assert_allclose(np.diff(a[b]), DX, rtol=0, atol=1e-6)
                axes.append((a[b,1:].astype(float)+a[b,:-1].astype(float))/2)
            z,y,x = np.meshgrid(axes[2],axes[1],axes[0],indexing="ij")
            key = indices(x.ravel(),y.ravel(),z.ravel())
            if np.any(seen[key]) or np.unique(key).size != key.size:
                raise ValueError("Repeated raw HDF cell")
            seen[key] = True
            vals = prim[:,b] if pp else prim[b][[0,4,1,2,3]]
            ref[:,key] = vals.reshape(5,-1)
    if not seen.all():
        raise ValueError("Missing raw HDF cells")
    return ref

def raw_vtk(path):
    # This independent parser targets only the supplied binary STRUCTURED_POINTS file.
    with open(path, "rb") as f:
        for line in f:
            words = line.split()
            if not words:
                continue
            if words[0] == b"DIMENSIONS":
                assert tuple(map(int,words[1:])) == (N+1,)*3
            if words[0] == b"ORIGIN":
                np.testing.assert_allclose(list(map(float,words[1:])),[-25]*3)
            if words[0] == b"SPACING":
                np.testing.assert_allclose(list(map(float,words[1:])),[DX]*3)
            if words[0] == b"CELL_DATA":
                assert int(words[1]) == N**3
                break
        data = {}
        while True:
            line = f.readline()
            if not line:
                break
            if not line.strip():
                continue
            words = line.split()
            if words[0] != b"SCALARS" or words[2] != b"float":
                raise ValueError(f"Unexpected VTK field header: {line!r}")
            assert f.readline().startswith(b"LOOKUP_TABLE")
            payload = f.read(N**3*4)
            if len(payload) != N**3*4:
                raise ValueError("Truncated VTK field")
            data[words[1].decode()] = np.frombuffer(payload,dtype=">f4").astype(float)
    return np.array([data["dens"],data["eint"]*(2/3),
                     data["velx"],data["vely"],data["velz"]])

def qualify(path, kind):
    c = synth.read_snapshot(path, format=kind)
    key = indices(*(a/L for a in c.position_cm))
    assert key.size == N**3 and np.unique(key).size == N**3
    for w in c.width_cm:
        np.testing.assert_allclose(w/L,DX,rtol=0,atol=1e-6)
    ref = raw_vtk(path) if kind == "athenak" else raw_hdf(path,kind)
    ref = ref[:,key]
    actual = [c.mass_density/(M/L**3),c.pressure/(M/(L*T*T)),
              *(v/(L/T) for v in c.velocity_cm_s)]
    actual.append(c.temperature)
    expected = list(ref) + [(ref[1]/ref[0])*(L/T)**2*.61*MH/KB]
    results = {}
    for name,a,b in zip((*FIELDS,"temperature"),actual,expected):
        scale = float(np.max(np.abs(b)))
        # Absolute tolerance near zero is relative to the entire field's scale.
        np.testing.assert_allclose(a,b,rtol=1e-7,atol=scale*1e-12)
        results[name] = float(np.max(np.abs(a-b))/scale)
    return dict(status="PASS",matched_cells=int(key.size),
                max_absolute_error_over_field_max=results)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"):
        p.add_argument("--"+kind, type=Path, required=True)
    p.add_argument("--out",type=Path,default=Path("field_alignment.json"))
    args=p.parse_args()
    out={}
    for kind in ("athenapp","athenak","athenapk"):
        try:
            out[kind]=qualify(getattr(args,kind),kind)
        except Exception as exc:
            out[kind]={"status":"FAIL","error":f"{type(exc).__name__}: {exc}"}
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
    return int(any(x["status"]!="PASS" for x in out.values()))
if __name__ == "__main__":
    raise SystemExit(main())
