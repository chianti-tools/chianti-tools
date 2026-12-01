"""Legacy VTK parsing adapted from the supplied AthenaK radial plotter."""
import numpy as np

class LegacyVTKReader:
    def __init__(self, fname):
        self.fname = fname
        with open(fname, "rb") as f:
            self.raw = f.read()
        self.pos = 0
        self.binary = False

    def readline(self):
        if self.pos >= len(self.raw):
            return ""
        j = self.raw.find(b"\n", self.pos)
        if j < 0:
            line = self.raw[self.pos:]
            self.pos = len(self.raw)
        else:
            line = self.raw[self.pos:j]
            self.pos = j + 1
        return line.decode("latin1", errors="ignore").strip()

    def read_ascii_numbers(self, nvals):
        vals = []
        while self.pos < len(self.raw) and len(vals) < nvals:
            line = self.readline()
            if line:
                vals.extend(float(x) for x in line.split())
        if len(vals) < nvals:
            raise RuntimeError(f"{self.fname}: expected {nvals} ASCII values, got {len(vals)}")
        return np.asarray(vals[:nvals], dtype=float)

    def read_binary_numbers(self, nvals, vtk_dtype):
        vtk_dtype = vtk_dtype.lower()
        dtypes = {
            "float": ">f4", "float32": ">f4",
            "double": ">f8", "float64": ">f8",
            "int": ">i4", "int32": ">i4",
            "unsigned_int": ">u4", "uint": ">u4", "uint32": ">u4",
            "short": ">i2", "int16": ">i2",
            "unsigned_short": ">u2", "uint16": ">u2",
            "char": ">i1", "int8": ">i1",
            "unsigned_char": ">u1", "uint8": ">u1",
        }
        if vtk_dtype not in dtypes:
            raise RuntimeError(f"{self.fname}: unsupported VTK dtype '{vtk_dtype}'")
        dtype = dtypes[vtk_dtype]
        nbytes = np.dtype(dtype).itemsize * nvals
        if self.pos + nbytes > len(self.raw):
            raise RuntimeError(
                f"{self.fname}: binary read beyond EOF, wanted {nvals} values of dtype {vtk_dtype}"
            )
        arr = np.frombuffer(self.raw, dtype=dtype, count=nvals, offset=self.pos).astype(float)
        self.pos += nbytes
        while self.pos < len(self.raw) and self.raw[self.pos:self.pos + 1] in (
            b"\n", b"\r", b" ", b"\t"
        ):
            self.pos += 1
        return arr

    def read_numbers(self, nvals, vtk_dtype="float"):
        return self.read_binary_numbers(nvals, vtk_dtype) if self.binary else self.read_ascii_numbers(nvals)

def parse_vtk_legacy(fname):
    r = LegacyVTKReader(fname)

    dataset = None
    dims = None
    origin = None
    spacing = None
    xcoords = ycoords = zcoords = None
    cell_data_n = None
    point_data_n = None
    fields = {}
    time_val = None

    r.readline()
    r.readline()
    fmt = r.readline().upper()
    r.binary = "BINARY" in fmt

    while r.pos < len(r.raw):
        line = r.readline()
        if not line:
            continue
        parts = line.split()
        if not parts:
            continue
        key = parts[0].upper()

        if key == "DATASET" and len(parts) >= 2:
            dataset = parts[1].upper()
        elif key == "DIMENSIONS" and len(parts) >= 4:
            dims = tuple(int(x) for x in parts[1:4])
        elif key == "ORIGIN" and len(parts) >= 4:
            origin = tuple(float(x) for x in parts[1:4])
        elif key == "SPACING" and len(parts) >= 4:
            spacing = tuple(float(x) for x in parts[1:4])
        elif key == "X_COORDINATES" and len(parts) >= 3:
            xcoords = r.read_numbers(int(parts[1]), parts[2])
        elif key == "Y_COORDINATES" and len(parts) >= 3:
            ycoords = r.read_numbers(int(parts[1]), parts[2])
        elif key == "Z_COORDINATES" and len(parts) >= 3:
            zcoords = r.read_numbers(int(parts[1]), parts[2])
        elif key == "CELL_DATA" and len(parts) >= 2:
            cell_data_n = int(parts[1])
            point_data_n = None
        elif key == "POINT_DATA" and len(parts) >= 2:
            point_data_n = int(parts[1])
            cell_data_n = None
        elif key == "SCALARS" and len(parts) >= 3:
            name = parts[1]
            dtype = parts[2]
            ncomp = int(parts[3]) if len(parts) >= 4 else 1
            nitems = cell_data_n if cell_data_n is not None else point_data_n
            if nitems is None:
                raise RuntimeError(f"{fname}: SCALARS {name} before CELL_DATA/POINT_DATA")
            lookup = r.readline()
            if not lookup.upper().startswith("LOOKUP_TABLE"):
                raise RuntimeError(f"{fname}: expected LOOKUP_TABLE after SCALARS {name}, got '{lookup}'")
            arr = r.read_numbers(nitems * ncomp, dtype)
            if ncomp > 1:
                arr = arr.reshape(nitems, ncomp)
            fields[name] = arr
        elif key == "VECTORS" and len(parts) >= 3:
            name = parts[1]
            dtype = parts[2]
            nitems = cell_data_n if cell_data_n is not None else point_data_n
            if nitems is None:
                raise RuntimeError(f"{fname}: VECTORS {name} before CELL_DATA/POINT_DATA")
            fields[name] = r.read_numbers(nitems * 3, dtype).reshape(nitems, 3)
        elif key == "FIELD" and len(parts) >= 3:
            nfield = int(parts[2])
            for _ in range(nfield):
                fparts = r.readline().split()
                if len(fparts) < 4:
                    continue
                name = fparts[0]
                ncomp = int(fparts[1])
                ntuple = int(fparts[2])
                dtype = fparts[3]
                arr = r.read_numbers(ncomp * ntuple, dtype)
                if ncomp > 1:
                    arr = arr.reshape(ntuple, ncomp)
                fields[name] = arr
                if name.lower() in ("time", "t", "simulation_time"):
                    time_val = float(np.asarray(arr).ravel()[0])

    return {
        "file": fname,
        "dataset": dataset,
        "dims": dims,
        "origin": origin,
        "spacing": spacing,
        "xcoords": xcoords,
        "ycoords": ycoords,
        "zcoords": zcoords,
        "cell_data_n": cell_data_n,
        "point_data_n": point_data_n,
        "fields": fields,
        "time": time_val,
        "binary": r.binary,
    }

def centers_from_coords(coords):
    coords = np.asarray(coords, dtype=float)
    if coords.size <= 1:
        return coords
    return 0.5 * (coords[:-1] + coords[1:])

def cell_centers_1d(vtk):
    dims = vtk["dims"]
    if dims is None:
        raise RuntimeError(f"{vtk['file']}: missing DIMENSIONS")

    if vtk["dataset"] == "STRUCTURED_POINTS":
        if vtk["origin"] is None or vtk["spacing"] is None:
            raise RuntimeError(f"{vtk['file']}: STRUCTURED_POINTS missing ORIGIN/SPACING")
        nx, ny, nz = dims[0] - 1, dims[1] - 1, dims[2] - 1
        nx = max(nx, 1)
        ny = max(ny, 1)
        nz = max(nz, 1)
        x = vtk["origin"][0] + (np.arange(nx) + 0.5) * vtk["spacing"][0]
        y = vtk["origin"][1] + (np.arange(ny) + 0.5) * vtk["spacing"][1]
        z = vtk["origin"][2] + (np.arange(nz) + 0.5) * vtk["spacing"][2]
        return x, y, z

    if vtk["xcoords"] is not None and vtk["ycoords"] is not None and vtk["zcoords"] is not None:
        return centers_from_coords(vtk["xcoords"]), centers_from_coords(vtk["ycoords"]), centers_from_coords(vtk["zcoords"])

    raise RuntimeError(f"{vtk['file']}: unsupported dataset/coordinate layout: {vtk['dataset']}")

def flatten_xyz(x, y, z):
    # VTK legacy cell data order is i + nx*(j + ny*k), i.e. x fastest.
    # meshgrid(indexing='ij') plus Fortran ravel gives that order.
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    return X.ravel(order="F"), Y.ravel(order="F"), Z.ravel(order="F")
