#!/usr/bin/env python3
"""Inspect actual PE32+ exports and runtime dependency resolution on Windows."""
import ctypes
import json
import re
import struct
import subprocess
import sys
from pathlib import Path


def pe_exports(path):
    """Read the PE export name table (not the COFF symbol table)."""
    data = Path(path).read_bytes()
    assert data[:2] == b"MZ", path
    pe = struct.unpack_from("<I", data, 0x3C)[0]
    assert data[pe:pe+4] == b"PE\0\0", path
    machine, sections, _, _, _, opt_size, characteristics = struct.unpack_from(
        "<HHIIIHH", data, pe+4)
    assert machine == 0x8664 and characteristics & 0x2000, path
    opt = pe+24
    assert struct.unpack_from("<H", data, opt)[0] == 0x20B, path
    assert opt_size >= 120 and struct.unpack_from("<I", data, opt+108)[0] >= 1
    export_rva, export_size = struct.unpack_from("<II", data, opt+112)
    assert export_rva and export_size >= 40, path
    ranges = []
    for i in range(sections):
        header = opt+opt_size+40*i
        virtual_size, rva, raw_size, raw_offset = struct.unpack_from("<IIII", data, header+8)
        ranges.append((rva, raw_size, raw_offset))

    def offset(rva):
        for start, size, raw in ranges:
            if start <= rva < start+size:
                return raw+rva-start
        raise ValueError(f"{path}: unmapped RVA {rva:#x}")

    table = offset(export_rva)
    count = struct.unpack_from("<I", data, table+24)[0]
    names = offset(struct.unpack_from("<I", data, table+32)[0])
    assert 0 < count <= len(data)//4
    result = set()
    for i in range(count):
        pos = offset(struct.unpack_from("<I", data, names+4*i)[0])
        result.add(data[pos:data.index(b"\0", pos)].decode("ascii"))
    return result


def imports(text):
    return re.findall(r"^\s*DLL Name:\s*(\S+)\s*$", text, re.M | re.I)


def main(out, ucrt):
    from chianti_tools import cpp_backend, f90_backend, native_runtime

    assert sys.platform == "win32"
    d = json.loads((out/"doctor.json").read_text(encoding="utf-8"))
    assert d["platform"] == "Windows" and d["architecture"].lower() in ("amd64", "x86_64")
    assert d["usable"]
    expected = {"cpp": "cpp/ctcel.dll", "f90": "f90/ctcel_f90.dll", "pie": "cpp/ctpie.dll"}
    assert set(expected) == set(d["backends"])
    counts, direct, loaded = {}, {}, {}
    libraries = []
    for key, rel in expected.items():
        status = d["backends"][key]
        path = (Path("src/chianti_tools")/rel).resolve()
        assert status["usable"] and Path(status["path"]).resolve() == path
        assert ucrt in [Path(p).resolve() for p in status["dll_directories"]]
        exports = pe_exports(path)
        required = status["required_symbols"]
        assert set(required) <= exports
        (out/(path.stem+"-exports.txt")).write_text("\n".join(sorted(exports))+"\n")
        # The real Windows loader resolves dependent DLLs at load time.
        libraries.append(native_runtime.load_library(path, required))
        counts[key] = len(required)
        direct[path.name] = imports((out/(path.stem+"-pe.txt")).read_text(encoding="utf-8"))
        assert direct[path.name], path
    cpp_backend.load_library()
    f90_backend.load_library()
    assert counts == {"cpp": 9, "f90": 8, "pie": 5}

    # Inspect actual loaded GCC runtime DLL paths and their transitive imports.
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    get_handle = kernel.GetModuleHandleW
    get_handle.argtypes = [ctypes.c_wchar_p]
    get_handle.restype = ctypes.c_void_p
    get_path = kernel.GetModuleFileNameW
    get_path.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p, ctypes.c_uint32]
    get_path.restype = ctypes.c_uint32
    pending = [name.lower() for names in direct.values() for name in names]
    seen = set()
    ucrt_seen = False
    while pending:
        name = pending.pop()
        if name in seen:
            continue
        seen.add(name)
        assert name not in {"msys-2.0.dll", "cygwin1.dll", "msvcrt.dll"}, name
        if name == "ucrtbase.dll" or name.startswith("api-ms-win-crt-"):
            ucrt_seen = True
        # API-set virtual names need not correspond to physical loaded modules.
        if name.startswith(("api-ms-", "ext-ms-")):
            continue
        handle = get_handle(name)
        assert handle, f"Imported DLL not loaded: {name}"
        buf = ctypes.create_unicode_buffer(32768)
        n = get_path(handle, buf, len(buf))
        assert 0 < n < len(buf), name
        path = Path(buf.value).resolve()
        loaded[name] = str(path)
        # UCRT64 runtime dependencies must resolve from that exact prefix.
        if name.startswith(("libgcc", "libstdc++", "libgfortran", "libquadmath",
                            "libwinpthread", "libgomp", "libssp")):
            assert path.parent == ucrt, (name, path, ucrt)
            report = subprocess.check_output([str(ucrt/"objdump.exe"), "-p", str(path)],
                                             text=True, encoding="utf-8", errors="replace")
            (out/(name+"-pe.txt")).write_text(report, encoding="utf-8")
            pending.extend(x.lower() for x in imports(report))
    assert ucrt_seen, "No UCRT import found"
    (out/"dependency-resolution.json").write_text(json.dumps({
        "status": "PASS", "direct_imports": direct, "resolved_modules": loaded,
        "ucrt_dir": str(ucrt)}, indent=2)+"\n")
    (out/"abi-summary.json").write_text(json.dumps(counts, indent=2)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]).resolve())
