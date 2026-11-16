from chianti_tools import compiled_backend_status, cpp_backend, f90_backend


def test_compiled_backend_status_shape():
    status = compiled_backend_status()
    assert set(status) == {"cpp", "f90", "pie"}
    for key in ("cpp", "f90", "pie"):
        item = status[key]
        for field in ("backend", "file_found", "loadable", "usable", "path", "error", "missing_symbols", "required_symbols"):
            assert field in item
        assert isinstance(item["required_symbols"], list)


def test_backend_is_available_requires_usable_symbols():
    # The source distribution used by CI may or may not have built shared
    # libraries, but is_available() must agree with the detailed status flag.
    assert cpp_backend.is_available() == bool(cpp_backend.backend_status().get("usable"))
    assert f90_backend.is_available() == bool(f90_backend.backend_status().get("usable"))
