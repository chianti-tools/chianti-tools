"""Built-in CEL diagnostics and common line-list examples.

The built-in names are convenience aliases for common nebular diagnostics.
The actual calculations still use the selected CHIANTI data folder.
"""

import chianti_tools as ct


def main():
    print("Available temperature diagnostics:")
    for name in ct.list_diagnostics(kind="temperature"):
        print("  ", name)

    print("\nAvailable density diagnostics:")
    for name in ct.list_diagnostics(kind="density"):
        print("  ", name)

    diag = ct.get_diagnostic("[O III] 4363/(5007+4959)")
    print("\nDiagnostic definition:")
    print(diag)

    temperature = ct.calc_temperature_diagnostic(
        "[O III] 4363/(5007+4959)",
        line_flux_ratio=0.01,
        density=1000.0,
    )
    print("\nTemperature from named diagnostic:", temperature)

    # Equivalent compact style through calc_temperature(..., diagnostic=...).
    temperature2 = ct.calc_temperature(
        diagnostic="[O III] 4363/(5007+4959)",
        line_flux_ratio=0.01,
        density=1000.0,
    )
    print("Temperature from calc_temperature(diagnostic=...):", temperature2)

    density = ct.calc_density_diagnostic(
        "[S II] 6731/6716",
        line_flux_ratio=1.506,
        temperature=10000.0,
    )
    print("Density from named diagnostic:", density)

    density2 = ct.calc_density(
        diagnostic="[S II] 6731/6716",
        line_flux_ratio=1.506,
        temperature=10000.0,
    )
    print("Density from calc_density(diagnostic=...):", density2)

    print("\nCommon [O III] lines:")
    ct.print_line_list("o_iii")

    line = ct.get_line("o_iii", 5007)
    print("\nNearest common line to 5007 A:", line)
    print("Line label:", ct.get_line_label("o_iii", 5007))


if __name__ == "__main__":
    main()
