#!/usr/bin/env python3
"""Print a validation table for selected reddening/extinction laws.

The table lists both forms used by ``chianti_tools.ext``:

* ``ext.redlaw(lambda)`` values used for nebular dereddening; and
* ``X(lambda) = A(lambda) / E(B-V)`` for plotting extinction curves.

The selected wavelengths are common optical/near-IR nebular lines.
"""

from __future__ import annotations

from chianti_tools import ext


WAVELENGTHS = [3727.0, 3869.0, 4363.0, 4861.0, 5007.0, 6563.0, 6716.0, 6731.0, 9069.0, 9532.0]
LAWS = ["GAL", "GAL2", "CCM", "JBK", "SMC", "LMC", "IRAF_GAL3"]


def print_table(kind: str) -> None:
    if kind == "f":
        title = "ext.redlaw(lambda) values"
        func = ext.redlaw
    elif kind == "x":
        title = "X(lambda) = A(lambda)/E(B-V)"
        func = ext.redlaw_x
    else:
        raise ValueError("kind must be 'f' or 'x'")

    print("\n" + title)
    header = ["wave_A", *LAWS]
    print(" ".join(f"{h:>12s}" for h in header))
    for wave in WAVELENGTHS:
        row = [f"{wave:12.1f}"]
        for law in LAWS:
            row.append(f"{func(wave, law=law):12.6f}")
        print(" ".join(row))


def main() -> None:
    print_table("f")
    print_table("x")


if __name__ == "__main__":
    main()
