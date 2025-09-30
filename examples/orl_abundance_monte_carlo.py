#!/usr/bin/env python3
"""Run the chianti_tools ORL ionic-abundance Monte Carlo example.

The reusable cached/vectorized ORL MC implementation lives in
``chianti_tools.orl_mc`` so other examples can import it without relying on
the examples directory being on ``sys.path``.
"""

from __future__ import annotations

from chianti_tools.orl_mc import main


if __name__ == "__main__":
    raise SystemExit(main())
