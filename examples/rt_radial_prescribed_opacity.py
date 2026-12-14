"""M12.6b example: steady radial streaming in two prescribed opacity groups."""
import numpy as np
from chianti_tools.rt.radial_transport import SphericalShellGrid, transport_photons

pc = 3.085677581491367e18
grid = SphericalShellGrid(np.linspace(1, 10, 129)*pc)
# Two illustrative absorption coefficients [cm^-1], not atomic data.
opacity = np.broadcast_to([1e-19, 1e-21], (grid.nshells, 2))
result = transport_photons(grid, opacity, [1e49, 1e48])
print("Escaped photons/s:", result.escaped_photon_rate_s)
print("Absorbed photons/s:", result.absorbed_photon_rate_s.sum(axis=0))
print("Relative closure per group:", result.group_relative_closure)
