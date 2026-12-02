"""TerraCell: one sealed chamber, one photon, seven physical domains.

A photon-through-domains simulator with instrument models, HDF5 logging,
a coupling-coefficient analysis stack, and a closed-loop verification
protocol. TerraCell implements the Aries Hilton Energy Transduction
Framework (AHETF) chamber design as software.

Every output of this package is SIMULATED. No real photon measurements,
no hardware, no measured efficiency claims. See README.md for the honest
scope and the list of unproven claims.
"""

__version__ = "1.0.0"

from terracell.chamber import Chamber, ChamberParameters, run_protocol
from terracell.domains import DOMAINS

__all__ = ["__version__", "Chamber", "ChamberParameters", "run_protocol", "DOMAINS"]
