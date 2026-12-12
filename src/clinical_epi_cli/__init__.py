"""Clinical epidemiology calculators: a zero-dependency Python package.

The six engines cover stratified Mantel-Haenszel analysis, direct and indirect
standardisation, person-time incidence, population attributable fractions,
McNemar paired analysis and Wallinga-Lipsitch reproduction-number conversion.
"""

from __future__ import annotations

from .mantel_haenszel import breslow_day, mantel_haenszel
from .mcnemar import mcnemar
from .paf import attributable_fraction
from .person_time import person_time, rate_ci
from .reproduction import reproduction_number
from .standardize import direct_standardize, indirect_standardize

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "attributable_fraction",
    "breslow_day",
    "direct_standardize",
    "indirect_standardize",
    "mantel_haenszel",
    "mcnemar",
    "person_time",
    "rate_ci",
    "reproduction_number",
]
