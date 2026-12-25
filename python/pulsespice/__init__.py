"""
PulseSPICE Python Engineering SDK
High-performance C++14 MNA/Newton-Raphson SPICE engine with NumPy metrics & Studio API.
"""

from .circuit import Circuit
from .engine import Engine, SimulationError
from . import metrics

__version__ = "1.0.0"
__all__ = ["Circuit", "Engine", "SimulationError", "metrics", "__version__"]
