from importlib.metadata import version

from .match import getMatchedRoutes
from .topo import getNetworkTopology

__version__ = version("network-topology")

__all__ = ["__version__", "getMatchedRoutes", "getNetworkTopology"]
