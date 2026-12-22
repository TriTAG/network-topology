from importlib.metadata import version

from .match import MatchedRoute, SampleMatch, getMatchedRoutes, match_routes_detailed
from .topo import getNetworkTopology

__version__ = version("network-topology")

__all__ = [
    "MatchedRoute",
    "SampleMatch",
    "__version__",
    "getMatchedRoutes",
    "getNetworkTopology",
    "match_routes_detailed",
]
