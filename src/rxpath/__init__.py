"""VeloxChem-derived reaction mapping and force-field TS guesses."""

from importlib.metadata import PackageNotFoundError, version

from rxpath import ff as ff
from rxpath import gfnff as gfnff
from rxpath import scoring as scoring
from rxpath.builder import PreparedReaction, prepare_endpoints
from rxpath.draw import (
    bond_data,
    draw_mechanisms,
    profile_data,
)
from rxpath.ff import TransitionStateGuesser, set_verbose
from rxpath.mapping import Mechanism, map_reaction, map_smiles, mechanisms
from rxpath.scoring import CalculatorMethod, ScoreResult
from rxpath.structure import Geometry, ReactionPath, ReactionPaths
from rxpath.xtb import set_xtb

try:
    __version__ = version("rxpath")
except PackageNotFoundError:
    __version__ = "0.0.0+source"

__all__ = [
    "CalculatorMethod",
    "Geometry",
    "Mechanism",
    "PreparedReaction",
    "ReactionPath",
    "ReactionPaths",
    "ScoreResult",
    "TransitionStateGuesser",
    "bond_data",
    "draw_mechanisms",
    "map_reaction",
    "map_smiles",
    "mechanisms",
    "prepare_endpoints",
    "profile_data",
    "set_verbose",
    "set_xtb",
]
