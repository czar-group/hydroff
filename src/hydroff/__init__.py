"""hydroff: exact-arithmetic hydrogenic atomic form factors with rigorous error bounds."""

from .exact import Exact, Number, Precision
from .formfactor import (
    DEFAULT_TARGETS,
    FORM_FACTOR_TARGETS,
    INTERMEDIATE_TARGETS,
    OPERATOR_TARGETS,
    ExactPieces,
    FormFactorResult,
    HarmonicExpansion,
    HarmonicTerm,
    State,
    compute,
    exact_pieces,
    form_factor,
    to_rational,
)
from .operators import (
    GradientFormFactor,
    clear_caches,
    gradient_form_factor,
    kinetic_form_factor,
    radial_power_form_factor,
)
from .radial import hypergeometric_cache_limit, set_hypergeometric_cache_limit

__version__ = "1.0.0"

__all__ = [
    "DEFAULT_TARGETS",
    "FORM_FACTOR_TARGETS",
    "INTERMEDIATE_TARGETS",
    "OPERATOR_TARGETS",
    "Exact",
    "ExactPieces",
    "FormFactorResult",
    "GradientFormFactor",
    "HarmonicExpansion",
    "HarmonicTerm",
    "Number",
    "Precision",
    "State",
    "clear_caches",
    "compute",
    "exact_pieces",
    "form_factor",
    "gradient_form_factor",
    "hypergeometric_cache_limit",
    "kinetic_form_factor",
    "radial_power_form_factor",
    "set_hypergeometric_cache_limit",
    "to_rational",
    "__version__",
]
