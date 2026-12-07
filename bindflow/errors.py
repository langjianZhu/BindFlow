"""Exception hierarchy used across BindFlow."""


class BindFlowError(Exception):
    """Base class for all expected BindFlow failures."""


class ConfigError(BindFlowError):
    """Raised when a configuration file is missing, malformed or inconsistent."""


class PreflightError(BindFlowError):
    """Raised when doctor/preflight finds blocking problems."""


class ExternalToolError(BindFlowError):
    """Raised when an external engine (FoldX, Rosetta, smina, MPNN) fails."""


class StageError(BindFlowError):
    """Raised when a pipeline stage cannot complete."""
