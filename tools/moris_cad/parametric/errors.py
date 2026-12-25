"""Errors raised by the parametric model. Messages are written for the designer."""


class ParametricError(ValueError):
    """Base class for every error this package raises on bad input."""


class ExpressionError(ParametricError):
    """An expression cannot be parsed or evaluated."""


class ParameterError(ParametricError):
    """A named dimension is invalid, out of bounds or unknown."""

    def __init__(self, name, reason):
        self.name = name
        self.reason = reason
        super().__init__(f"Dimension '{name}': {reason}")


class CycleError(ParametricError):
    """Dimensions refer to each other in a loop."""

    def __init__(self, path):
        self.path = list(path)
        super().__init__("Dimensions depend on each other in a loop: " + " -> ".join(self.path))


class FeatureError(ParametricError):
    """One feature of the history failed. `status` lists the state of every feature."""

    def __init__(self, feature_id, index, reason, status=None):
        self.feature_id = feature_id
        self.index = index
        self.reason = reason
        self.status = status or []
        super().__init__(f"Feature {index + 1} '{feature_id}' failed: {reason}")
