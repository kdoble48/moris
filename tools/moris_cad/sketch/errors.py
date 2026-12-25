"""Errors whose text is meant to be shown to the person drawing the sketch."""


class SketchError(ValueError):
    """The sketch is malformed or cannot be solved."""


class ConflictError(SketchError):
    """Some constraints cannot hold together. `constraints` lists their ids."""

    def __init__(self, message: str, constraints: list[str]):
        super().__init__(message)
        self.constraints = constraints


class ProfileError(SketchError):
    """The solved sketch does not form closed, non-crossing outlines."""
