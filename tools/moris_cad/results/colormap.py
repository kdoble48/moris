"""Color maps and tick labels. Plain numpy, so it also runs inside Blender."""

import numpy as np

# 17 evenly spaced samples of the matplotlib maps of the same name, as sRGB.
_MAPS = {
    "viridis": "440154 48186a 472d7b 424086 3b528b 33638d 2c728e 26828e 21918c "
               "1fa088 28ae80 3fbc73 5ec962 84d44b addc30 d8e219 fde725",
    "coolwarm": "3b4cc0 4e68d8 6282ea 779af7 8db0fe a3c2fe b9d0f9 ccd9ed dddcdc "
                "ecd3c5 f5c4ac f7b093 f4987a eb7d62 dd5f4b ca3b37 b40426",
}
MISSING_COLOR = "9a9a9a"
# Solid colors for blocks and side sets (Okabe and Ito, readable with color blindness).
SOLID_COLORS = ("0072b2", "e69f00", "009e73", "cc79a7", "56b4e9", "d55e00", "f0e442")


def names() -> list[str]:
    return list(_MAPS)


def linear(hex_color: str) -> np.ndarray:
    """sRGB hex to the linear RGB that Blender works in."""
    srgb = np.array([int(hex_color[i:i + 2], 16) for i in (0, 2, 4)]) / 255.0
    return np.where(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055) ** 2.4)


def stops(name: str) -> np.ndarray:
    """(17, 3) linear RGB colors, evenly spaced from 0 to 1."""
    if name not in _MAPS:
        raise ValueError(f"unknown color map {name!r}; choose from {', '.join(_MAPS)}")
    return np.array([linear(color) for color in _MAPS[name].split()])


def normalize(values: np.ndarray, low: float, high: float) -> tuple[np.ndarray, np.ndarray]:
    """Map values to 0..1, and return them with a mask of the values that exist."""
    valid = np.isfinite(values)
    if high > low:
        scaled = np.clip((np.where(valid, values, low) - low) / (high - low), 0.0, 1.0)
    else:
        scaled = np.full(len(values), 0.5)
    return scaled, valid


def colors(scaled: np.ndarray, valid: np.ndarray, name: str) -> np.ndarray:
    """(n, 4) linear RGBA colors. Missing values are gray."""
    table = stops(name)
    grid = np.linspace(0.0, 1.0, len(table))
    rgba = np.ones((len(scaled), 4))
    for channel in range(3):
        rgba[:, channel] = np.interp(scaled, grid, table[:, channel])
    rgba[~valid, :3] = linear(MISSING_COLOR)
    return rgba


def tick_labels(values: list[float]) -> list[str]:
    """Shortest labels that keep different values apart. Round-off around zero is shown as 0."""
    noise = 1e-12 * max(abs(value) for value in values)
    values = [0.0 if abs(value) <= noise else value for value in values]
    for digits in range(4, 17):
        labels = [f"{value:.{digits}g}" for value in values]
        if len(set(labels)) == len(set(values)):
            break
    return labels
