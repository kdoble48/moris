"""Joint loads from a Moris result: the force and moment at each bolt, pin or support, as one JSON file.

``elements`` and ``field`` turn the displacements in an Exodus file into stress.  ``regions``
describes where a joint holds the part.  ``loads`` integrates the stress into a force and a
moment per joint and checks that they balance.  ``document`` builds and checks the file.
"""

__version__ = "0.1.0"
