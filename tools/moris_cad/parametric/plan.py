"""Turn a feature history into Blender objects and modifier stacks, as plain data.

A body that only one feature uses hands its object on, so a plate with holes is
one object with a Boolean modifier. A body used in several places keeps its own
object, and the features built on it start from a copy of its stack.
"""

from dataclasses import dataclass, field


@dataclass
class Stack:
    """One Blender object: a base solid and the features applied to it, in order."""

    key: str                                    # id of the feature that created the object
    base: str                                   # id of the primitive or extrude
    modifiers: list = field(default_factory=list)   # feature ids


def make_plan(features, history, result):
    """Return `(stacks, owner)`: stacks by key, and the stack that holds each feature's body."""
    uses = {feature["id"]: 0 for feature in features}
    uses[result] += 1
    for feature in features:
        step = history.steps.get(feature["id"])
        for name in ([step.target, *step.tools] if step else []):
            uses[name] += 1

    stacks, owner = {}, {}
    for feature in features:
        name = feature["id"]
        if history.bodies[name] is None:
            continue
        step = history.steps.get(name)
        if step is None:
            stacks[name] = owner[name] = Stack(name, name)
            continue
        source = owner[step.target]
        if uses[step.target] > 1:
            source = stacks[name] = Stack(name, source.base, list(source.modifiers))
        if step.type != "pass":
            source.modifiers.append(name)
        owner[name] = source
    return stacks, owner
