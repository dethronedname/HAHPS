"""HAHPS local T and J maps. Caller supplies the molecular backend (see README)."""
from typing import NamedTuple, Protocol

import numpy as np


class Endpoint(NamedTuple):
    full_half: np.ndarray        # F_total(q) / 2, all atoms
    listed_half: np.ndarray      # F_listed(q) / 2, solute only, already in full_half
    potential: float | None      # Full physical potential, when requested


class Node(NamedTuple):
    index: int
    q: np.ndarray
    v: np.ndarray
    potential: float | None


class Provider(Protocol):
    def endpoint(self, q, node, energy) -> Endpoint: ...
    def listed_half(self, solute_q) -> np.ndarray: ...
    def water_project(self, q, v) -> np.ndarray: ...
    def water_drift(self, q, v, h) -> tuple[np.ndarray, np.ndarray]: ...
    def solute_project(self, q, v) -> np.ndarray: ...
    def solute_drift(self, q, v, h) -> tuple[np.ndarray, np.ndarray]: ...


def trajectory(q, v, mass, provider: Provider, *, steps: int, waters: int = 213,
               arm: str = "J", h: float = 0.001, energy_every: int = 4):
    """Yield synchronized endpoint nodes, including node zero. Treat these as read-only.

    h is in ps. The provider owns the box, list policy, force and constraint solvers.
    Drifts return a position and its constrained displacement divided by the interval.
    Keep each molecule whole in the coordinate chart passed to the solver.
    """
    if arm not in ("T", "J") or not np.isfinite(h) or h <= 0:
        raise ValueError("expected arm T or J and positive finite step")
    if waters < 1 or steps < 0 or energy_every < 1:
        raise ValueError("invalid water count, number of steps or output stride")
    off = 3 * waters
    q, v, mass = (np.array(a, dtype=np.float64, copy=True) for a in (q, v, mass))
    if (mass.ndim != 1 or len(mass) <= off or not np.all(np.isfinite(mass))
            or np.any(mass <= 0) or q.shape != (len(mass), 3) or v.shape != q.shape):
        raise ValueError("invalid mass or coordinate layout")
    m = mass[:, None]
    md = m[off:]
    u = h / 2
    split = arm == "J"

    def water(a):
        return a[:off].reshape(waters, 3, 3)

    def evaluate(i):
        request = i % energy_every == 0
        e = provider.endpoint(q, i, request)
        if e.full_half.shape != q.shape or e.listed_half.shape != q[off:].shape:
            raise ValueError("incorrect force layout")
        if request and (e.potential is None or not np.isfinite(e.potential)):
            raise ValueError("physical potential missing at a requested endpoint")
        return e

    e = evaluate(0)
    yield Node(0, q, v, e.potential)
    for i in range(1, steps + 1):
        vh = v + h * e.full_half / m
        if split:
            # The listed contribution to each endpoint kick is h F_listed / 4.
            vh[off:] -= u * e.listed_half / md
            x, vx = provider.water_drift(
                water(q), provider.water_project(water(q), water(vh)), u)
            vx = provider.water_project(x, vx)
            x, c = provider.water_drift(x, vx, u)
            c = provider.water_project(x, c)

            a, ca = provider.solute_drift(q[off:], vh[off:], u)
            mid = provider.listed_half(a)
            if mid.shape != a.shape:
                raise ValueError("incorrect midpoint force layout")
            va = provider.solute_project(a, ca + u * mid / md)
            y, cy = provider.solute_drift(a, va + u * mid / md, u)
        else:
            x, c = provider.water_drift(water(q), water(vh), h)
            y, cy = provider.solute_drift(q[off:], vh[off:], h)

        q = np.vstack((x.reshape(-1, 3), y))
        chord = np.vstack((c.reshape(-1, 3), cy))
        e = evaluate(i)
        v = chord + h * e.full_half / m
        if split:
            v[off:] -= u * e.listed_half / md
        v[:off] = provider.water_project(water(q), water(v)).reshape(-1, 3)
        v[off:] = provider.solute_project(q[off:], v[off:])
        yield Node(i, q, v, e.potential)
