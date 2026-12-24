"""A small ball-and-stick view of two molecules and the contacts between them (``gui.binding_dialog``): drawn with QPainter, turned by
dragging, zoomed with the wheel. For a glance beside a table; the 3D dock is for looking closely."""

from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QBrush, QColor, QPainter, QPen, QRadialGradient
from PySide6.QtWidgets import QWidget

COLORS = {1: "#f2f2f2", 6: "#6e6e6e", 7: "#3f6fd8", 8: "#e0342b", 9: "#7ccf5a", 15: "#ff8c1a", 16: "#e8c42e", 17: "#2fc12f", 35: "#a2371f", 53: "#8b3fb0"}
RADII = {1: 0.28, 6: 0.42, 7: 0.42, 8: 0.42, 9: 0.40}
HOST_BOND, GUEST_BOND, CONTACT = "#8a8a8a", "#2f7fc1", "#d95f02"


class PoseView(QWidget):
    """``show_pose(numbers, positions, bonds, n_host, pairs)`` draws; ``clear()`` empties."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumSize(220, 180)
        self.setToolTip("Drag to turn, wheel to zoom. Grey sticks: the group; blue sticks: the molecule; dashed: the closest contacts")
        self.clear()

    def clear(self) -> None:
        self._numbers, self._xyz, self._bonds, self._pairs, self._n_host = [], np.zeros((0, 3)), [], [], 0
        self._turn, self._zoom, self._last = np.eye(3), 1.0, None
        self.update()

    def show_pose(self, numbers, positions, bonds, n_host: int, pairs=()) -> None:
        xyz = np.asarray(positions, float)
        self._numbers, self._bonds, self._pairs, self._n_host = [int(z) for z in numbers], list(bonds), list(pairs), int(n_host)
        self._xyz = xyz - xyz.mean(0)
        # the longest direction lies across the view, the shortest along the line of sight
        _u, _s, axes = np.linalg.svd(self._xyz, full_matrices=False)
        if len(axes) == 3:
            self._turn = axes if np.linalg.det(axes) > 0 else axes * np.array([[1.0], [1.0], [-1.0]])
        self._zoom = 1.0
        self.update()

    # ------------------------------------------------------------------ mouse
    def mousePressEvent(self, event) -> None:
        self._last = event.position()

    def mouseMoveEvent(self, event) -> None:
        if self._last is None:
            return
        d, self._last = event.position() - self._last, event.position()
        self.turn(d.x() * 0.01, d.y() * 0.01)

    def turn(self, about_y: float, about_x: float) -> None:
        cy, sy, cx, sx = math.cos(about_y), math.sin(about_y), math.cos(about_x), math.sin(about_x)
        self._turn = np.array([[1, 0, 0], [0, cx, sx], [0, -sx, cx]]) @ np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]]) @ self._turn
        self.update()

    def wheelEvent(self, event) -> None:
        self._zoom = float(np.clip(self._zoom * 1.0015 ** event.angleDelta().y(), 0.3, 6.0))
        self.update()
        event.accept()

    # ------------------------------------------------------------------ painting
    def paintEvent(self, _event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.fillRect(self.rect(), self.palette().base())
        if not self._numbers:
            return
        xyz = self._xyz @ self._turn.T
        reach = np.abs(self._xyz @ self._turn.T)[:, :2].max(0) + 0.8
        scale = self._zoom * min(self.width() / (2 * reach[0]), self.height() / (2 * reach[1]), 60.0)
        at = [QPointF(self.width() / 2 + x * scale, self.height() / 2 - y * scale) for x, y, _z in xyz]
        depth = xyz[:, 2]
        low, span = float(depth.min()), max(1e-6, float(np.ptp(depth)))

        def fade(color: str, z: float) -> QColor:                             # what lies behind goes towards the background
            c, back = QColor(color), self.palette().base().color()
            w = 0.45 * (1.0 - (z - low) / span)
            return QColor(*(round((1 - w) * a + w * b) for a, b in zip(c.getRgb()[:3], back.getRgb()[:3], strict=True)))

        items: list[tuple[float, str, int]] = [(float(depth[i]), "atom", i) for i in range(len(at))]
        items += [(float(min(depth[i], depth[j])) - 0.05, "bond", k) for k, (i, j) in enumerate(self._bonds)]
        items += [(float(max(depth[i], depth[j])), "pair", k) for k, (i, j) in enumerate(self._pairs)]
        for z, what, k in sorted(items):
            if what == "atom":
                r = RADII.get(self._numbers[k], 0.45) * scale
                c = fade(COLORS.get(self._numbers[k], "#c060c0"), z)
                g = QRadialGradient(at[k] - QPointF(0.35 * r, 0.35 * r), 1.3 * r)
                g.setColorAt(0.0, c.lighter(150))
                g.setColorAt(1.0, c.darker(115))
                p.setPen(QPen(c.darker(170), 1.0))
                p.setBrush(QBrush(g))
                p.drawEllipse(at[k], r, r)
                continue
            i, j = (self._bonds if what == "bond" else self._pairs)[k]
            if what == "bond":
                pen = QPen(fade(HOST_BOND if i < self._n_host else GUEST_BOND, z), max(2.0, 0.16 * scale))
                pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            else:
                pen = QPen(QColor(CONTACT), 2.0, Qt.PenStyle.DashLine)
            p.setPen(pen)
            p.drawLine(at[i], at[j])
