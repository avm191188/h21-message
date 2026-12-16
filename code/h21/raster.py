"""
Растровая графика: холст из нулей и единиц, линии, окружности, эллипсы, глифы, числа.
Используется и для страниц послания, и для рисунков.
"""

from __future__ import annotations

import math

import numpy as np

from .glyphs import GLYPHS, CELL, GLYPH_SIZE
from .script import int_to_cells


class Canvas:
    def __init__(self, width: int, height: int):
        self.w = width
        self.h = height
        self.a = np.zeros((height, width), dtype=np.uint8)

    # --- базовые примитивы ---
    def set(self, x: int, y: int, v: int = 1) -> None:
        if 0 <= x < self.w and 0 <= y < self.h:
            self.a[y, x] = v

    def line(self, x0: float, y0: float, x1: float, y1: float, dash: int = 0) -> None:
        """Отрезок по алгоритму Брезенхэма. dash>0 — пунктир (dash пикселей штрих, dash пропуск)."""
        x0, y0, x1, y1 = int(round(x0)), int(round(y0)), int(round(x1)), int(round(y1))
        dx, dy = abs(x1 - x0), -abs(y1 - y0)
        sx = 1 if x0 < x1 else -1
        sy = 1 if y0 < y1 else -1
        err = dx + dy
        k = 0
        while True:
            if dash <= 0 or (k // dash) % 2 == 0:
                self.set(x0, y0)
            k += 1
            if x0 == x1 and y0 == y1:
                break
            e2 = 2 * err
            if e2 >= dy:
                err += dy
                x0 += sx
            if e2 <= dx:
                err += dx
                y0 += sy

    def circle(self, cx: float, cy: float, r: float, dash: int = 0) -> None:
        n = max(16, int(2 * math.pi * r * 2))
        pts = []
        for i in range(n + 1):
            t = 2 * math.pi * i / n
            pts.append((cx + r * math.cos(t), cy + r * math.sin(t)))
        self.polyline(pts, dash=dash)

    def ellipse(self, cx: float, cy: float, a: float, b: float, rot: float = 0.0, dash: int = 0,
                t0: float = 0.0, t1: float = 2 * math.pi) -> None:
        n = max(24, int((a + b) * math.pi * 2))
        pts = []
        cr, sr = math.cos(rot), math.sin(rot)
        for i in range(n + 1):
            t = t0 + (t1 - t0) * i / n
            x, y = a * math.cos(t), b * math.sin(t)
            pts.append((cx + x * cr - y * sr, cy + x * sr + y * cr))
        self.polyline(pts, dash=dash)

    def polyline(self, pts, dash: int = 0) -> None:
        if dash <= 0:
            for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
                self.line(x0, y0, x1, y1)
            return
        # пунктир по длине дуги
        acc = 0.0
        for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
            seg = math.hypot(x1 - x0, y1 - y0)
            steps = max(1, int(seg * 2))
            for s in range(steps):
                t = s / steps
                if int((acc + seg * t) // dash) % 2 == 0:
                    self.set(int(round(x0 + (x1 - x0) * t)), int(round(y0 + (y1 - y0) * t)))
            acc += seg

    def disk(self, cx: float, cy: float, r: float) -> None:
        y0, y1 = int(math.floor(cy - r)), int(math.ceil(cy + r))
        x0, x1 = int(math.floor(cx - r)), int(math.ceil(cx + r))
        for y in range(y0, y1 + 1):
            for x in range(x0, x1 + 1):
                if (x - cx) ** 2 + (y - cy) ** 2 <= r * r + 0.25:
                    self.set(x, y)

    def rect(self, x0: int, y0: int, x1: int, y1: int, fill: bool = False) -> None:
        if fill:
            for y in range(y0, y1 + 1):
                for x in range(x0, x1 + 1):
                    self.set(x, y)
        else:
            self.line(x0, y0, x1, y0)
            self.line(x0, y1, x1, y1)
            self.line(x0, y0, x0, y1)
            self.line(x1, y0, x1, y1)

    def arrow(self, x0: float, y0: float, x1: float, y1: float, head: float = 4.0, dash: int = 0) -> None:
        self.line(x0, y0, x1, y1, dash=dash)
        ang = math.atan2(y1 - y0, x1 - x0)
        for da in (math.radians(150), math.radians(-150)):
            self.line(x1, y1, x1 + head * math.cos(ang + da), y1 + head * math.sin(ang + da))

    def wave(self, x0: float, y0: float, length: float, amp: float, periods: float) -> None:
        pts = []
        n = int(length * 3) + 2
        for i in range(n + 1):
            x = x0 + length * i / n
            pts.append((x, y0 - amp * math.sin(2 * math.pi * periods * i / n)))
        self.polyline(pts)

    # --- текст ---
    def glyph(self, name: str, x: int, y: int) -> None:
        g = GLYPHS[name]
        for gy in range(GLYPH_SIZE):
            for gx in range(GLYPH_SIZE):
                if g[gy, gx]:
                    self.set(x + gx, y + gy)

    def cells(self, cells: list[str], x: int, y: int) -> int:
        """Пишет последовательность глифов с шагом CELL; '_' — пробел. Возвращает ширину в пикселях."""
        for i, c in enumerate(cells):
            if c != "_":
                self.glyph(c, x + i * CELL, y)
        return len(cells) * CELL - 1

    def number(self, n: int, x: int, y: int) -> int:
        return self.cells(int_to_cells(n), x, y)

    def clear_box(self, x0: int, y0: int, x1: int, y1: int) -> None:
        x0, x1 = max(0, x0), min(self.w - 1, x1)
        y0, y1 = max(0, y0), min(self.h - 1, y1)
        if x0 <= x1 and y0 <= y1:
            self.a[y0:y1 + 1, x0:x1 + 1] = 0
