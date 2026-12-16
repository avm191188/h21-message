"""
Вёрстка страниц Н-21 и обратное чтение страницы.

Страница — растр PAGE_W × PAGE_H, оба числа простые (271 и 181), так что длина страницы
в битах 49 051 = 181 × 271 раскладывается на множители единственным образом.

Сетка: отступ 1 пиксель, ячейка 6×6, 45 столбцов × 30 строк.
Строка 0 — номер страницы. Строки 1–29 — текст и рисунки.
Рисунок занимает целое число строк и обведён рамкой; верхняя и нижняя стороны рамки —
единственные места на странице, где пиксели x = 1…269 горят подряд, что и позволяет
отличить рисунок от строк текста (в строках текста между ячейками всегда есть пустые столбцы).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .glyphs import CELL, GLYPH_SIZE, recognize
from .raster import Canvas
from .script import FigRow, Page, TextRow, canonical_row, int_to_cells
from .figures import FIGURES

PAGE_W = 271
PAGE_H = 181
MARGIN = 1
COLS = (PAGE_W - 2 * MARGIN + 1) // CELL      # 45
ROWS = (PAGE_H - 2 * MARGIN + 1) // CELL      # 30
CONTENT_ROWS = ROWS - 1                       # 29
FRAME_X0 = MARGIN
FRAME_X1 = MARGIN + COLS * CELL - 2           # 269

assert COLS == 45 and ROWS == 30 and FRAME_X1 == 269


def cell_origin(col: int, row: int) -> tuple[int, int]:
    return MARGIN + col * CELL, MARGIN + row * CELL


def fig_box(row: int, nrows: int) -> tuple[int, int, int, int]:
    """Пиксельные границы рамки рисунка (включительно)."""
    y0 = MARGIN + row * CELL
    y1 = MARGIN + (row + nrows) * CELL - 2
    return FRAME_X0, y0, FRAME_X1, y1


def render_figure(name: str, nrows: int) -> np.ndarray:
    """Растр рисунка вместе с рамкой: высота 6·nrows − 1, ширина FRAME_X1 − FRAME_X0 + 1."""
    if name not in FIGURES:
        raise KeyError(f"Неизвестный рисунок: {name}. Доступны: {', '.join(FIGURES)}")
    x0, y0, x1, y1 = fig_box(0, nrows)
    fw, fh = x1 - x0 + 1, y1 - y0 + 1
    inner_w, inner_h = fw - 4, fh - 4           # рамка 1 пиксель + 1 пиксель зазора с каждой стороны
    inner = FIGURES[name](inner_w, inner_h).a
    out = np.zeros((fh, fw), dtype=np.uint8)
    out[0, :] = 1
    out[-1, :] = 1
    out[:, 0] = 1
    out[:, -1] = 1
    out[2:2 + inner_h, 2:2 + inner_w] = inner[:inner_h, :inner_w]
    return out


def render_page(page: Page) -> np.ndarray:
    cv = Canvas(PAGE_W, PAGE_H)
    x, y = cell_origin(0, 0)
    cv.cells(int_to_cells(page.number), x, y)
    row = 1
    for item in page.rows:
        if isinstance(item, TextRow):
            x, y = cell_origin(0, row)
            cv.cells(item.cells, x, y)
            row += 1
        elif isinstance(item, FigRow):
            fx0, fy0, fx1, fy1 = fig_box(row, item.rows)
            cv.a[fy0:fy1 + 1, fx0:fx1 + 1] = render_figure(item.name, item.rows)
            row += item.rows
        else:  # pragma: no cover
            raise TypeError(item)
    return cv.a


# ---------------------------------------------------------------------------
# Чтение страницы
# ---------------------------------------------------------------------------

@dataclass
class DecodedPage:
    number: int | None
    lines: list[str] = field(default_factory=list)     # канонический текст (как в .h21)
    figures: list[tuple[int, int, np.ndarray, str | None]] = field(default_factory=list)  # (строка, высота, растр, имя)
    max_glyph_distance: int = 0
    unknown_cells: int = 0


FRAME_FILL = 0.95     # доля горящих пикселей, при которой строка считается стороной рамки
                      # (в строках текста доля не превышает 45·5/269 ≈ 0,84 — между ячейками есть пустые столбцы)


def _row_fill(bm: np.ndarray, y: int) -> float:
    return float(np.mean(bm[y, FRAME_X0:FRAME_X1 + 1])) if 0 <= y < bm.shape[0] else 0.0


def _is_frame_line(bm: np.ndarray, y: int) -> bool:
    return _row_fill(bm, y) >= FRAME_FILL


def _read_cells(bm: np.ndarray, row: int, stats: DecodedPage, threshold: int) -> list[str]:
    cells = []
    for col in range(COLS):
        x, y = cell_origin(col, row)
        patch = bm[y:y + GLYPH_SIZE, x:x + GLYPH_SIZE]
        name, d = recognize(patch)
        if name is not None and d > threshold:
            stats.unknown_cells += 1
            cells.append("_")       # не распознано — отмечаем как пробел и считаем
            continue
        stats.max_glyph_distance = max(stats.max_glyph_distance, d)
        cells.append(name if name is not None else "_")
    return cells


def match_figure(fig: np.ndarray, nrows: int) -> tuple[str | None, int]:
    """Сравнивает растр рисунка с эталонами библиотеки (служит для проверки круговой передачи)."""
    best, best_d = None, None
    for name in FIGURES:
        try:
            ref = render_figure(name, nrows)
        except Exception:
            continue
        if ref.shape != fig.shape:
            continue
        d = int(np.count_nonzero(ref != fig))
        if best_d is None or d < best_d:
            best, best_d = name, d
    return best, (best_d if best_d is not None else -1)


def decode_page(bm: np.ndarray, glyph_threshold: int = 2, figure_tolerance: float = 0.02) -> DecodedPage:
    if bm.shape != (PAGE_H, PAGE_W):
        raise ValueError(f"Ожидалась страница {PAGE_H}×{PAGE_W}, получено {bm.shape}")
    res = DecodedPage(number=None)
    head = _read_cells(bm, 0, res, glyph_threshold)
    toks = canonical_row(head).split()
    if toks and toks[0].startswith("#"):
        res.number = int(toks[0][1:])
    row = 1
    while row < ROWS:
        _, y = cell_origin(0, row)
        if _is_frame_line(bm, y):
            # ищем нижнюю сторону рамки: строка y1 = MARGIN + (row+n)*CELL - 2
            n = None
            for k in range(2, ROWS - row + 1):
                y1 = MARGIN + (row + k) * CELL - 2
                if _is_frame_line(bm, y1) and (y1 + 1 >= PAGE_H or _row_fill(bm, y1 + 1) <= 0.1):
                    n = k
                    break
            if n is None:
                raise ValueError(f"Рамка рисунка в строке {row} не закрыта")
            x0, y0, x1, y1 = fig_box(row, n)
            fig = bm[y0:y1 + 1, x0:x1 + 1].copy()
            name, d = match_figure(fig, n)
            if name is not None and d <= figure_tolerance * fig.size:
                res.lines.append(f"FIG {name} {n}")
            else:
                name = None
                res.lines.append(f"FIG ? {n}")
            res.figures.append((row, n, fig, name))
            row += n
        else:
            cells = _read_cells(bm, row, res, glyph_threshold)
            res.lines.append(canonical_row(cells))
            row += 1
    # убрать хвостовые пустые строки страницы
    while res.lines and res.lines[-1] == ".":
        res.lines.pop()
    return res
