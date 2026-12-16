"""
Текстовая (исходная) форма языка Н-21 и её разбор.

Формат файла .h21
-----------------
  # комментарий                 — строка игнорируется (а также всё после " #" в строке не считается комментарием:
                                   комментарий только если строка начинается с '#' и за ним идёт пробел или конец)
  PAGE                          — начать новую страницу (номер страницы ставится автоматически в строку 0)
  .                             — пустая строка текста
  FIG <имя> <N>                 — рисунок <имя> высотой N строк текста (рамка рисуется автоматически)
  <токены через пробел>         — одна строка текста на странице

Токены:
  ИМЯ_ГЛИФА                     — любой глиф из алфавита (EQ, PLUS, HYD, ...)
  ИМЯ*k                         — глиф, повторённый k раз (например DOT*5)
  _                             — пустая ячейка (пробел)
  #123                          — целое число, записывается двоичными глифами B0/B1
  0b101.011                     — двоичное число с двоичной запятой
  ~4.4818e16                    — приближённое большое число: записывается как  m TIMES 10 POW e  (m×2^e),
                                   где m — 12 значащих двоичных цифр
  ~4.4818e16/8                  — то же, но с 8 значащими двоичными цифрами
  -                             — нельзя; для отрицательных используйте глиф MINUS перед числом

Два числа подряд без разделителя запрещены: получатель не смог бы понять, где кончается одно
и начинается другое. Ставьте между ними '_' или другой глиф.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

from .glyphs import GLYPHS, DIGIT_GLYPHS

APPROX_MANTISSA_BITS = 12


@dataclass
class TextRow:
    cells: list[str]          # имена глифов или "_" (пусто)
    source: str = ""


@dataclass
class FigRow:
    name: str
    rows: int
    source: str = ""


@dataclass
class Page:
    number: int
    rows: list = field(default_factory=list)   # TextRow | FigRow
    source_line: int = 0


class ScriptError(ValueError):
    pass


def int_to_cells(n: int) -> list[str]:
    if n < 0:
        raise ScriptError("Отрицательные числа записывайте как MINUS #n")
    return ["B1" if ch == "1" else "B0" for ch in bin(n)[2:]]


def binary_literal_to_cells(lit: str) -> list[str]:
    body = lit[2:]
    if not re.fullmatch(r"[01]+(\.[01]+)?", body):
        raise ScriptError(f"Неверный двоичный литерал: {lit}")
    out = []
    for ch in body:
        out.append({"0": "B0", "1": "B1", ".": "POINT"}[ch])
    return out


def approx_decompose(value: float, mantissa_bits: int = APPROX_MANTISSA_BITS) -> tuple[int, int]:
    """value ≈ m × 2^e, где m имеет ровно mantissa_bits двоичных цифр (старший бит = 1)."""
    if value <= 0:
        raise ScriptError("Приближённое число должно быть положительным")
    e = math.floor(math.log2(value)) - (mantissa_bits - 1)
    m = round(value / (2.0 ** e))
    if m >= 2 ** mantissa_bits:      # округление дало лишний разряд
        m //= 2
        e += 1
    return int(m), int(e)


def approx_to_cells(value: float, mantissa_bits: int = APPROX_MANTISSA_BITS) -> list[str]:
    m, e = approx_decompose(value, mantissa_bits)
    cells = int_to_cells(m) + ["TIMES"] + int_to_cells(2) + ["POW"]
    if e < 0:
        cells += ["MINUS"] + int_to_cells(-e)
    else:
        cells += int_to_cells(e)
    return cells


def expand_token(tok: str) -> list[str]:
    if tok == "_":
        return ["_"]
    if tok.startswith("#"):
        try:
            return int_to_cells(int(tok[1:].replace("_", "")))
        except ValueError as exc:
            raise ScriptError(f"Неверное число: {tok}") from exc
    if tok.startswith("0b"):
        return binary_literal_to_cells(tok)
    if tok.startswith("~"):
        try:
            body = tok[1:]
            bits = APPROX_MANTISSA_BITS
            if "/" in body:
                body, b = body.split("/", 1)
                bits = int(b)
                if not 1 <= bits <= 40:
                    raise ScriptError(f"Число значащих двоичных цифр должно быть 1…40: {tok}")
            return approx_to_cells(float(body), bits)
        except ValueError as exc:
            raise ScriptError(f"Неверное приближённое число: {tok}") from exc
    m = re.fullmatch(r"([A-Z0-9_]+)\*(\d+)", tok)
    if m:
        name, k = m.group(1), int(m.group(2))
        if name not in GLYPHS:
            raise ScriptError(f"Неизвестный глиф: {name}")
        return [name] * k
    if tok in GLYPHS:
        return [tok]
    raise ScriptError(f"Неизвестный токен: {tok}")


def tokens_to_cells(tokens: list[str]) -> list[str]:
    cells: list[str] = []
    prev_numeric_token = False
    for tok in tokens:
        part = expand_token(tok)
        numeric = tok.startswith(("#", "0b", "~"))
        if numeric and prev_numeric_token and cells and cells[-1] in DIGIT_GLYPHS and part[0] in DIGIT_GLYPHS:
            raise ScriptError(f"Два числа подряд без разделителя перед токеном {tok}")
        if cells and cells[-1] in DIGIT_GLYPHS and part[0] in DIGIT_GLYPHS:
            raise ScriptError(f"Число сливается с соседним числом у токена {tok}")
        cells.extend(part)
        prev_numeric_token = numeric
    return cells


def parse_script(text: str, max_cols: int, max_rows: int) -> list[Page]:
    """Разбирает исходный текст. max_cols — ячеек в строке, max_rows — строк на странице (без строки 0)."""
    pages: list[Page] = []
    cur: Page | None = None
    used = 0
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line == "#" or line.startswith("# "):
            continue
        if line == "PAGE":
            cur = Page(number=len(pages) + 1, source_line=lineno)
            pages.append(cur)
            used = 0
            continue
        if cur is None:
            raise ScriptError(f"Строка {lineno}: текст до первой команды PAGE")
        if line == ".":
            row = TextRow(cells=[], source=line)
            need = 1
        elif line.startswith("FIG "):
            parts = line.split()
            if len(parts) != 3 or not parts[2].isdigit():
                raise ScriptError(f"Строка {lineno}: формат FIG <имя> <число строк>")
            row = FigRow(name=parts[1], rows=int(parts[2]), source=line)
            if row.rows < 2:
                raise ScriptError(f"Строка {lineno}: рисунок должен занимать не меньше 2 строк")
            need = row.rows
        else:
            try:
                cells = tokens_to_cells(line.split())
            except ScriptError as exc:
                raise ScriptError(f"Строка {lineno}: {exc}") from exc
            if len(cells) > max_cols:
                raise ScriptError(f"Строка {lineno}: {len(cells)} ячеек, а в строке помещается {max_cols}")
            row = TextRow(cells=cells, source=line)
            need = 1
        if used + need > max_rows:
            raise ScriptError(f"Строка {lineno}: страница {cur.number} переполнена ({used + need} > {max_rows} строк)")
        cur.rows.append(row)
        used += need
    if not pages:
        raise ScriptError("В послании нет ни одной страницы (команда PAGE)")
    return pages


# ---------------------------------------------------------------------------
# Обратное преобразование: ячейки → канонический текст
# ---------------------------------------------------------------------------

def cells_to_tokens(cells: list[str]) -> list[str]:
    """Склеивает подряд идущие цифровые глифы в числа (#n или 0b...)."""
    out: list[str] = []
    i = 0
    while i < len(cells):
        c = cells[i]
        if c in DIGIT_GLYPHS:
            j = i
            while j < len(cells) and cells[j] in DIGIT_GLYPHS:
                j += 1
            digits = "".join({"B0": "0", "B1": "1", "POINT": "."}[x] for x in cells[i:j])
            if "." in digits or digits.startswith("0") and len(digits) > 1:
                out.append("0b" + digits)
            else:
                out.append("#" + str(int(digits, 2)))
            i = j
        else:
            out.append(c)
            i += 1
    # убрать хвостовые пробелы
    while out and out[-1] == "_":
        out.pop()
    return out


def canonical_row(cells: list[str]) -> str:
    toks = cells_to_tokens(cells)
    return " ".join(toks) if toks else "."
