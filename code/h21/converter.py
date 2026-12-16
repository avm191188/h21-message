"""
Конвертер Н-21: текст послания ⇄ страницы ⇄ поток символов ⇄ звук (WAV).

Прямой путь:   .h21 → разбор → вёрстка страниц → поток символов (маяк, страницы, повторы) → WAV / PNG / TXT
Обратный путь: WAV → демодуляция → поток → блоки → голосование копий → факторизация длины →
               растр → распознавание глифов и рисунков → канонический текст .h21
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass

import numpy as np
from PIL import Image

from . import channel
from .glyphs import GLYPHS, MEANING, NAMES, SECTION, CELL
from .layout import CONTENT_ROWS, COLS, MARGIN as MARGIN_PX, PAGE_H, PAGE_W, decode_page, render_page, DecodedPage
from .script import FigRow, Page, TextRow, canonical_row, parse_script


# ---------------------------------------------------------------------------
# Прямой путь
# ---------------------------------------------------------------------------

def compile_script(text: str) -> list[Page]:
    return parse_script(text, max_cols=COLS, max_rows=CONTENT_ROWS)


def render_pages(pages: list[Page]) -> list[np.ndarray]:
    return [render_page(p) for p in pages]


def canonical_text(pages: list[Page]) -> list[list[str]]:
    """Канонический вид каждой страницы — то, что должен вернуть декодер."""
    out = []
    for p in pages:
        lines = []
        for item in p.rows:
            if isinstance(item, TextRow):
                lines.append(canonical_row(item.cells))
            else:
                lines.append(f"FIG {item.name} {item.rows}")
        while lines and lines[-1] == ".":
            lines.pop()
        out.append(lines)
    return out


def bitmap_to_image(bm: np.ndarray, scale: int = 1, border: int = 0) -> Image.Image:
    img = np.where(bm > 0, 0, 255).astype(np.uint8)     # 1 = чёрный пиксель на белом
    if border:
        img = np.pad(img, border, constant_values=200)
    im = Image.fromarray(img, mode="L")
    if scale != 1:
        im = im.resize((im.width * scale, im.height * scale), Image.NEAREST)
    return im


def contact_sheet(bitmaps: list[np.ndarray], cols: int = 3, scale: int = 2, pad: int = 12) -> Image.Image:
    rows = (len(bitmaps) + cols - 1) // cols
    h, w = bitmaps[0].shape
    W = cols * (w * scale + pad) + pad
    H = rows * (h * scale + pad) + pad
    sheet = Image.new("L", (W, H), 160)
    for i, bm in enumerate(bitmaps):
        r, c = divmod(i, cols)
        sheet.paste(bitmap_to_image(bm, scale), (pad + c * (w * scale + pad), pad + r * (h * scale + pad)))
    return sheet


def alphabet_sheet(scale: int = 10) -> Image.Image:
    from PIL import ImageDraw, ImageFont
    cols = 4
    cell_w, cell_h = 360, 70
    rows = (len(NAMES) + cols - 1) // cols
    im = Image.new("L", (cols * cell_w, rows * cell_h), 255)
    dr = ImageDraw.Draw(im)
    try:
        font = ImageFont.truetype("DejaVuSans.ttf", 13)
        font_b = ImageFont.truetype("DejaVuSans-Bold.ttf", 14)
    except OSError:
        font = font_b = ImageFont.load_default()
    for i, name in enumerate(NAMES):
        r, c = divmod(i, cols)
        x, y = c * cell_w + 8, r * cell_h + 8
        g = bitmap_to_image(GLYPHS[name], scale, border=1)
        im.paste(g, (x, y))
        dr.text((x + 66, y + 2), name, fill=0, font=font_b)
        text = MEANING[name]
        words, line, lines = text.split(), "", []
        for wd in words:
            if len(line) + len(wd) + 1 > 34:
                lines.append(line)
                line = wd
            else:
                line = (line + " " + wd).strip()
        lines.append(line)
        for k, ln in enumerate(lines[:3]):
            dr.text((x + 66, y + 20 + k * 14), ln, fill=60, font=font)
    return im


@dataclass
class EncodeResult:
    pages: list[Page]
    bitmaps: list[np.ndarray]
    stream: str
    files: dict[str, str]


def encode(script_text: str, out_dir: str, repeats: int = channel.REPEATS,
           audio: channel.AudioParams | None = None, wav_repeats: int = 1, png_scale: int = 3) -> EncodeResult:
    os.makedirs(out_dir, exist_ok=True)
    pages = compile_script(script_text)
    bitmaps = render_pages(pages)
    stream = channel.build_stream(bitmaps, repeats=repeats)
    files: dict[str, str] = {}

    with open(os.path.join(out_dir, "message.h21"), "w", encoding="utf-8") as f:
        f.write(script_text)
    files["source"] = "message.h21"

    with open(os.path.join(out_dir, "message_symbols.txt"), "w", encoding="ascii") as f:
        f.write(stream)
    files["symbols"] = "message_symbols.txt"

    # одна копия без повторов — компактно, по странице в строке (для чтения человеком)
    with open(os.path.join(out_dir, "message_pages_bits.txt"), "w", encoding="utf-8") as f:
        f.write(f"# Н-21: {len(bitmaps)} страниц, каждая {PAGE_W}×{PAGE_H} = {PAGE_W * PAGE_H} бит, построчно\n")
        f.write("# маяк: " + channel.beacon() + "\n")
        for i, bm in enumerate(bitmaps, 1):
            f.write(f"# страница {i}\n")
            for row in bm:
                f.write("".join("1" if v else "0" for v in row) + "\n")
    files["pages_bits"] = "message_pages_bits.txt"

    img_dir = os.path.join(out_dir, "pages")
    os.makedirs(img_dir, exist_ok=True)
    for i, bm in enumerate(bitmaps, 1):
        bitmap_to_image(bm, 1).save(os.path.join(img_dir, f"page_{i:02d}_raw.png"))
        bitmap_to_image(bm, png_scale, border=2).save(os.path.join(img_dir, f"page_{i:02d}.png"))
    contact_sheet(bitmaps).save(os.path.join(out_dir, "message_all_pages.png"))
    alphabet_sheet().save(os.path.join(out_dir, "alphabet.png"))
    files["pages_png"] = "pages/"
    files["sheet_png"] = "message_all_pages.png"
    files["alphabet_png"] = "alphabet.png"

    audio = audio or channel.AudioParams()
    wav_stream = channel.build_stream(bitmaps, repeats=wav_repeats)
    sig = channel.modulate(wav_stream, audio)
    channel.write_wav(os.path.join(out_dir, "message.wav"), sig, audio.sample_rate)
    files["wav"] = "message.wav"

    phys = channel.physical_layer_description()
    total_symbols = len(stream)
    from . import constants as K
    meta = {
        "language": "H-21",
        "pages": len(bitmaps),
        "page_size": [PAGE_W, PAGE_H],
        "bits_per_page": PAGE_W * PAGE_H,
        "repeats_in_symbol_file": repeats,
        "symbols_total": total_symbols,
        "radio_transmission_time_hours": total_symbols * K.T_BIT / 3600.0,
        "physical_layer": phys,
        "wav_audio_model": {
            "sample_rate": audio.sample_rate, "bit_rate": audio.bit_rate,
            "f0_hz": audio.f0, "f1_hz": audio.f1, "repeats": wav_repeats,
            "duration_s": len(wav_stream) / audio.bit_rate,
            "note": "Звуковая модель сигнала с ускоренной скоростью; реальные параметры — в physical_layer.",
        },
    }
    with open(os.path.join(out_dir, "message_meta.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, ensure_ascii=False, indent=2)
    files["meta"] = "message_meta.json"
    return EncodeResult(pages, bitmaps, stream, files)


# ---------------------------------------------------------------------------
# Обратный путь
# ---------------------------------------------------------------------------

@dataclass
class DecodeResult:
    report: channel.StreamReport
    pages: list[DecodedPage]

    def text(self) -> str:
        out = []
        for p in self.pages:
            out.append("PAGE")
            out.extend(p.lines)
        return "\n".join(out) + "\n"


def margin_ones(bm: np.ndarray) -> int:
    """Сколько горящих пикселей на полях страницы (по правилам Н-21 поля пусты)."""
    return int(bm[:, 0].sum() + bm[:, -1].sum() + bm[0, :].sum() + bm[-1, :].sum())


def grid_gap_ones(bm: np.ndarray) -> int:
    """Сколько горящих пикселей на разделительных линиях сетки (x ≡ 0 и y ≡ 0 по модулю 6).
    В строках текста эти линии пусты по построению, рамки рисунков на них не попадают."""
    return int(bm[:, ::CELL].sum() + bm[::CELL, :].sum())


def sync_page(ext: np.ndarray, pad: int) -> tuple[np.ndarray, int]:
    """Окончательная синхронизация страницы: из блока с запасом выбирается сдвиг,
    при котором поля страницы и разделительные линии сетки ячеек 6×6 максимально пусты."""
    L = PAGE_W * PAGE_H
    cands = []
    for d in range(-pad, pad + 1):
        bm = ext[pad + d: pad + d + L].reshape(PAGE_H, PAGE_W)
        cands.append((d, bm, grid_gap_ones(bm)))
    # 1) фаза сетки (сдвиг по модулю 6) — по пустоте разделительных линий
    by_res: dict[int, int] = {}
    for d, _, g in cands:
        r = d % CELL
        by_res[r] = min(by_res.get(r, 10 ** 9), g)
    r_best = min(by_res, key=by_res.get)
    # 2) сдвиг на целое число ячеек — по пустым полям и по номеру страницы в первой ячейке
    best = None
    for d, bm, g in cands:
        if d % CELL != r_best:
            continue
        x, y = MARGIN_PX, MARGIN_PX
        first_cell_empty = not bm[y:y + 5, x:x + 5].any()
        score = margin_ones(bm) * 4 + (200 if first_cell_empty else 0) + abs(d)
        if best is None or score < best[0]:
            best = (score, d, bm)
    return best[2], best[1]


def decode_symbols(stream: str, soft=None) -> DecodeResult:
    rep = channel.decode_stream(stream, soft)
    if rep.block_length and rep.block_length != PAGE_W * PAGE_H:
        raise ValueError(f"Длина блока {rep.factor_note} — это не страница Н-21 ({PAGE_W}×{PAGE_H}). "
                         f"Используйте анализатор неизвестных сигналов (python -m h21.analyzer).")
    pages = []
    synced = []
    for ext in rep.pages_ext:
        bm, shift = sync_page(ext, rep.sync_pad)
        synced.append(bm)
        pages.append(decode_page(bm))
    rep.pages = synced
    return DecodeResult(rep, pages)


def decode_wav(path: str, audio: channel.AudioParams | None = None) -> DecodeResult:
    x, sr = channel.read_wav(path)
    audio = audio or channel.AudioParams()
    if sr != audio.sample_rate:
        raise ValueError(f"Частота дискретизации {sr} ≠ {audio.sample_rate}")
    stream, soft = channel.demodulate_soft(x, audio)
    return decode_symbols(stream, soft)


def compare(expected: list[list[str]], decoded: list[DecodedPage]) -> list[str]:
    """Список расхождений между ожидаемым и декодированным текстом (пусто — полное совпадение)."""
    diffs = []
    if len(expected) != len(decoded):
        diffs.append(f"число страниц: ожидалось {len(expected)}, получено {len(decoded)}")
    for i, (e, d) in enumerate(zip(expected, decoded), 1):
        if d.number != i:
            diffs.append(f"стр. {i}: номер страницы прочитан как {d.number}")
        for j in range(max(len(e), len(d.lines))):
            a = e[j] if j < len(e) else "<нет>"
            b = d.lines[j] if j < len(d.lines) else "<нет>"
            if a != b:
                diffs.append(f"стр. {i}, строка {j + 1}: ожидалось «{a}», прочитано «{b}»")
    return diffs
