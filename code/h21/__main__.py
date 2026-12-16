"""
Командная строка Н-21.

  python -m h21 build   [--out DIR]                 — собрать послание (message.h21, PNG, WAV, биты, метаданные)
  python -m h21 encode  FILE.h21 [--out DIR]        — закодировать любой текст на языке Н-21
  python -m h21 decode  FILE.wav|FILE.txt [--out DIR] — расшифровать сигнал Н-21 (WAV или файл символов 0/1/_)
  python -m h21 check   [--noise P]                 — полная проверка круговой передачи (с шумом и без)
  python -m h21 alphabet                            — вывести алфавит глифов
"""

from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np

from . import channel
from .converter import (bitmap_to_image, canonical_text, compare, compile_script, decode_symbols,
                        decode_wav, encode)
from .glyphs import MEANING, NAMES, SECTION, check_alphabet
from .message import build_message_script


def cmd_build(a) -> int:
    text = build_message_script()
    res = encode(text, a.out, repeats=a.repeats)
    print(f"Послание собрано: {len(res.pages)} страниц, {len(res.stream)} символов в файле символов "
          f"({a.repeats} копии). Файлы в {a.out}:")
    for k, v in res.files.items():
        print(f"  {k:12s} {v}")
    return 0


def cmd_encode(a) -> int:
    with open(a.file, encoding="utf-8") as f:
        text = f.read()
    res = encode(text, a.out, repeats=a.repeats)
    print(f"Закодировано {len(res.pages)} страниц → {a.out}")
    return 0


def _write_decoded(res, out: str | None) -> None:
    print(f"Копий послания: {res.report.copies}; маяк: {res.report.beacon_runs[0] if res.report.beacon_runs else 'не найден'}")
    if res.report.page_lengths:
        print(f"Длина страницы: {res.report.factor_note}; выбран растр {res.report.raster[0]}×{res.report.raster[1]}")
        print(f"Расхождений между копиями (бит на страницу): {res.report.vote_disagreements}")
    for p in res.pages:
        print(f"— страница {p.number}: строк {len(p.lines)}, рисунков {len(p.figures)}, "
              f"нераспознанных ячеек {p.unknown_cells}, макс. отклонение глифа {p.max_glyph_distance}")
    if out:
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "decoded.h21"), "w", encoding="utf-8") as f:
            f.write(res.text())
        for i, bm in enumerate(res.report.pages, 1):
            bitmap_to_image(bm, 3, border=2).save(os.path.join(out, f"decoded_page_{i:02d}.png"))
        print(f"Текст и картинки записаны в {out}")
    else:
        print(res.text())


def cmd_decode(a) -> int:
    if a.file.lower().endswith(".wav"):
        res = decode_wav(a.file)
    else:
        with open(a.file, encoding="ascii") as f:
            stream = "".join(ch for ch in f.read() if ch in "01_")
        res = decode_symbols(stream)
    _write_decoded(res, a.out)
    return 0


def cmd_check(a) -> int:
    ok = True
    bad = check_alphabet()
    print(f"Алфавит: {len(NAMES)} глифов, пар ближе допустимого: {len(bad)}")
    ok &= not bad
    text = build_message_script()
    pages = compile_script(text)
    expected = canonical_text(pages)
    from .converter import render_pages
    bms = render_pages(pages)
    stream = channel.build_stream(bms, repeats=3)
    rng = np.random.default_rng(a.seed)

    # 1) без шума — поток символов
    t = time.time()
    res = decode_symbols(stream)
    d = compare(expected, res.pages)
    print(f"[1] Поток символов без шума: расхождений {len(d)} ({time.time() - t:.1f} с)")
    ok &= not d

    # 2) поток с ошибками в битах: каждая ошибка независимо с вероятностью p
    arr = np.frombuffer(stream.encode(), dtype=np.uint8).copy()
    bits = (arr == ord("0")) | (arr == ord("1"))
    flip = bits & (rng.random(arr.size) < a.noise)
    arr[flip] = np.where(arr[flip] == ord("0"), ord("1"), ord("0"))
    noisy = arr.tobytes().decode()
    res = decode_symbols(noisy)
    d = compare(expected, res.pages)
    print(f"[2] Поток с {int(flip.sum())} ошибками (p = {a.noise}): расхождений {len(d)}")
    for x in d[:10]:
        print("    ", x)
    ok &= not d

    # 3) звук: WAV одна копия без шума и три копии с шумом
    p = channel.AudioParams()
    one = channel.build_stream(bms, repeats=1)
    sig = channel.modulate(one, p)
    res = decode_symbols(channel.demodulate(sig, p))
    d = compare(expected, res.pages)
    print(f"[3] Звук, 1 копия, без шума: расхождений {len(d)}")
    ok &= not d

    sig3 = channel.modulate(stream, p)
    sigma = a.wav_noise
    noisy_sig = sig3 + rng.normal(0, sigma, sig3.size).astype(np.float32)
    snr_db = 10 * np.log10((p.amplitude ** 2 / 2) / sigma ** 2)
    dem, dem_soft = channel.demodulate_soft(noisy_sig, p)
    # ошибки считаются при наилучшем совмещении (тактовая синхронизация может начать
    # отсчёт на один символ позже — это не ошибка, а сдвиг всего потока)
    _da = np.frombuffer(dem.encode(), dtype=np.uint8)
    _sa = np.frombuffer(stream.encode(), dtype=np.uint8)
    raw_err = None
    for _sh in range(-2, 3):
        _a = _da[max(0, _sh):]
        _b = _sa[max(0, -_sh):]
        _m = min(len(_a), len(_b))
        _e = int(np.count_nonzero(_a[:_m] != _b[:_m]))
        raw_err = _e if raw_err is None else min(raw_err, _e)
    try:
        res = decode_symbols(dem, dem_soft)
        d = compare(expected, res.pages)
    except ValueError as exc:
        d = [f"декодирование не удалось: {exc}"]
    print(f"[4] Звук, 3 копии, белый шум σ = {sigma} (ОСШ {snr_db:.1f} дБ в полосе 8 кГц): "
          f"ошибочных символов после демодуляции {raw_err}, расхождений текста {len(d)}")
    for x in d[:10]:
        print("    ", x)
    ok &= not d
    print("ИТОГ:", "ВСЁ СОВПАЛО" if ok else "ЕСТЬ РАСХОЖДЕНИЯ")
    return 0 if ok else 1


def cmd_alphabet(a) -> int:
    for n in NAMES:
        print(f"{n:9s} [{SECTION[n]}] {MEANING[n]}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="h21", description="Язык Н-21: конвертер послания")
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--out", default="out")
    b.add_argument("--repeats", type=int, default=channel.REPEATS)
    b.set_defaults(fn=cmd_build)
    e = sub.add_parser("encode")
    e.add_argument("file")
    e.add_argument("--out", default="out")
    e.add_argument("--repeats", type=int, default=channel.REPEATS)
    e.set_defaults(fn=cmd_encode)
    d = sub.add_parser("decode")
    d.add_argument("file")
    d.add_argument("--out", default=None)
    d.set_defaults(fn=cmd_decode)
    c = sub.add_parser("check")
    c.add_argument("--noise", type=float, default=0.01)
    c.add_argument("--wav-noise", type=float, default=0.5)
    c.add_argument("--seed", type=int, default=21)
    c.set_defaults(fn=cmd_check)
    al = sub.add_parser("alphabet")
    al.set_defaults(fn=cmd_alphabet)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
