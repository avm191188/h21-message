"""
Генератор тестовых сигналов для проверки дешифратора.

Каждый сигнал создаётся с известным содержимым (оно записывается в expected.json),
чтобы проверка дешифратора была настоящей: дешифратор не получает никаких подсказок,
кроме самого файла (и частоты дискретизации для сырых I/Q — она всегда известна приёмнику).
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from h21 import channel  # noqa: E402
from h21.analyzer.patterns import frac_bits  # noqa: E402
from h21.converter import compile_script, render_pages  # noqa: E402

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]


def bits_of(s: str) -> np.ndarray:
    return np.array([int(c) for c in s], dtype=np.int64)


def small_raster(w: int, h: int) -> np.ndarray:
    """Картинка: рамка, круг (звезда), три точки (планеты) и человечек — без текста."""
    a = np.zeros((h, w), dtype=np.int64)
    a[0, :] = a[-1, :] = 1
    a[:, 0] = a[:, -1] = 1
    cy, cx, r = h // 3, w // 4, min(w, h) // 6
    yy, xx = np.mgrid[0:h, 0:w]
    a[np.abs(np.hypot(yy - cy, xx - cx) - r) < 0.7] = 1
    for k in range(3):
        a[cy, cx + r + 4 + 4 * k] = 1
    # человечек
    px = 3 * w // 4
    a[h // 2:h // 2 + 3, px - 1:px + 2] = 1
    a[h // 2 + 3:h - 6, px] = 1
    for d in range(4):
        a[h // 2 + 5 + d, px - 1 - d] = 1
        a[h // 2 + 5 + d, px + 1 + d] = 1
        a[h - 6 + d if h - 6 + d < h - 1 else h - 2, px - d] = 1
        a[h - 6 + d if h - 6 + d < h - 1 else h - 2, px + d] = 1
    return a


def ook_iq(bits: np.ndarray, sr: float, baud: float, f_off: float, drift: float, snr_db: float, rng) -> np.ndarray:
    spb = int(sr / baud)
    env = np.repeat(bits.astype(np.float32), spb)
    t = np.arange(env.size) / sr
    carrier = np.exp(2j * np.pi * (f_off * t + 0.5 * drift * t * t))
    s = env * carrier
    p_sig = 1.0
    sigma = math.sqrt(p_sig / (10 ** (snr_db / 10)) / 2)
    n = rng.normal(0, sigma, s.size) + 1j * rng.normal(0, sigma, s.size)
    return (s + n).astype(np.complex64)


def dbpsk_iq(bits: np.ndarray, sr: float, baud: float, f_off: float, snr_db: float, rng) -> np.ndarray:
    """Дифференциальная BPSK: 1 — смена фазы на π, 0 — фаза сохраняется. Фронты сглажены (приподнятый косинус)."""
    spb = int(sr / baud)
    ph = np.cumsum(bits) % 2
    sym = np.where(ph == 1, -1.0, 1.0)
    x = np.repeat(sym, spb)
    k = np.hanning(spb // 2)
    k /= k.sum()
    x = np.convolve(x, k, mode="same")
    t = np.arange(x.size) / sr
    s = x * np.exp(2j * np.pi * f_off * t)
    sigma = math.sqrt(1.0 / (10 ** (snr_db / 10)) / 2)
    n = rng.normal(0, sigma, s.size) + 1j * rng.normal(0, sigma, s.size)
    return (s + n).astype(np.complex64)


def mfsk_audio(symbols: np.ndarray, sr: int, baud: float, freqs: list[float], snr_db: float, rng) -> np.ndarray:
    spb = int(sr / baud)
    out = np.zeros(symbols.size * spb, dtype=np.float64)
    phase = 0.0
    t = np.arange(spb)
    for i, s in enumerate(symbols):
        w = 2 * np.pi * freqs[s] / sr
        out[i * spb:(i + 1) * spb] = np.sin(phase + w * t)
        phase = (phase + w * spb) % (2 * np.pi)
    sigma = math.sqrt(0.5 / (10 ** (snr_db / 10)))
    return 0.4 * (out + rng.normal(0, sigma, out.size))


def main(out: str, seed: int = 2026) -> None:
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(seed)
    expected = {}

    # 1. Короткое послание Н-21 (2 страницы), звук с шумом — должно расшифроваться полностью
    script = """PAGE
DOT*3 EQ #3
#2 PLUS #3 EQ #5 _ YES
#2 PLUS #2 EQ #5 _ NO
FIG hydrogen 12
PAGE
YOU SIGNAL ARROW EARTH Q
WE HELP YOU _ YES
"""
    pages = compile_script(script)
    bms = render_pages(pages)
    stream = channel.build_stream(bms, repeats=3)
    p = channel.AudioParams()
    sig = channel.modulate(stream, p)
    sig = sig + rng.normal(0, 0.3, sig.size).astype(np.float32)
    channel.write_wav(os.path.join(out, "t1_h21_reply.wav"), sig * 0.8, p.sample_rate)
    with open(os.path.join(out, "t1_h21_reply.expected.h21"), "w", encoding="utf-8") as f:
        f.write(script)
    expected["t1_h21_reply.wav"] = "Ответ на языке Н-21 (2 страницы), FSK с паузами, белый шум"

    # 2. OOK, сырые I/Q cf32: маяк из простых чисел + растр 41×59 (оба простые), дрейф частоты
    beacon = []
    for q in PRIMES:
        beacon += [1] * q + [0]
    img = small_raster(41, 59)
    payload = img.reshape(-1)
    gap = np.zeros(120, np.int64)   # паузы заметно длиннее любой серии нулей внутри картинки
    seq = np.concatenate([gap, np.array(beacon), gap, payload, gap, payload, gap])
    iq = ook_iq(seq, sr=48_000, baud=200, f_off=9_300.0, drift=2.5, snr_db=12, rng=rng)
    iq.tofile(os.path.join(out, "t2_ook_primes_raster.cf32"))
    expected["t2_ook_primes_raster.cf32"] = {"sr": 48000, "content": "OOK 200 бод, маяк из простых чисел 2…31, затем дважды "
                                                                    "растр 41×59 (2419 = 41×59), дрейф 2,5 Гц/с, ОСШ 12 дБ"}

    # 3. DBPSK, I/Q cs16: текст ASCII c числом π
    text = ("CALLING EARTH. WE RECEIVED YOUR SIGNAL. PI = 3.14159265358979 . "
            "PRIMES 2 3 5 7 11 13 17 19 23 . WE WILL HELP. ") * 3
    bits = np.unpackbits(np.frombuffer(text.encode("ascii"), dtype=np.uint8)).astype(np.int64)
    bits = np.concatenate([np.zeros(64, np.int64), bits, np.zeros(16, np.int64)])
    iq = dbpsk_iq(bits, sr=48_000, baud=1_200, f_off=-6_000.0, snr_db=15, rng=rng)
    a = np.empty(iq.size * 2, dtype="<i2")
    sc = 0.3 / np.max(np.abs(iq))
    a[0::2] = np.clip(iq.real * sc * 32767, -32767, 32767)
    a[1::2] = np.clip(iq.imag * sc * 32767, -32767, 32767)
    a.tofile(os.path.join(out, "t3_dbpsk_text.cs16"))
    expected["t3_dbpsk_text.cs16"] = {"sr": 48000, "content": "DBPSK 1200 бод, ASCII-текст: " + text[:80] + "…"}

    # 4. 4-FSK звук: числа Фибоначчи 16-битными словами (по 2 бита на символ)
    fib = [1, 1]
    while len(fib) < 24:
        fib.append(fib[-1] + fib[-2])
    wbits = "".join(format(v, "016b") for v in fib)
    sy = np.array([int(wbits[i:i + 2], 2) for i in range(0, len(wbits), 2)], dtype=np.int64)
    audio = mfsk_audio(sy, sr=8_000, baud=100, freqs=[1200, 1500, 1800, 2100], snr_db=15, rng=rng)
    channel.write_wav(os.path.join(out, "t4_4fsk_fibonacci.wav"), audio.astype(np.float32), 8_000)
    expected["t4_4fsk_fibonacci.wav"] = "4-FSK 100 бод, 24 числа Фибоначчи по 16 бит (2 бита на символ)"

    # 5. Двоичный файл: растр 41×59 без заголовка, 2419 бит дополнены нулями до целого байта
    bits5 = small_raster(41, 59).reshape(-1)
    pad = (-bits5.size) % 8
    by = np.packbits(np.concatenate([bits5, np.zeros(pad, np.int64)]).astype(np.uint8)).tobytes()
    with open(os.path.join(out, "t5_raster.bin"), "wb") as f:
        f.write(by)
    expected["t5_raster.bin"] = "Растр 41×59 (2419 бит) + 5 нулей дополнения"

    # 6. Текст из битов: «предложения» в унарной записи a + b = c, разделённые 0000000,
    #    затем 52 бита дробной части π
    sentences = []
    for a_ in range(1, 8):
        for b_ in range(1, 5):
            s = "1" * a_ + "0" + "1" * b_ + "0" + "1" * (a_ + b_)
            sentences.append(s)
    body = "0000000".join(sentences) + "0000000" + frac_bits(math.pi, 52) + "0000000"
    with open(os.path.join(out, "t6_unary_math_pi.txt"), "w") as f:
        f.write(body)
    expected["t6_unary_math_pi.txt"] = "28 «предложений» a+b=c в унарной записи (разделитель 0000000) и 52 бита дробной части π"

    # 7. Чистый шум (контроль: значимых закономерностей быть не должно)
    noise = rng.normal(0, 0.3, 8_000 * 20).astype(np.float32)
    channel.write_wav(os.path.join(out, "t7_noise.wav"), noise, 8_000)
    expected["t7_noise.wav"] = "Белый шум, 20 с (отрицательный контроль)"

    # 8. Числовые ряды
    with open(os.path.join(out, "t8_numbers.txt"), "w") as f:
        f.write("2 3 5 7 11 13 17 19 23 29 31 37 41 43 47\n")
    expected["t8_numbers.txt"] = "Простые числа 2…47"
    with open(os.path.join(out, "t9_numbers.txt"), "w") as f:
        f.write("1836.15267343, 137.035999, 3.14159265, 1420.405751768\n")
    expected["t9_numbers.txt"] = "Константы: mp/me, 1/α, π, частота водорода в МГц"

    # 10. Случайные байты (контроль)
    with open(os.path.join(out, "t10_random.bin"), "wb") as f:
        f.write(rng.integers(0, 256, 4096, dtype=np.uint8).tobytes())
    expected["t10_random.bin"] = "4096 случайных байт (отрицательный контроль)"

    with open(os.path.join(out, "expected.json"), "w", encoding="utf-8") as f:
        json.dump(expected, f, ensure_ascii=False, indent=2)
    print("Тестовые сигналы записаны в", out)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "test_signals",
         int(sys.argv[2]) if len(sys.argv) > 2 else 2026)
