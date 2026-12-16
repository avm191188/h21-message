"""
Загрузка неизвестного сигнала в любом из поддерживаемых видов.

Поддерживается:
  • звук WAV (любая разрядность, моно/стерео; стерео можно трактовать как I/Q: --iq);
  • сырые I/Q-записи SDR: .cf32/.fc32/.cfile (complex64), .cs16/.sc16 (int16 I,Q),
    .cu8/.u8 (uint8 со смещением 127,5 — RTL-SDR), .cs8 (int8), .npy (любой массив numpy);
  • текст из битов «0/1» (пробелы и переводы строк игнорируются), из символов «0/1/_» (формат Н-21);
  • текст из чисел (через пробел, запятую, точку с запятой) — анализируется как числовой ряд;
  • любой другой текст — как последовательность символов;
  • любой двоичный файл — как поток битов (старший бит байта первым) и как поток байтов.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Loaded:
    kind: str                         # "samples" | "symbols" | "numbers"
    source: str
    samples: np.ndarray | None = None  # вещественный или комплексный сигнал
    sample_rate: float | None = None
    is_iq: bool = False
    center_freq: float | None = None  # центральная частота записи I/Q, Гц (если известна)
    symbols: np.ndarray | None = None  # целые 0..M-1
    alphabet: list = field(default_factory=list)   # отображение кода символа в исходный знак
    numbers: list[float] | None = None
    notes: list[str] = field(default_factory=list)
    raw_bytes: bytes | None = None


IQ_EXT = {
    ".cf32": "cf32", ".fc32": "cf32", ".cfile": "cf32", ".c64": "cf32",
    ".cs16": "cs16", ".sc16": "cs16", ".c16": "cs16",
    ".cu8": "cu8", ".u8": "cu8",
    ".cs8": "cs8", ".s8": "cs8",
}


def load_iq(path: str, fmt: str) -> np.ndarray:
    if fmt == "cf32":
        return np.fromfile(path, dtype=np.complex64)
    if fmt == "cs16":
        a = np.fromfile(path, dtype="<i2").astype(np.float32) / 32768.0
        return (a[0::2] + 1j * a[1::2]).astype(np.complex64)
    if fmt == "cu8":
        a = (np.fromfile(path, dtype=np.uint8).astype(np.float32) - 127.5) / 127.5
        return (a[0::2] + 1j * a[1::2]).astype(np.complex64)
    if fmt == "cs8":
        a = np.fromfile(path, dtype=np.int8).astype(np.float32) / 128.0
        return (a[0::2] + 1j * a[1::2]).astype(np.complex64)
    raise ValueError(f"Неизвестный формат I/Q: {fmt}")


def load_wav(path: str, as_iq: bool) -> tuple[np.ndarray, float, bool]:
    from scipy.io import wavfile
    sr, x = wavfile.read(path)
    if x.dtype == np.int16:
        x = x.astype(np.float32) / 32768.0
    elif x.dtype == np.int32:
        x = x.astype(np.float32) / 2147483648.0
    elif x.dtype == np.uint8:
        x = (x.astype(np.float32) - 128) / 128.0
    else:
        x = x.astype(np.float32)
    if x.ndim == 2:
        if as_iq and x.shape[1] >= 2:
            return (x[:, 0] + 1j * x[:, 1]).astype(np.complex64), float(sr), True
        x = x.mean(axis=1)
    return x, float(sr), False


def bytes_to_bits(b: bytes) -> np.ndarray:
    return np.unpackbits(np.frombuffer(b, dtype=np.uint8))


def classify_text(text: str) -> str:
    body = re.sub(r"\s+", "", text)
    if not body:
        return "empty"
    if set(body) <= {"0", "1"}:
        return "bits"
    if set(body) <= {"0", "1", "_"}:
        return "h21"
    tokens = [t for t in re.split(r"[\s,;]+", text.strip()) if t]
    num_re = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")
    if tokens and all(num_re.match(t) for t in tokens) and len(tokens) >= 3:
        return "numbers"
    return "chars"


def load(path: str, kind: str | None = None, sample_rate: float | None = None,
         iq_format: str | None = None, as_iq: bool = False, center_freq: float | None = None) -> Loaded:
    ext = os.path.splitext(path)[1].lower()
    if kind is None:
        if ext == ".wav":
            kind = "wav"
        elif ext in IQ_EXT or iq_format:
            kind = "iq"
        elif ext == ".npy":
            kind = "npy"
        elif ext in (".txt", ".h21sym", ".csv", ".dat_txt"):
            kind = "text"
        else:
            # пробуем прочитать как текст; если не текст — двоичный файл
            with open(path, "rb") as f:
                head = f.read(4096)
            try:
                head.decode("utf-8")
                kind = "text" if all(32 <= c < 127 or c in (9, 10, 13) for c in head) else "bin"
            except UnicodeDecodeError:
                kind = "bin"
    L = Loaded(kind="samples", source=path)
    if kind == "wav":
        x, sr, iq = load_wav(path, as_iq)
        L.samples, L.sample_rate, L.is_iq = x, sr, iq
        L.notes.append(f"WAV: {len(x)} отсчётов, {sr:g} Гц, {'I/Q' if iq else 'вещественный'}")
    elif kind == "iq":
        fmt = iq_format or IQ_EXT.get(ext)
        if fmt is None:
            raise ValueError("Укажите формат I/Q: --iq-format cf32|cs16|cu8|cs8")
        if not sample_rate:
            raise ValueError("Для I/Q-записи нужна частота дискретизации: --sr")
        L.samples, L.sample_rate, L.is_iq = load_iq(path, fmt), float(sample_rate), True
        L.notes.append(f"I/Q {fmt}: {len(L.samples)} отсчётов, {sample_rate:g} отсч./с")
    elif kind == "npy":
        a = np.load(path)
        if np.iscomplexobj(a):
            if not sample_rate:
                raise ValueError("Для I/Q-записи нужна частота дискретизации: --sr")
            L.samples, L.sample_rate, L.is_iq = a.astype(np.complex64).ravel(), float(sample_rate), True
        elif a.dtype.kind in "iu" and a.max(initial=0) < 64 and a.min(initial=0) >= 0 and not sample_rate:
            L.kind = "symbols"
            L.symbols = a.astype(np.int64).ravel()
            L.alphabet = list(range(int(L.symbols.max()) + 1))
        else:
            if not sample_rate:
                raise ValueError("Для вещественного сигнала нужна частота дискретизации: --sr")
            L.samples, L.sample_rate = a.astype(np.float32).ravel(), float(sample_rate)
    elif kind == "text":
        with open(path, encoding="utf-8", errors="replace") as f:
            text = f.read()
        tk = classify_text(text)
        if tk == "bits":
            body = re.sub(r"\s+", "", text)
            L.kind = "symbols"
            L.symbols = np.frombuffer(body.encode(), dtype=np.uint8) - ord("0")
            L.symbols = L.symbols.astype(np.int64)
            L.alphabet = ["0", "1"]
            L.notes.append(f"Текст из битов: {len(body)} бит")
            # переводы строк могут быть полезны как подсказка ширины растра
            lines = [ln for ln in text.splitlines() if ln.strip()]
            if len(lines) > 1 and len(set(len(ln.strip()) for ln in lines)) == 1:
                L.notes.append(f"Подсказка: текст разбит на строки одинаковой длины {len(lines[0].strip())}")
        elif tk == "h21":
            body = re.sub(r"\s+", "", text)
            mp = {"0": 0, "1": 1, "_": 2}
            L.kind = "symbols"
            L.symbols = np.array([mp[c] for c in body], dtype=np.int64)
            L.alphabet = ["0", "1", "_"]
            L.notes.append(f"Поток символов 0/1/_ (формат Н-21): {len(body)} символов")
        elif tk == "numbers":
            L.kind = "numbers"
            L.numbers = [float(t) for t in re.split(r"[\s,;]+", text.strip()) if t]
            L.notes.append(f"Числовой ряд: {len(L.numbers)} чисел")
        else:
            chars = sorted(set(text))
            idx = {c: i for i, c in enumerate(chars)}
            L.kind = "symbols"
            L.symbols = np.array([idx[c] for c in text], dtype=np.int64)
            L.alphabet = chars
            L.raw_bytes = text.encode("utf-8")
            L.notes.append(f"Текст: {len(text)} знаков, алфавит {len(chars)}")
    elif kind == "bin":
        with open(path, "rb") as f:
            b = f.read()
        L.kind = "symbols"
        L.symbols = bytes_to_bits(b).astype(np.int64)
        L.alphabet = ["0", "1"]
        L.raw_bytes = b
        L.notes.append(f"Двоичный файл: {len(b)} байт = {len(b) * 8} бит (старший бит первым)")
    else:
        raise ValueError(f"Неизвестный тип входа: {kind}")
    if center_freq is not None:
        L.center_freq = float(center_freq)
    return L
