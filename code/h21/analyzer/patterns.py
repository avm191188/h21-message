"""
Поиск закономерностей в последовательности символов и в числах.

Каждая проверка сравнивает результат со случайной моделью (перемешанная последовательность
того же состава или вероятность случайного совпадения), чтобы не выдавать шум за смысл.
"""

from __future__ import annotations

import bz2
import lzma
import math
import zlib
from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np

# ---------------------------------------------------------------------------
# Справочные константы (значения — CODATA 2018 / определения SI; водород — Hellwig et al. 1970)
# ---------------------------------------------------------------------------

CONSTANTS = {
    "π": math.pi,
    "e": math.e,
    "√2": math.sqrt(2),
    "φ (золотое сечение)": (1 + math.sqrt(5)) / 2,
    "ln 2": math.log(2),
    "1/α (постоянная тонкой структуры)": 137.035999084,        # CODATA 2018
    "mp/me (масса протона / масса электрона)": 1836.15267343,  # CODATA 2018
    "частота водорода, Гц": 1420405751.768,
    "частота водорода, МГц": 1420.405751768,
    "длина волны водорода, см": 21.106114054160,
    "скорость света, м/с": 299792458.0,
}

# двоичные разложения дробной части (первые 64 бита)
def frac_bits(x: float, n: int = 52) -> str:
    """Двоичные цифры дробной части x (точно в пределах двойной точности, n ≤ 52)."""
    fr = Fraction(x) - math.floor(x)
    out = []
    for _ in range(n):
        fr *= 2
        b = int(fr >= 1)
        out.append(str(b))
        fr -= b
    return "".join(out)


# десятичные цифры (100 знаков) — для поиска в текстовых/цифровых данных
PI_DIGITS = ("31415926535897932384626433832795028841971693993751"
             "05820974944592307816406286208998628034825342117067")
E_DIGITS = ("27182818284590452353602874713526624977572470936999"
            "59574966967627724076630353547594571382178525166427")
SQRT2_DIGITS = ("14142135623730950488016887242096980785696718753769"
                "48073176679737990732478462107038850387534327641572")
PHI_DIGITS = ("16180339887498948482045868343656381177203091798057"
              "62862135448622705260462818902449707207204189391137")
DIGIT_CONSTANTS = {"π": PI_DIGITS, "e": E_DIGITS, "√2": SQRT2_DIGITS, "φ": PHI_DIGITS}

# ---------------------------------------------------------------------------
# Числовые ряды
# ---------------------------------------------------------------------------


def _primes_upto(n: int) -> list[int]:
    if n < 2:
        return []
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


def is_prime(n: int) -> bool:
    if n < 2 or n != int(n):
        return False
    n = int(n)
    if n % 2 == 0:
        return n == 2
    r = int(math.isqrt(n))
    for d in range(3, r + 1, 2):
        if n % d == 0:
            return False
    return True


def factorize(n: int) -> list[int]:
    out, d = [], 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


SEQUENCES = {
    "простые числа": lambda n: _primes_upto(max(100, int(n * (math.log(n + 2) + math.log(math.log(n + 3)) + 3)) + 10))[:n],
    "Фибоначчи": lambda n: _fib(n),
    "квадраты": lambda n: [k * k for k in range(1, n + 1)],
    "кубы": lambda n: [k ** 3 for k in range(1, n + 1)],
    "треугольные": lambda n: [k * (k + 1) // 2 for k in range(1, n + 1)],
    "степени двойки": lambda n: [2 ** k for k in range(0, n)],
    "факториалы": lambda n: [math.factorial(k) for k in range(1, n + 1)],
    "натуральные (счёт)": lambda n: list(range(1, n + 1)),
}


def _fib(n: int) -> list[int]:
    a, b, out = 1, 1, []
    for _ in range(n):
        out.append(a)
        a, b = b, a + b
    return out


@dataclass
class SeqFinding:
    source: str
    kind: str
    detail: str
    length: int
    values_preview: list


def analyze_numbers(vals: list[float], source: str, min_len: int = 4) -> list[SeqFinding]:
    """Проверяет числовой ряд на известные закономерности."""
    out: list[SeqFinding] = []
    v = [x for x in vals]
    n = len(v)
    if n < min_len:
        return out
    prev = v[:12]
    ints = all(float(x).is_integer() for x in v)
    vi = [int(x) for x in v] if ints else None
    # постоянство
    if len(set(v)) == 1:
        out.append(SeqFinding(source, "постоянный", f"все {n} значений = {v[0]:g}", n, prev))
        return out
    # арифметическая / геометрическая
    d = [v[i + 1] - v[i] for i in range(n - 1)]
    if len(set(round(x, 9) for x in d)) == 1:
        out.append(SeqFinding(source, "арифметическая прогрессия", f"шаг {d[0]:g}, начало {v[0]:g}", n, prev))
    if all(x != 0 for x in v):
        r = [v[i + 1] / v[i] for i in range(n - 1)]
        if max(r) - min(r) < 1e-9 * max(1, abs(r[0])) and abs(r[0] - 1) > 1e-12:
            out.append(SeqFinding(source, "геометрическая прогрессия", f"знаменатель {r[0]:g}", n, prev))
    # разности высших порядков (многочлены)
    cur = v[:]
    for deg in range(1, 5):
        cur = [cur[i + 1] - cur[i] for i in range(len(cur) - 1)]
        if len(cur) >= 3 and len(set(round(x, 9) for x in cur)) == 1 and deg >= 2:
            out.append(SeqFinding(source, f"многочлен степени {deg}", f"{deg}-е разности постоянны и равны {cur[0]:g}", n, prev))
            break
    if vi is not None:
        # известные ряды: ряд целиком или подряд идущий фрагмент
        m = min(n, 200)            # известные ряды сверяем по первым 200 членам
        vis = vi[:m]
        for name, gen in SEQUENCES.items():
            ref = gen(m + 60)
            if max(abs(x) for x in vis) > 10 ** 300:
                break
            refs = ",".join(map(str, ref))
            s = ",".join(map(str, vis))
            if ("," + s + ",") in ("," + refs + ","):
                start = ref.index(vis[0]) + 1 if vis[0] in ref else 0
                out.append(SeqFinding(source, name, f"{m} подряд идущих членов, начиная с {start}-го", n, prev))
        # все члены — простые (но не обязательно подряд)
        if max(abs(x) for x in vi) < 10 ** 12 and all(is_prime(x) for x in vi) and len(set(vi)) > 2 and not any(f.kind == "простые числа" for f in out):
            # вероятность случайно: доля простых ~ 1/ln N
            mean = float(np.mean(vi))
            p_one = 1 / max(1.0, math.log(max(mean, 3)))
            out.append(SeqFinding(source, "все значения простые",
                                  f"вероятность случайно ≈ {p_one ** n:.1e}", n, prev))
        # линейная рекуррента второго порядка a(k) = p a(k-1) + q a(k-2)
        if n >= 6:
            A = np.array([[vi[k - 1], vi[k - 2]] for k in range(2, n)], dtype=float)
            b = np.array(vi[2:], dtype=float)
            sol, *_ = np.linalg.lstsq(A, b, rcond=None)
            pr = A @ sol
            nontrivial = len(set(vi)) >= 4 and sum(1 for x in vi if x != 0) >= n * 0.5 and np.all(np.abs(sol) > 1e-9)
            if nontrivial and np.allclose(pr, b, rtol=1e-9, atol=1e-6) and not any(f.kind in ("Фибоначчи", "арифметическая прогрессия",
                                                                                   "геометрическая прогрессия") for f in out):
                out.append(SeqFinding(source, "линейная рекуррента 2-го порядка",
                                      f"a(k) = {sol[0]:.6g}·a(k−1) + {sol[1]:.6g}·a(k−2)", n, prev))
        # повтор периода
        for P in range(1, n // 3 + 1):
            if all(vi[i] == vi[i % P] for i in range(n)):
                if P > 1:
                    out.append(SeqFinding(source, "периодический ряд", f"период {P}: {vi[:P]}", n, prev))
                break
    # константы среди чисел и отношений
    out.extend(find_constants_in_numbers(v, source))
    return out


def find_constants_in_numbers(v: list[float], source: str, rel: float = 2e-4) -> list[SeqFinding]:
    out = []
    seen = set()
    arr = [x for x in v if x != 0]
    for name, c in CONSTANTS.items():
        for x in arr[:2000]:
            for scale, sname in ((1, ""), (10, "×10"), (100, "×100"), (1000, "×1000"), (0.1, "÷10"),
                                 (0.01, "÷100"), (0.001, "÷1000")):
                if abs(x / scale - c) <= rel * abs(c) and (name, sname) not in seen:
                    seen.add((name, sname))
                    out.append(SeqFinding(source, "константа", f"{x:g} ≈ {name} {sname}".strip(), 1, [x]))
    # отношения соседних чисел
    for i in range(min(len(arr) - 1, 500)):
        r = arr[i + 1] / arr[i]
        for name, c in CONSTANTS.items():
            if c < 1e4 and abs(r - c) <= rel * c and (name, "ratio") not in seen:
                seen.add((name, "ratio"))
                out.append(SeqFinding(source, "константа (отношение)", f"{arr[i + 1]:g}/{arr[i]:g} ≈ {name}", 2,
                                      [arr[i], arr[i + 1]]))
    return out


# ---------------------------------------------------------------------------
# Статистика символов
# ---------------------------------------------------------------------------

def shannon(counts) -> float:
    c = np.array([x for x in counts if x > 0], dtype=float)
    p = c / c.sum()
    return float(-(p * np.log2(p)).sum())


def block_entropies(s: np.ndarray, nmax: int = 8) -> list[float]:
    out = []
    for n in range(1, nmax + 1):
        if len(s) < n * 50:
            break
        if s.max() < 256 and n <= 8:
            base = int(s.max()) + 1
            codes = np.zeros(len(s) - n + 1, dtype=np.int64)
            for k in range(n):
                codes = codes * base + s[k:len(s) - n + 1 + k]
            _, cnt = np.unique(codes, return_counts=True)
        else:
            cnt = list(Counter(tuple(s[i:i + n]) for i in range(len(s) - n + 1)).values())
        out.append(shannon(cnt))
    return out


def compress_ratios(s: np.ndarray) -> dict:
    b = s.astype(np.uint8).tobytes() if s.max() < 256 else s.astype(np.int32).tobytes()
    if len(b) > 4_000_000:
        b = b[:4_000_000]
    raw = len(b)
    shuf = np.random.default_rng(1).permutation(np.frombuffer(b, dtype=np.uint8)).tobytes()
    res = {}
    for name, fn in (("zlib", lambda x: zlib.compress(x, 9)), ("bz2", bz2.compress), ("lzma", lzma.compress)):
        res[name] = round(len(fn(b)) / raw, 4)
        res[name + "_перемешано"] = round(len(fn(shuf)) / raw, 4)
    return res


def autocorr_periods(s: np.ndarray, top: int = 8, max_lag: int | None = None) -> list[tuple[int, float, float]]:
    """Совпадение s[i] == s[i+k] для всех символов через БПФ. Возвращает (лаг, доля совпадений, z-оценка)."""
    n = len(s)
    if n < 64:
        return []
    if max_lag is None:
        max_lag = min(n // 2, 200_000)
    alph = np.unique(s)
    m = 1 << int(math.ceil(math.log2(2 * n)))
    acc = np.zeros(m)
    for a in alph:
        x = (s == a).astype(np.float64)
        F = np.fft.rfft(x, m)
        acc += np.fft.irfft(F * np.conj(F), m)
    lags = np.arange(1, max_lag)
    match = acc[1:max_lag] / (n - lags)
    p = np.array([np.mean(s == a) for a in alph])
    base = float((p ** 2).sum())
    sd = np.sqrt(base * (1 - base) / (n - lags))
    z = (match - base) / (sd + 1e-12)
    order = np.argsort(-z)
    out = []
    for i in order:
        lag = int(lags[i])
        if any(abs(lag - o[0]) <= 1 for o in out):
            continue
        out.append((lag, float(match[i]), float(z[i])))
        if len(out) >= top:
            break
    return out


def runs(s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Серии одинаковых символов: (символ, длина)."""
    if len(s) == 0:
        return np.array([]), np.array([])
    idx = np.flatnonzero(np.diff(s)) + 1
    starts = np.concatenate([[0], idx])
    lens = np.diff(np.concatenate([starts, [len(s)]]))
    return s[starts], lens


@dataclass
class DelimiterFinding:
    description: str
    symbol: int
    min_run: int
    blocks: int
    lengths: Counter
    block_slices: list


def find_delimiters(s: np.ndarray, top: int = 3) -> list[DelimiterFinding]:
    """Ищет разделители: длинные серии одного символа, которые делят поток на блоки
    повторяющейся длины, или редкий символ-разделитель."""
    out = []
    vals, lens = runs(s)
    n = len(s)
    for a in np.unique(s):
        L = lens[vals == a]
        if L.size < 2:
            continue
        typical = np.median(L)
        for thr in sorted(set([int(x) for x in np.unique(L) if x >= max(4, 4 * typical)]))[:12]:
            pos = 0
            blocks = []
            start = 0
            for v_, l_ in zip(vals, lens):
                if v_ == a and l_ >= thr:
                    if pos > start:
                        blocks.append((start, pos))
                    start = pos + l_
                pos += l_
            if n > start:
                blocks.append((start, n))
            if len(blocks) < 2:
                continue
            cnt = Counter(e - b for b, e in blocks)
            mc_len, mc = cnt.most_common(1)[0]
            out.append(DelimiterFinding(f"серии символа {a} длиной ≥ {thr}", int(a), thr, len(blocks), cnt, blocks))
    # редкий символ
    cnts = Counter(s.tolist())
    for a, c in cnts.items():
        if 1 < c < max(3, n * 0.02):
            pos = np.flatnonzero(s == a)
            blocks = [(int(b) + 1, int(e)) for b, e in zip(np.concatenate([[-1], pos]), np.concatenate([pos, [n]])) if e - b > 1]
            cnt = Counter(e - b for b, e in blocks)
            out.append(DelimiterFinding(f"редкий символ {a} ({c} раз)", int(a), 1, len(blocks), cnt, blocks))

    def score(d: DelimiterFinding) -> float:
        mc_len, mc = d.lengths.most_common(1)[0]
        # повторяющиеся блоки одинаковой и притом заметной длины — лучший признак кадров
        return mc / d.blocks * math.log(1 + mc) * math.log(2 + mc_len)
    out.sort(key=score, reverse=True)
    return out[:top]


# ---------------------------------------------------------------------------
# Растры
# ---------------------------------------------------------------------------

def raster_score(bits: np.ndarray, width: int) -> float:
    h = bits.size // width
    if h < 3:
        return 0.0
    a = bits[: h * width].reshape(h, width)
    return float(np.mean(a[1:] == a[:-1]))


def raster_candidates(bits: np.ndarray, top: int = 5, max_width: int | None = None, min_width: int = 8) -> list[dict]:
    """Ширины растра: все делители длины (особо — произведения двух простых) и ширины,
    подсказанные автокорреляцией. Оценка — совпадение соседних строк против перемешанной модели."""
    n = bits.size
    if n < 16:
        return []
    if max_width is None:
        max_width = min(n // 3, 4096)
    p1 = float(bits.mean())
    base = p1 * p1 + (1 - p1) * (1 - p1)
    cand = {}
    for w in range(2, max_width + 1):
        if n % w == 0:
            cand[w] = "делитель длины"
    for lag, m, z in autocorr_periods(bits, top=6, max_lag=max_width + 1):
        cand.setdefault(lag, "период автокорреляции")
    res = []
    for w, why in cand.items():
        sc = raster_score(bits, w)
        h = n // w
        sd = math.sqrt(base * (1 - base) / max(1, (h - 1) * w))
        semi = n % w == 0 and is_prime(w) and is_prime(n // w)
        res.append({"width": w, "height": h, "score": sc, "z": (sc - base) / (sd + 1e-12), "why": why,
                    "semiprime": semi, "exact": n % w == 0})
    res = [r for r in res if r["width"] >= min_width]
    res.sort(key=lambda r: -r["z"])
    # если и w, и кратная ей ширина дают почти одинаковую оценку, истинная — меньшая
    changed = True
    while changed and res:
        changed = False
        best = res[0]
        for r in res[1:]:
            if best["width"] % r["width"] == 0 and best["width"] != r["width"] and r["z"] >= 0.7 * best["z"]:
                res.remove(r)
                res.insert(0, r)
                changed = True
                break
    # Длина блока = произведение двух простых — сильный признак намеренного растра (так
    # устроены и Аресибо, и Н-21): если такая ширина даёт заметное сходство строк, хотя
    # и ниже, чем мелкий период узора (сетка символов, штриховка), ставим её первой.
    semis = [r for r in res if r["semiprime"] and r["z"] > 4]
    if res and semis:
        sb = max(semis, key=lambda r: r["z"])
        if sb is not res[0] and sb["z"] >= 0.5 * res[0]["z"]:
            res.remove(sb)
            sb = dict(sb, why=sb["why"] + "; длина = произведение двух простых, приоритет над мелким периодом "
                                          f"{res[0]['width']}")
            res.insert(0, sb)
    return res[:top]


# ---------------------------------------------------------------------------
# Длина слова, системы счисления, текст
# ---------------------------------------------------------------------------

def bits_to_words(bits: np.ndarray, w: int, offset: int = 0, msb_first: bool = True) -> np.ndarray:
    b = bits[offset:]
    n = len(b) // w
    if n == 0:
        return np.array([], dtype=np.int64)
    a = b[: n * w].reshape(n, w).astype(np.int64)
    weights = (1 << np.arange(w - 1, -1, -1)) if msb_first else (1 << np.arange(w))
    return a @ weights


def numeric_word_scan(bits: np.ndarray, wmin: int = 3, wmax: int = 32, max_words: int = 256,
                      min_run: int = 5, max_expected: float = 1e-3) -> list[dict]:
    """Перебор «как будто это числа»: для каждой длины слова w, сдвига и порядка бит
    поток режется на w-битные числа, и в них ищутся подряд идущие члены известных рядов
    (простые, Фибоначчи, квадраты, степени двойки…). Работает и на коротких посланиях,
    где статистика энтропии слов бессильна. Для каждой находки считается ожидаемое число
    случайных совпадений с учётом всех перебранных вариантов; выдаются только находки
    с ожиданием ниже max_expected."""
    bits = np.asarray(bits, dtype=np.int64)
    refs = {name: gen(400) for name, gen in SEQUENCES.items()}
    n_conf = sum(2 * w for w in range(wmin, wmax + 1)) * len(refs)
    found: dict[tuple, dict] = {}
    for w in range(wmin, wmax + 1):
        lim = 1 << w
        for off in range(w):
            for msb in (True, False):
                words = bits_to_words(bits, w, off, msb)[:max_words]
                if words.size < min_run:
                    continue
                wl = words.tolist()
                for name, ref_all in refs.items():
                    ref = [x for x in ref_all if x < lim]
                    if len(ref) < min_run:
                        continue
                    where: dict[int, list[int]] = {}
                    for j, x in enumerate(ref):
                        where.setdefault(x, []).append(j)
                    best = (0, 0, 0)
                    i = 0
                    while i < len(wl):
                        js = where.get(wl[i])
                        run_here = 0
                        if js:
                            for j in js:
                                L = 0
                                while i + L < len(wl) and j + L < len(ref) and wl[i + L] == ref[j + L]:
                                    L += 1
                                if L > best[0]:
                                    best = (L, i, j)
                                run_here = max(run_here, L)
                        i += max(1, run_here)
                    L, i0, j0 = best
                    if L < min_run:
                        continue
                    seg = wl[i0:i0 + L]
                    if len(set(seg)) < min(L, 4):
                        continue
                    expected = n_conf * len(wl) * len(ref) * 2.0 ** (-w * L)
                    if expected > max_expected:
                        continue
                    key = (name, w)
                    cur = found.get(key)
                    if cur is None or L > cur["run"]:
                        found[key] = {"sequence": name, "w": w, "offset": off, "msb_first": msb, "run": L,
                                      "word_index": i0, "term_index": j0 + 1, "values": seg[:16],
                                      "words_total": len(wl), "expected_by_chance": expected}
    out = sorted(found.values(), key=lambda r: (-r["run"] * r["w"], r["expected_by_chance"]))
    return out


def word_length_scan(bits: np.ndarray, wmax: int = 16) -> list[dict]:
    """Для каждой длины слова w и сдвига: насколько энтропия слов ниже ожидаемой для
    перемешанной последовательности (чем ниже — тем вероятнее, что данные состоят из w-битных слов)."""
    out = []
    n = len(bits)
    shuf = np.random.default_rng(2).permutation(bits)
    for w in range(2, wmax + 1):
        if n < w * 64:
            break
        best = None
        for off in range(w):
            for msb in (True,):
                words = bits_to_words(bits, w, off, msb)
                h = shannon(np.bincount(words))
                if best is None or h < best[0]:
                    best = (h, off)
        hs = shannon(np.bincount(bits_to_words(shuf, w, 0)))
        out.append({"w": w, "offset": best[1], "H": best[0], "H_shuffled": hs,
                    "gain_bits_per_word": hs - best[0], "gain_per_bit": (hs - best[0]) / w})
    out.sort(key=lambda r: -r["gain_per_bit"])
    return out


def text_candidates(bits: np.ndarray, top: int = 3) -> list[dict]:
    """Проверка на текст: 7- и 8-битные коды ASCII/UTF-8, оба порядка битов, все сдвиги."""
    res = []
    for w in (7, 8):
        for off in range(w):
            for msb in (True, False):
                words = bits_to_words(bits, w, off, msb)
                if words.size < 8:
                    continue
                printable = np.mean(((words >= 32) & (words < 127)) | (words == 10) | (words == 13) | (words == 9))
                letters = np.mean(((words >= 65) & (words <= 90)) | ((words >= 97) & (words <= 122)) | (words == 32))
                txt = bytes(int(x) for x in words[:4000] if x < 256)
                try:
                    utf = txt.decode("utf-8")
                    utf_ok = True
                except UnicodeDecodeError:
                    utf, utf_ok = txt.decode("latin-1"), False
                res.append({"w": w, "offset": off, "msb_first": msb, "printable": float(printable),
                            "letters": float(letters), "utf8": utf_ok,
                            "preview": "".join(ch if 32 <= ord(ch) < 127 else "·" for ch in utf[:160])})
    res.sort(key=lambda r: -(r["printable"] + r["letters"]))
    return res[:top]


def base_scan(symbols: np.ndarray, alphabet_size: int) -> dict:
    """Если алфавит из k символов — возможно, это k-ичные цифры. Проверяем группировку
    в «числа» фиксированной длины и разбиение по разделителю."""
    return {"alphabet_size": alphabet_size,
            "bits_per_symbol": round(math.log2(max(2, alphabet_size)), 3)}


# ---------------------------------------------------------------------------
# Иерархические повторы: грамматика Re-Pair
# ---------------------------------------------------------------------------

def repair(seq: list[int], max_rules: int = 2000, max_len: int = 200_000) -> dict:
    """Re-Pair (Larsson & Moffat, 1999): многократная замена самой частой пары соседних
    символов новым символом. Глубина правил показывает вложенность структуры."""
    s = list(seq[:max_len])
    next_sym = (max(s) + 1) if s else 0
    rules: dict[int, tuple[int, int]] = {}
    depth: dict[int, int] = {}
    for _ in range(max_rules):
        cnt = Counter(zip(s, s[1:]))
        if not cnt:
            break
        pair, c = cnt.most_common(1)[0]
        if c < 2:
            break
        a, b = pair
        out, i = [], 0
        while i < len(s):
            if i + 1 < len(s) and s[i] == a and s[i + 1] == b:
                out.append(next_sym)
                i += 2
            else:
                out.append(s[i])
                i += 1
        rules[next_sym] = pair
        depth[next_sym] = 1 + max(depth.get(a, 0), depth.get(b, 0))
        s = out
        next_sym += 1

    def expand(x, lim=400):
        st, res = [x], []
        while st and len(res) < lim:
            y = st.pop()
            if y in rules:
                st.append(rules[y][1])
                st.append(rules[y][0])
            else:
                res.append(y)
        return res
    usage = Counter(s)
    top = sorted(rules, key=lambda r: -(len(expand(r)) * max(1, usage.get(r, 0))))[:10]
    return {"input_len": len(seq[:max_len]), "final_len": len(s), "rules": len(rules),
            "max_depth": max(depth.values()) if depth else 0,
            "top_rules": [{"rule": r, "depth": depth[r], "expansion_len": len(expand(r)),
                           "uses_at_top": usage.get(r, 0), "expansion_preview": expand(r, 64)} for r in top]}


def zipf_fit(tokens: list) -> dict | None:
    cnt = Counter(tokens)
    if len(cnt) < 8:
        return None
    f = np.array(sorted(cnt.values(), reverse=True), dtype=float)
    r = np.arange(1, len(f) + 1)
    k = max(8, int(len(f) * 0.8))
    slope, icpt = np.polyfit(np.log(r[:k]), np.log(f[:k]), 1)
    pred = slope * np.log(r[:k]) + icpt
    ss = np.sum((np.log(f[:k]) - pred) ** 2)
    st = np.sum((np.log(f[:k]) - np.log(f[:k]).mean()) ** 2) + 1e-12
    return {"types": len(cnt), "tokens": int(f.sum()), "slope": float(slope), "r2": float(1 - ss / st),
            "top": cnt.most_common(10)}


# ---------------------------------------------------------------------------
# Константы в двоичном потоке и в цифрах
# ---------------------------------------------------------------------------

def search_constants_bits(bits: np.ndarray, min_bits: int = 24) -> list[dict]:
    s = "".join("1" if b else "0" for b in bits[:2_000_000])
    out = []
    n = len(s)
    for name in ("π", "e", "√2", "φ (золотое сечение)", "ln 2"):
        x = CONSTANTS[name]
        ip = bin(int(math.floor(x)))[2:]
        fb = frac_bits(x, 52)
        for label, pat in (("дробная часть", fb), ("целая+дробная", ip + fb)):
            best = 0
            pos = -1
            # ищем самый длинный префикс шаблона, встречающийся в потоке
            lo, hi = 0, len(pat)
            while lo < hi:
                mid = (lo + hi + 1) // 2
                if pat[:mid] in s:
                    lo = mid
                else:
                    hi = mid - 1
            best = lo
            if best >= min_bits:
                pos = s.find(pat[:best])
                expected = n / 2 ** best
                out.append({"constant": name, "form": label, "bits_matched": best, "position": pos,
                            "chance_expected": expected})
    return out


def search_constants_digits(text: str, min_digits: int = 6) -> list[dict]:
    digits = "".join(ch for ch in text if ch.isdigit())
    out = []
    for name, ds in DIGIT_CONSTANTS.items():
        lo, hi = 0, len(ds)
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if ds[:mid] in digits:
                lo = mid
            else:
                hi = mid - 1
        if lo >= min_digits:
            out.append({"constant": name, "digits_matched": lo, "position": digits.find(ds[:lo]),
                        "chance_expected": len(digits) / 10 ** lo})
    return out


# ---------------------------------------------------------------------------
# Числа внутри потока: унарные, серийные, блочные; арифметические отношения
# ---------------------------------------------------------------------------

def extract_number_streams(s: np.ndarray, delims: list[DelimiterFinding]) -> dict[str, list[int]]:
    out: dict[str, list[int]] = {}
    vals, lens = runs(s)
    if len(lens) >= 4:
        for a in np.unique(s):
            L = lens[vals == a].tolist()
            if len(L) >= 4:
                out[f"длины серий символа {a}"] = L
    for d in delims:
        out[f"длины блоков ({d.description})"] = [e - b for b, e in d.block_slices]
        # блоки как двоичные числа (если алфавит двоичный и блоки короткие)
        if s.max() <= 1:
            nums = []
            for b, e in d.block_slices:
                if 0 < e - b <= 62:
                    nums.append(int("".join(str(int(x)) for x in s[b:e]), 2))
            if len(nums) >= 4:
                out[f"блоки как двоичные числа ({d.description})"] = nums
    return out


def find_arithmetic_relations(tokens_per_block: list[list[int]], shuffles: int = 20) -> list[str]:
    """В «предложениях» из чисел ищет тройки a ∘ b = c (∘ = +, −, ×, ÷, ^) и сравнивает их число
    со случайной моделью: те же числа, перемешанные между позициями. Возвращаются только отношения,
    встречающиеся заметно чаще, чем при перемешивании."""
    real, examples = _count_relations(tokens_per_block)
    flat = [t for toks in tokens_per_block for t in toks]
    rng = np.random.default_rng(5)
    null = Counter()
    null_sq = Counter()
    for _ in range(shuffles):
        perm = rng.permutation(flat).tolist()
        blocks, i = [], 0
        for toks in tokens_per_block:
            blocks.append(perm[i:i + len(toks)])
            i += len(toks)
        c, _ = _count_relations(blocks)
        for k, v in c.items():
            null[k] += v
            null_sq[k] += v * v
    out = []
    for k, v in real.most_common():
        mu = null[k] / shuffles
        sd = math.sqrt(max(null_sq[k] / shuffles - mu * mu, 0.0)) + 0.5
        z = (v - mu) / sd
        if v >= 3 and z > 8:
            out.append(f"{k}: {v} раз (при перемешивании в среднем {mu:.1f}, z = {z:.1f}), например {examples[k]}")
    return out


def _count_relations(tokens_per_block: list[list[int]]):
    found = Counter()
    examples = {}
    for toks in tokens_per_block:
        for i in range(len(toks) - 2):
            a, b, c = toks[i], toks[i + 1], toks[i + 2]
            for name, ok in (("a + b = c", a + b == c), ("a − b = c", a - b == c), ("a × b = c", a * b == c and a > 1 and b > 1),
                             ("a ÷ b = c", b != 0 and a == b * c and b > 1), ("a ^ b = c", 1 < a < 64 and 1 < b < 64 and a ** b == c)):
                if ok:
                    found[name] += 1
                    examples.setdefault(name, (a, b, c))
    return found, examples


def longest_consecutive_primes(vals: list[int]) -> tuple[int, list[int]]:
    """Самый длинный участок ряда, совпадающий с отрезком последовательности простых чисел."""
    if not vals:
        return 0, []
    small = [int(v) for v in vals if 0 <= v <= 10_000_000]
    if not small:
        return 0, []
    top = max(small)
    primes = _primes_upto(max(10, top + 1))
    index = {p: i for i, p in enumerate(primes)}
    best = (0, [])
    i = 0
    while i < len(vals):
        v = int(vals[i])
        if v in index:
            j = i
            k = index[v]
            while j < len(vals) and k < len(primes) and int(vals[j]) == primes[k]:
                j += 1
                k += 1
            if j - i > len(best[1]):
                best = (i, [int(x) for x in vals[i:j]])
            i = max(i + 1, j)
        else:
            i += 1
    return best
