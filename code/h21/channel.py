"""
Канальный уровень Н-21: поток символов, маяк из простых чисел, разделители, повторы,
модуляция в WAV и демодуляция.

Алфавит канала — три состояния:
  '0' — тон f0,  '1' — тон f1 = f0 + Δf,  '_' — несущей нет (тишина).

Структура одной копии послания:
  МАЯК: для каждого простого p из PRIMES — p символов '1', затем один '_';
        затем GAP символов '_'.
  СТРАНИЦЫ: биты страницы (PAGE_W·PAGE_H символов '0'/'1'), затем GAP символов '_'.
Копия повторяется REPEATS раз подряд (по умолчанию 3) — получатель восстанавливает
искажённые биты голосованием большинства.
"""

from __future__ import annotations

import math
import wave
from dataclasses import dataclass, field

import numpy as np

from . import constants as K

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]
GAP = 64
MIN_GAP = 16          # при чтении: тишина не короче MIN_GAP символов — разделитель блоков
REPEATS = 3
BEACON_MAX_LEN = sum(PRIMES) + len(PRIMES) + 64   # маяк заметно короче любой страницы
BEACON_MIN_LEN = (sum(PRIMES) + len(PRIMES)) // 2  # короче — это всплеск шума в паузе, а не маяк
NOISE_BLOCK_LEN = 32  # блоки короче этого — шумовые всплески, отбрасываются
ALIGN_SEARCH = 48     # поиск взаимного сдвига копий одной страницы, символов
SYNC_PAD = 16         # запас символов по краям для окончательной синхронизации страницы


def beacon() -> str:
    return "".join("1" * p + "_" for p in PRIMES) + "_" * GAP


def page_bits(bitmap: np.ndarray) -> str:
    return "".join("1" if v else "0" for v in bitmap.reshape(-1))


def build_stream(bitmaps: list[np.ndarray], repeats: int = REPEATS) -> str:
    one = beacon() + "".join(page_bits(b) + "_" * GAP for b in bitmaps)
    return one * repeats


# ---------------------------------------------------------------------------
# Разбор потока символов
# ---------------------------------------------------------------------------

def split_blocks(stream: str, min_gap: int = MIN_GAP) -> list[tuple[int, str]]:
    """Разрезает поток по участкам тишины длиной ≥ min_gap. Возвращает (смещение, блок)."""
    blocks = []
    i, n = 0, len(stream)
    start = None
    run = 0
    while i < n:
        ch = stream[i]
        if ch == "_":
            run += 1
            if run == min_gap and start is not None:
                blocks.append((start, stream[start:i - min_gap + 1]))
                start = None
        else:
            if start is None:
                start = i
            run = 0
        i += 1
    if start is not None:
        blocks.append((start, stream[start:].rstrip("_")))
    return blocks


def is_prime(n: int) -> bool:
    if n < 2:
        return False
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
        d += 1
    if n > 1:
        out.append(n)
    return out


def parse_beacon(block: str) -> list[int] | None:
    """Маяк — короткий блок (короче BEACON_MAX_LEN). Возвращает длины серий сигнала в нём."""
    if len(block) > BEACON_MAX_LEN or len(block) < BEACON_MIN_LEN:
        return None
    runs = [len(r) for r in block.split("_") if r]
    return runs if runs else None


def _parse_beacon_strict(block: str) -> list[int] | None:
    """Если блок — маяк (серии сигнала, разделённые короткой тишиной), возвращает длины серий.
    Страницы данных не содержат тишины внутри, поэтому признак маяка — наличие пауз внутри блока.
    Отдельные ошибочные биты ('0' вместо '1') длину серии не меняют, поэтому маяк узнаётся и при шуме."""
    if "_" not in block or len(block) > BEACON_MAX_LEN:
        return None
    runs = [len(r) for r in block.split("_") if r]
    if len(runs) < 4:
        return None
    return runs


def raster_score(bits: np.ndarray, width: int) -> float:
    """Доля совпадающих битов между соседними строками растра заданной ширины.
    У правильной ширины картинка «связная», и совпадений больше."""
    h = bits.size // width
    a = bits[: h * width].reshape(h, width)
    return float(np.mean(a[1:] == a[:-1]))


def best_raster(bits: np.ndarray) -> tuple[int, int, list[tuple[int, int, float]]]:
    """Перебирает все разбиения длины на (ширина × высота) и выбирает самую связную картинку."""
    n = bits.size
    cands = []
    for w in range(2, n // 2 + 1):
        if n % w == 0:
            cands.append((w, n // w, raster_score(bits, w)))
    if not cands:
        return n, 1, []
    w, h, _ = max(cands, key=lambda c: c[2])
    return w, h, cands


@dataclass
class StreamReport:
    copies: int = 0
    beacon_runs: list[list[int]] = field(default_factory=list)
    page_lengths: list[int] = field(default_factory=list)
    pages: list[np.ndarray] = field(default_factory=list)       # после голосования
    raster: tuple[int, int] | None = None
    factor_note: str = ""
    vote_disagreements: list[int] = field(default_factory=list)
    pages_ext: list[np.ndarray] = field(default_factory=list)   # голосованный блок с запасом ±sync_pad символов
    sync_pad: int = 0
    block_length: int = 0
    notes: list[str] = field(default_factory=list)


def estimate_block_length(stream: str, blocks: list[tuple[int, str]], search: int = 48, len_search: int = 24) -> tuple[int, list[int]]:
    """Оценка истинной длины блока данных и точного начала каждого блока.

    При шуме границы пауз определяются с ошибкой в несколько символов. Для каждой
    длины-кандидата L рядом с медианой подбирается сдвиг окна длины L внутри каждого блока
    так, чтобы в окно попало как можно больше символов с несущей и как можно меньше пауз;
    выбирается L с наибольшей суммарной оценкой. Возвращает (L, начала блоков)."""
    v = np.where(np.frombuffer(stream.encode("ascii"), dtype=np.uint8) == ord("_"), -1, 1).astype(np.int64)
    P = np.concatenate([[0], np.cumsum(v)])
    n = len(stream)
    med = int(np.median([len(b) for _, b in blocks]))
    best = None
    for L in range(max(1, med - len_search), med + len_search + 1):
        total, starts = 0, []
        for off, b in blocks:
            lo = max(0, off - search)
            hi = min(n - L, off + search)
            if hi < lo:
                starts.append(off)
                continue
            s = np.arange(lo, hi + 1)
            sc = P[s + L] - P[s]
            k = int(np.argmax(sc))
            total += int(sc[k])
            starts.append(int(s[k]))
        if best is None or total > best[0]:
            best = (total, L, starts)
    return best[1], best[2]


def decode_stream(stream: str, soft: np.ndarray | None = None) -> StreamReport:
    """Разбор потока: маяк, копии, длина страницы, выравнивание копий и голосование.
    soft — необязательные «мягкие» значения демодулятора для каждого символа потока
    (>0 — скорее «1», <0 — скорее «0», модуль — уверенность). Если они есть, копии
    складываются по мягким значениям: символ, стёртый в одной копии (принят как пауза),
    всё равно отдаёт свой слабый голос, а ничьи «1 / _ / 0» больше не решаются в пользу 0."""
    rep = StreamReport()
    blocks = split_blocks(stream)
    # Разделитель из 64 пауз в шуме может «прорасти» ложными тонами и не распознаться —
    # тогда две соседние страницы склеиваются в один блок, и все следующие страницы этой
    # копии сдвигаются на одну. Блок, длина которого близка к k·(L + GAP) − GAP при
    # типичной длине блока L, разрезается на k частей.
    # Маяки в оценку типичной длины страницы не входят: в коротком сигнале (маячок из одной
    # страницы) маяков столько же, сколько страниц, и медиана иначе попадает между ними.
    big = [len(b) for _, b in blocks if len(b) >= NOISE_BLOCK_LEN and parse_beacon(b) is None]
    if len(big) >= 3:
        Lm = float(np.median(big))
        fixed = []
        for off, blk in blocks:
            n_ = len(blk)
            k = int(round((n_ + GAP) / (Lm + GAP))) if Lm > 0 else 1
            if k >= 2 and abs(n_ - (k * (Lm + GAP) - GAP)) <= 0.01 * n_ + 2 * ALIGN_SEARCH:
                step = (n_ + GAP) / k
                for j in range(k):
                    a = int(round(j * step))
                    b_ = int(round(j * step + (n_ - (k - 1) * GAP) / k))
                    fixed.append((off + a, blk[a:b_]))
                rep.notes.append(f"блок длиной {n_} со склеенными страницами разрезан на {k}")
            elif k == 1 and n_ - Lm > GAP + NOISE_BLOCK_LEN:
                # страница склеилась с маяком (перед ней — начало копии, или после неё —
                # маяк следующей копии): отрезаем лишнее, если оно читается как маяк
                extra = int(round(n_ - Lm - GAP))
                head, tail = blk[:extra], blk[n_ - extra:]
                if parse_beacon(head) is not None:
                    fixed.append((off, head))
                    fixed.append((off + extra + GAP, blk[extra + GAP:]))
                    rep.notes.append(f"маяк, склеенный со страницей, отделён (блок {n_})")
                elif parse_beacon(tail) is not None:
                    fixed.append((off, blk[: n_ - extra - GAP]))
                    fixed.append((off + n_ - extra, tail))
                    rep.notes.append(f"маяк, склеенный со страницей, отделён (блок {n_})")
                else:
                    fixed.append((off, blk))
            else:
                fixed.append((off, blk))
        blocks = fixed
    copies: list[list[tuple[int, str]]] = []
    cur: list[tuple[int, str]] | None = None
    data_blocks: list[tuple[int, str]] = []
    for off, blk in blocks:
        if len(blk) < NOISE_BLOCK_LEN:
            continue
        runs = parse_beacon(blk)
        if runs is not None:
            rep.beacon_runs.append(runs)
            cur = []
            copies.append(cur)
            continue
        if cur is None:          # данные до первого маяка — начинаем копию без маяка
            cur = []
            copies.append(cur)
        cur.append((off, blk))
        data_blocks.append((off, blk))
    copies = [c for c in copies if c]
    rep.copies = len(copies)
    if not copies:
        return rep
    # уточнение длины страницы и границ блоков
    L, starts = estimate_block_length(stream, data_blocks)
    rep.block_length = L
    start_of = {off: s for (off, _), s in zip(data_blocks, starts)}
    lut = np.zeros(256, dtype=np.int8)
    lut[ord("1")] = 1
    lut[ord("0")] = -1
    n_pages = max(len(c) for c in copies)
    pad = SYNC_PAD
    sv = lut[np.frombuffer(stream.encode("ascii"), dtype=np.uint8)]
    sv = np.concatenate([np.zeros(pad + ALIGN_SEARCH, np.int8), sv, np.zeros(pad + ALIGN_SEARCH + L, np.int8)])
    if soft is not None:
        soft = np.asarray(soft, dtype=np.float64)
        if soft.size != len(stream):
            raise ValueError("soft: длина не совпадает с длиной потока")
        sv_soft = np.concatenate([np.zeros(pad + ALIGN_SEARCH), soft, np.zeros(pad + ALIGN_SEARCH + L)])
    else:
        sv_soft = None
    base = pad + ALIGN_SEARCH
    for pi in range(n_pages):
        starts_pi = [start_of[c[pi][0]] for c in copies if pi < len(c)]
        if not starts_pi:
            continue
        # опорная копия — та, где меньше всего стёртых символов
        def nz(s):
            return int(np.count_nonzero(sv[base + s: base + s + L]))
        ref = max(starts_pi, key=nz)
        ref_vec = sv[base + ref: base + ref + L].astype(np.int32)
        aligned = []
        aligned_soft = []
        for s in starts_pi:
            # взаимная корреляция с опорной копией: уточняем сдвиг ±ALIGN_SEARCH символов
            best_d, best_c = 0, None
            for d in range(-ALIGN_SEARCH, ALIGN_SEARCH + 1):
                seg = sv[base + s + d: base + s + d + L].astype(np.int32)
                cval = int(np.dot(seg, ref_vec))
                if best_c is None or cval > best_c:
                    best_d, best_c = d, cval
            s2 = s + best_d
            aligned.append(sv[base + s2 - pad: base + s2 + L + pad])
            if sv_soft is not None:
                aligned_soft.append(sv_soft[base + s2 - pad: base + s2 + L + pad])
        # '1' → +1, '0' → −1, '_' внутри страницы (ошибка демодуляции) → 0, т.е. «стёртый» символ без голоса
        arr = np.stack(aligned)
        if sv_soft is not None:
            # мягкое сложение копий (оптимальное объединение при независимом шуме)
            voted_ext = (np.stack(aligned_soft).sum(axis=0) > 0).astype(np.uint8)
        else:
            voted_ext = (arr.sum(axis=0) > 0).astype(np.uint8)
        rep.pages_ext.append(voted_ext)
        rep.sync_pad = pad
        core = arr[:, pad:pad + L]
        voted = voted_ext[pad:pad + L]
        rep.vote_disagreements.append(int(np.count_nonzero(core.min(axis=0) != core.max(axis=0))))
        rep.page_lengths.append(L)
        w, h, cands = best_raster(voted)
        f = factorize(L)
        rep.factor_note = f"{L} = " + " × ".join(map(str, f))
        rep.raster = (w, h)
        rep.pages.append(voted.reshape(h, w))
    return rep


# ---------------------------------------------------------------------------
# Модуляция в звук (WAV). Это звуковая модель, а не радиосигнал: реальная несущая
# 1,598 ГГц и битовая скорость 84,66 бит/с задаются в описании физического уровня.
# ---------------------------------------------------------------------------

@dataclass
class AudioParams:
    sample_rate: int = 16_000
    bit_rate: int = 1_000          # символов в секунду
    f0: float = 2_000.0            # тон для '0'
    f1: float = 3_000.0            # тон для '1' (разнос = bit_rate → ортогональная FSK)
    amplitude: float = 0.6

    @property
    def spb(self) -> int:
        s = self.sample_rate / self.bit_rate
        if abs(s - round(s)) > 1e-9:
            raise ValueError("sample_rate должен делиться на bit_rate")
        return int(round(s))


def modulate(stream: str, p: AudioParams = AudioParams()) -> np.ndarray:
    """Непрерывно-фазовая FSK с паузами. Возвращает float32 сигнал в диапазоне [-1, 1]."""
    spb = p.spb
    n = len(stream) * spb
    out = np.zeros(n, dtype=np.float32)
    phase = 0.0
    t = np.arange(spb)
    for i, ch in enumerate(stream):
        if ch == "_":
            continue
        f = p.f1 if ch == "1" else p.f0
        w = 2 * math.pi * f / p.sample_rate
        out[i * spb:(i + 1) * spb] = p.amplitude * np.sin(phase + w * t)
        phase = (phase + w * spb) % (2 * math.pi)
    return out


def write_wav(path: str, signal: np.ndarray, sample_rate: int) -> None:
    pcm = np.clip(signal, -1, 1)
    pcm = (pcm * 32767).astype("<i2")
    with wave.open(path, "wb") as w:
        w.setnchannels(1)
        w.setsampwidth(2)
        w.setframerate(sample_rate)
        w.writeframes(pcm.tobytes())


def read_wav(path: str) -> tuple[np.ndarray, int]:
    with wave.open(path, "rb") as w:
        sr = w.getframerate()
        ch = w.getnchannels()
        sw = w.getsampwidth()
        raw = w.readframes(w.getnframes())
    if sw == 2:
        x = np.frombuffer(raw, dtype="<i2").astype(np.float32) / 32768.0
    elif sw == 1:
        x = (np.frombuffer(raw, dtype=np.uint8).astype(np.float32) - 128) / 128.0
    elif sw == 4:
        x = np.frombuffer(raw, dtype="<i4").astype(np.float32) / 2147483648.0
    else:
        raise ValueError(f"Неподдерживаемая разрядность WAV: {sw} байт")
    if ch > 1:
        x = x.reshape(-1, ch).mean(axis=1)
    return x, sr


def _tone_energy(frames: np.ndarray, f: float, sr: int) -> np.ndarray:
    n = frames.shape[1]
    t = np.arange(n)
    c = np.cos(2 * math.pi * f * t / sr)
    s = np.sin(2 * math.pi * f * t / sr)
    return (frames @ c) ** 2 + (frames @ s) ** 2


def demodulate(signal: np.ndarray, p: AudioParams = AudioParams(), silence_ratio: float = 0.1) -> str:
    """Жёсткие решения 0/1/_ (см. demodulate_soft — то же плюс мягкие значения)."""
    return demodulate_soft(signal, p, silence_ratio)[0]


def demodulate_soft(signal: np.ndarray, p: AudioParams = AudioParams(),
                    silence_ratio: float = 0.1) -> tuple[str, np.ndarray]:
    """Некогерентная демодуляция: энергия на f0 и f1 в каждом символьном интервале.
    Тактовая синхронизация — перебор смещения 0…spb−1 по максимуму контраста |E1 − E0|."""
    spb = p.spb
    best_off, best_score = 0, -1.0
    probe = signal[: min(len(signal), spb * 40000)]   # 40 000 символов: оценка устойчива к шуму
    for off in range(spb):
        m = (len(probe) - off) // spb
        if m <= 0:
            continue
        fr = probe[off:off + m * spb].reshape(m, spb)
        sc = float(np.sum(np.abs(_tone_energy(fr, p.f1, p.sample_rate) - _tone_energy(fr, p.f0, p.sample_rate))))
        if sc > best_score:
            best_off, best_score = off, sc
    m = (len(signal) - best_off) // spb
    fr = signal[best_off:best_off + m * spb].reshape(m, spb)
    e0 = _tone_energy(fr, p.f0, p.sample_rate)
    e1 = _tone_energy(fr, p.f1, p.sample_rate)
    emax = np.maximum(e0, e1)
    # Уровень шума: средняя энергия в «пустых» частотных бинах, ортогональных обоим тонам
    # (частоты k·bit_rate, не совпадающие с f0 и f1, ниже частоты Найквиста).
    off = [k * p.bit_rate for k in range(1, int(p.sample_rate / 2 // p.bit_rate))
           if abs(k * p.bit_rate - p.f0) > 1e-6 and abs(k * p.bit_rate - p.f1) > 1e-6]
    if off:
        mu = float(np.mean([np.mean(_tone_energy(fr, f, p.sample_rate)) for f in off]))
    else:
        mu = 0.0
    s_level = float(np.median(emax))                     # типичная энергия символа с тоном
    # 1) уверенная тишина символа: ниже 2,3·μ (для одной паузы — ~90 % вероятность узнать её при шуме)
    t_conf = max(2.3 * mu, silence_ratio * 0.2 * s_level)
    # 2) длинные паузы: сглаженная энергия (окно 9 символов) ниже середины между шумом и тоном
    t_smooth = (1.5 * mu + s_level) / 2
    win = 9
    sm = np.convolve(emax, np.ones(win) / win, mode="same")
    # символ — пауза, если он уверенно тих, или если тиха его окрестность и сам он не громче порога
    # (второе условие не даёт «откусить» края блоков с несущей при сглаживании)
    silent = (emax < t_conf) | ((sm < t_smooth) & (emax < t_smooth))
    out = np.where(silent, "_", np.where(e1 > e0, "1", "0"))
    # мягкое значение: разность энергий тонов в единицах типичной энергии символа
    soft = np.clip((e1 - e0) / (s_level + 1e-30), -2.0, 2.0)
    return "".join(out.tolist()), soft


def otsu_threshold(values: np.ndarray, bins: int = 256) -> float:
    """Порог Оцу: разделяет выборку на два класса с максимальной межклассовой дисперсией."""
    hist, edges = np.histogram(values, bins=bins)
    p = hist.astype(float) / max(1, hist.sum())
    centers = (edges[:-1] + edges[1:]) / 2
    w0 = np.cumsum(p)
    w1 = 1 - w0
    m0 = np.cumsum(p * centers)
    mt = m0[-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        between = (mt * w0 - m0) ** 2 / (w0 * w1)
    between[~np.isfinite(between)] = -1
    return float(centers[int(np.argmax(between))])


def silence_threshold(energy: np.ndarray, silence_ratio: float = 0.1) -> float:
    """Порог «есть несущая / нет несущей». Если в записи есть и паузы, и тоны, гистограмма
    логарифма энергии двугорбая, и порог ставится методом Оцу. Если пауз почти нет
    (или нет шума), используется доля silence_ratio от 90-го процентиля."""
    pos = energy[energy > 0]
    if pos.size == 0:
        return 1.0
    ref = float(np.percentile(pos, 90))
    simple = silence_ratio * ref
    loge = np.log10(energy + ref * 1e-9)
    t = 10 ** otsu_threshold(loge)
    lo, hi = energy[energy < t], energy[energy >= t]
    if lo.size == 0 or hi.size == 0:
        return simple
    # двугорбость: классы должны отличаться по энергии хотя бы в 3 раза
    if np.median(hi) < 3 * max(np.median(lo), 1e-30):
        return simple
    return max(t, simple) if np.median(lo) < simple else t


def physical_layer_description() -> dict:
    return {
        "hydrogen_line_hz": K.F_H,
        "carrier_hz": K.F_CARRIER,
        "carrier_ratio_to_hydrogen": f"{K.CARRIER_RATIO[0]}/{K.CARRIER_RATIO[1]}",
        "bit_duration_s": K.T_BIT,
        "bit_duration_in_hydrogen_periods": 2 ** K.BIT_PERIODS_LOG2,
        "fsk_shift_hz": K.DELTA_F,
        "symbol_0": "f_carrier",
        "symbol_1": "f_carrier + fsk_shift",
        "symbol_gap": "carrier off",
        "frequency_reference_frame": "barycentre of the Solar System (Doppler of Earth's rotation and orbit pre-compensated)",
        "polarization": "circular (right-hand)",
    }
