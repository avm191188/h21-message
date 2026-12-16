"""
Слепая демодуляция: определение вида модуляции (OOK/ASK, FSK, PSK, их сочетания с паузами),
оценка символьной скорости и фазы тактов, получение последовательности символов.

Ничего не предполагается заранее: число уровней амплитуды, частоты и фазы определяется
по данным, а уверенность каждого решения записывается в отчёт.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import signal as sps


MIN_BAUD = 0.5   # символ/с: ниже — уже не «символы», а медленная структура послания (паузы, кадры)


@dataclass
class DemodResult:
    modulation: str = "не определена"
    baud: float = 0.0
    samples_per_symbol: float = 0.0
    levels: list[float] = field(default_factory=list)
    has_off_state: bool = False
    symbols: np.ndarray | None = None
    alphabet: list[str] = field(default_factory=list)
    psk_order: int = 0
    psk_line_snr_db: dict = field(default_factory=dict)
    fsk_separation: float = 0.0
    ask_separation: float = 0.0
    baud_methods: dict = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    differential_symbols: np.ndarray | None = None


def kmeans_1d(x: np.ndarray, k: int, iters: int = 50) -> tuple[np.ndarray, np.ndarray]:
    x = np.asarray(x, dtype=np.float64)
    # начальные центры — равномерно по размаху (а не по квантилям): так редкий уровень
    # (например, символ, встречающийся в 5 % случаев) не «съедается» основным
    lo_, hi_ = np.percentile(x, [0.5, 99.5])
    c = np.linspace(lo_, hi_, k) if hi_ > lo_ else np.quantile(x, (np.arange(k) + 0.5) / k)
    for _ in range(iters):
        lab = np.argmin(np.abs(x[:, None] - c[None, :]), axis=1)
        new = np.array([x[lab == j].mean() if np.any(lab == j) else c[j] for j in range(k)])
        if np.allclose(new, c):
            break
        c = new
    order = np.argsort(c)
    c = c[order]
    lab = np.argmin(np.abs(x[:, None] - c[None, :]), axis=1)
    return c, lab


def best_levels(x: np.ndarray, kmax: int = 8, min_sep: float = 4.0, min_share: float = 0.002) -> tuple[np.ndarray, float]:
    """Подбирает число уровней k: все соседние центры должны отстоять друг от друга
    не меньше чем на min_sep внутрикластерных стандартных отклонений. Возвращает (центры, разделимость)."""
    x = np.asarray(x, dtype=np.float64)
    if x.size > 200_000:
        x = np.random.default_rng(0).choice(x, 200_000, replace=False)
    best_c, best_sep = np.array([float(np.median(x))]), 0.0
    # Перебираются все k (а не до первой неудачи): при k=2 несколько близких уровней
    # могут слиться в один широкий кластер и «провалить» проверку, хотя k=4 разделяется
    # чисто. Берётся наибольшее k, при котором все кластеры достаточно населены и
    # разнесены не меньше чем на min_sep стандартных отклонений.
    for k in range(2, kmax + 1):
        c, lab = kmeans_1d(x, k)
        sd = np.sqrt(np.mean([(x[lab == j] - c[j]).var() if np.sum(lab == j) > 1 else 0.0 for j in range(k)])) + 1e-12
        counts = np.bincount(lab, minlength=k)
        if counts.min() < max(5, min_share * x.size):
            continue
        sep = float(np.min(np.diff(c)) / sd)
        if sep >= min_sep:
            best_c, best_sep = c, sep
    return best_c, best_sep


def psk_lines(y: np.ndarray, sr: float, orders=(1, 2, 4, 8)) -> dict[int, tuple[float, float]]:
    """Для каждого M — (частота линии в спектре (y/|y|)^M, её превышение над шумом, дБ)."""
    u = y / (np.abs(y) + 1e-12)
    n = 1 << int(math.ceil(math.log2(min(len(u), 1 << 20))))
    out = {}
    for M in orders:
        v = u[: n] ** M
        S = np.abs(np.fft.fftshift(np.fft.fft(v, n))) ** 2
        f = np.fft.fftshift(np.fft.fftfreq(n, 1 / sr))
        i = int(np.argmax(S))
        out[M] = (float(f[i]), float(10 * np.log10(S[i] / (np.median(S) + 1e-30))))
    return out


def estimate_baud(feature: np.ndarray, sr: float, min_sps: float = 2.0) -> dict:
    """Оценка символьной скорости двумя независимыми способами:
    1) спектральная линия в модуле производной признака (переходы между символами);
    2) длительности участков между переходами — подбор периода T, кратными которого они являются."""
    res = {}
    g = np.abs(np.diff(feature))
    g = g - g.mean()
    n = 1 << int(math.ceil(math.log2(min(len(g), 1 << 22))))
    S = np.abs(np.fft.rfft(g[:n], n))
    f = np.fft.rfftfreq(n, 1 / sr)
    lo = max(1, int(np.searchsorted(f, max(10 * sr / len(feature), MIN_BAUD))))
    hi = int(np.searchsorted(f, sr / min_sps))
    if hi > lo + 2:
        # линия ищется по превышению над локальным фоном (медианный фильтр), а не по абсолютной высоте:
        # медленная структура послания (паузы, кадры) даёт мощный, но широкий низкочастотный фон
        from scipy.ndimage import median_filter
        bg = median_filter(S, size=max(9, (hi - lo) // 200 * 2 + 1)) + 1e-30
        i = lo + int(np.argmax(S[lo:hi] / bg[lo:hi]))
        if 0 < i < len(S) - 1:
            a, b, c = np.log(S[i - 1] + 1e-30), np.log(S[i] + 1e-30), np.log(S[i + 1] + 1e-30)
            den = a - 2 * b + c
            off = 0.5 * (a - c) / den if den != 0 else 0.0
        else:
            off = 0.0
        res["spectral_line"] = float((i + off) * (f[1] - f[0]))
        res["spectral_line_snr_db"] = float(20 * np.log10(S[i] / bg[i]))
    # переходы
    thr = np.percentile(np.abs(np.diff(feature)), 99.5) * 0.3
    tr = np.where(np.abs(np.diff(feature)) > thr)[0]
    if tr.size > 10:
        # склеить соседние индексы одного перехода
        groups = np.split(tr, np.where(np.diff(tr) > 1)[0] + 1)
        centers = np.array([gq.mean() for gq in groups])
        d = np.diff(centers)
        d = d[d >= min_sps * 0.8]
        res["_intervals"] = d
        if d.size > 5:
            tmin = np.percentile(d, 5)
            cands = np.linspace(max(min_sps, tmin * 0.5), tmin * 1.5, 400)
            best_T, best_s = None, -1.0
            for T in cands:
                r = d / T
                # любая T/k тоже «подходит»; небольшая премия за большую T выбирает самый крупный такт
                s = np.mean(np.cos(2 * np.pi * r)) + 0.002 * T / tmin
                if s > best_s:
                    best_T, best_s = T, s
            # уточнение по всей записи: моменты переходов t_i ≈ φ + k_i·T, k_i — целые;
            # наклон прямой t(k) по методу наименьших квадратов даёт T с точностью ~ 1/(число символов)
            # окно наращивается постепенно, чтобы накопленная ошибка T не превышала полсимвола
            T = best_T
            m = 32
            while True:
                c = centers[: min(m, centers.size)]
                k = np.round((c - c[0]) / T)
                A = np.vstack([k, np.ones_like(k)]).T
                (T_new, _phi), *_ = np.linalg.lstsq(A, c, rcond=None)
                if np.isfinite(T_new) and T_new > 0:
                    T = float(T_new)
                if m >= centers.size:
                    break
                m *= 2
            res["run_lengths"] = float(sr / T)
            res["run_lengths_coarse"] = float(sr / best_T)
            res["run_lengths_fit"] = float(best_s)
    return res


def debounce_labels(labels: np.ndarray, min_run: int) -> np.ndarray:
    """Убирает короткие (шумовые) серии меток, присоединяя их к предыдущей серии."""
    lab = labels.copy()
    if lab.size == 0:
        return lab
    idx = np.flatnonzero(np.diff(lab)) + 1
    starts = np.concatenate([[0], idx])
    ends = np.concatenate([idx, [lab.size]])
    prev_val = lab[0]
    for st, en in zip(starts, ends):
        if en - st < min_run and st > 0:
            lab[st:en] = prev_val
        else:
            prev_val = lab[st]
    return lab


def estimate_baud_labels(labels: np.ndarray, sr: float, min_run: int) -> dict:
    """Оценка такта по квантованному признаку (номер уровня в каждом отсчёте):
    переходы — смены номера уровня после подавления коротких шумовых серий."""
    lab = debounce_labels(labels, min_run)
    feat = lab.astype(np.float64)
    res = estimate_baud(feat, sr)
    return res


def subharmonic_of_line(a: float, intervals: np.ndarray | None, sr: float, max_m: int = 8) -> int:
    """Спектральная линия переходов может быть гармоникой такта (m/T). Проверка по
    интервалам между переходами: при истинном такте T все интервалы кратны T.
    Возвращает наибольшее m ≤ max_m, при котором интервалы ложатся на сетку m·(1/a)
    почти так же хорошо, как на сетку 1/a (короткие шумовые интервалы отбрасываются)."""
    if not a or intervals is None or len(intervals) < 10:
        return 1
    T0 = sr / a
    dd = np.asarray(intervals, dtype=float)
    dd = dd[dd >= 0.6 * T0]
    if dd.size < 10:
        return 1
    s1 = float(np.mean(np.cos(2 * np.pi * dd / T0)))
    if s1 < 0.3:
        return 1
    best = 1
    for m in range(2, max_m + 1):
        sm = float(np.mean(np.cos(2 * np.pi * dd / (m * T0))))
        if sm >= 0.8 * s1:
            best = m
    return best


def choose_baud(est: dict, sr: float | None = None) -> float:
    a = est.get("spectral_line")
    b = est.get("run_lengths")
    if a and b and est.get("spectral_line_snr_db", 0) > 15:
        m = round(a / b)
        if m >= 1 and abs(a / b - m) < 0.01 * m:
            # спектральная линия — гармоника такта; её частота измерена точнее, чем по переходам
            return a / m
    if b and est.get("run_lengths_fit", 0) > 0.7:
        # длительности участков между переходами хорошо ложатся на сетку кратных T — этой оценке
        # доверяем больше: спектральная линия может оказаться гармоникой (2/T, 3/T …)
        return b
    if a and sr and est.get("spectral_line_snr_db", 0) > 15:
        # оценка по переходам ненадёжна (шумовые переходы), но линия чёткая:
        # проверяем, не гармоника ли она, по сетке интервалов
        m = subharmonic_of_line(a, est.get("_intervals"), sr)
        est["line_harmonic_m"] = m
        return a / m
    if a and b:
        # согласование: если одна оценка кратна другой, берём большую (частые переходы — истинный такт)
        r = a / b
        if abs(r - round(r)) < 0.05 and round(r) >= 1:
            return a if round(r) > 1 else (a + b) / 2
        r2 = b / a
        if abs(r2 - round(r2)) < 0.05 and round(r2) >= 1:
            return b
        return a if est.get("spectral_line_snr_db", 0) > 20 else b
    return a or b or 0.0


def sample_symbols(feature: np.ndarray, sps_: float, levels: np.ndarray | None = None) -> tuple[np.ndarray, float]:
    """Выбор фазы тактов по максимальной разделимости отсчётов и выборка в центрах символов."""
    n_sym = int((len(feature) - 1) // sps_)
    if n_sym < 2:
        return np.array([]), 0.0
    best = None
    for ph in np.linspace(0, sps_, 16, endpoint=False):
        idx = (ph + sps_ / 2 + np.arange(n_sym) * sps_).astype(int)
        idx = idx[idx < len(feature)]
        v = feature[idx]
        if levels is not None and len(levels) > 1:
            d = np.min(np.abs(v[:, None] - levels[None, :]), axis=1)
            score = -float(np.mean(d))
        else:
            score = float(np.var(v))
        if best is None or score > best[0]:
            best = (score, ph, v)
    return best[2], best[1]


def otsu_1d(x: np.ndarray, nbins: int = 256) -> float:
    """Порог Оцу для одномерной выборки (разделение на два класса)."""
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size < 2 or np.ptp(x) == 0:
        return float(np.mean(x)) if x.size else 0.0
    h, edges = np.histogram(x, bins=nbins)
    c = 0.5 * (edges[1:] + edges[:-1])
    w0 = np.cumsum(h)
    w1 = w0[-1] - w0
    m0 = np.cumsum(h * c) / np.maximum(w0, 1)
    m1 = (np.sum(h * c) - np.cumsum(h * c)) / np.maximum(w1, 1)
    between = w0 * w1 * (m0 - m1) ** 2
    return float(c[int(np.argmax(between))])


def fsk_integrate_and_dump(y: np.ndarray, sr: float, f_levels: np.ndarray, sps_: float,
                           off_state: bool, n_phases: int = 16) -> tuple[np.ndarray, float, float]:
    """Некогерентный приём M-FSK: для каждого интервала символа энергия
    E_k = |Σ y·exp(-j2πf_k t)|² на каждой частоте f_k. Символ = argmax E_k.
    Если у сигнала есть паузы (несущая выключается), пауза решается по порогу
    Оцу на амплитуде √(max E_k). Фаза тактов выбирается по максимуму разброса √E_k
    (на границах символов энергия размазывается между соседними символами).
    Возвращает (символы, фаза, порог энергии); пауза кодируется числом len(f_levels)."""
    n = len(y)
    t = np.arange(n) / sr
    y = np.asarray(y, dtype=np.complex128)   # накопленные суммы в complex64 теряют точность
    cs = []
    for f in f_levels:
        z = y * np.exp(-2j * np.pi * f * t)
        cs.append(np.concatenate([[0.0 + 0.0j], np.cumsum(z)]))
    cs = np.array(cs)                       # (k, n+1)
    n_sym = int((n - 1) // sps_)
    best = None
    for ph in np.linspace(0, sps_, n_phases, endpoint=False):
        a = np.round(ph + np.arange(n_sym) * sps_).astype(int)
        b = np.round(ph + (np.arange(n_sym) + 1) * sps_).astype(int)
        ok = b <= n
        a, b = a[ok], b[ok]
        # окно — весь символ: при разносе тонов, кратном символьной скорости (обычный
        # выбор для FSK), тоны на полном интервале ортогональны и не «протекают» друг в друга
        a2, b2 = a, np.maximum(a + 1, b)
        E = np.abs(cs[:, b2] - cs[:, a2]) ** 2      # (k, n_sym)
        # На верной фазе каждый E_k резко двузначен (тон целиком есть или его нет),
        # и разброс максимален; на сдвинутой фазе энергия делится между соседними
        # символами. Среднее max E_k для этого не годится: при паузах оно почти не
        # зависит от фазы (что теряет символ с тоном, получает соседняя пауза).
        score = float(np.sum(np.var(np.sqrt(E), axis=1)))
        if best is None or score > best[0]:
            best = (score, ph, E)
    _, ph, E = best
    sym = np.argmax(E, axis=0)
    thr = 0.0
    if off_state:
        # Порог паузы — между уровнем шума и уровнем тона (среднее геометрическое).
        # Шум оценивается по «проигравшим» частотам: когда звучит один тон, энергия на
        # остальных — чистый шум (экспоненциальное распределение, медиана = среднее·ln 2).
        # Порог Оцу здесь не годится: пауз бывает доли процента, и Оцу делит пополам
        # основной пик тонов.
        Es = np.sort(E, axis=0)
        emax = Es[-1]
        n0 = float(np.median(Es[-2])) / math.log(2) + 1e-30
        s_lvl = float(np.median(emax))
        if s_lvl > 4 * n0:
            thr = math.sqrt(n0 * s_lvl)
        else:
            # тон едва выше шума: запасной вариант — порог Оцу по амплитуде
            thr = otsu_1d(np.sqrt(emax)) ** 2
        sym = np.where(emax < thr, len(f_levels), sym)
    return sym.astype(np.int64), float(ph), thr


def _refine_tone(y: np.ndarray, sr: float, mask_sym: np.ndarray, sps_: float, ph: float, f0: float,
                 half_width: float | None = None, n_grid: int = 201) -> float:
    """Частота тона по символам, отнесённым к нему: максимум суммы энергий
    Σ_i |Σ_n y_i[n]·exp(-j2πf n/sr)|² по всем таким символам (некогерентная сумма).
    Белый шум даёт ровный вклад по f, поэтому оценка не смещается к нулю (в отличие от
    среднего приращения фазы при низком отношении сигнал/шум)."""
    idx = np.flatnonzero(mask_sym)
    if idx.size == 0:
        return float(f0)
    m = max(0, int(sps_ / 8))
    L = int(sps_) - 2 * m
    if L < 2:
        return float(f0)
    rng = np.random.default_rng(0)
    if idx.size > 4000:
        idx = np.sort(rng.choice(idx, 4000, replace=False))
    starts = np.round(ph + idx * sps_).astype(int) + m
    starts = starts[starts + L <= len(y)]
    if starts.size == 0:
        return float(f0)
    seg = y[starts[:, None] + np.arange(L)[None, :]]          # (n_seg, L)
    if half_width is None:
        half_width = sr / sps_                                 # ± символьная скорость
    best_f = float(f0)
    for _ in range(2):                                         # грубо, затем точно
        fg = best_f + np.linspace(-half_width, half_width, n_grid)
        W = np.exp(-2j * np.pi * np.outer(np.arange(L), fg) / sr)   # (L, n_grid)
        E = np.sum(np.abs(seg @ W) ** 2, axis=0)
        best_f = float(fg[int(np.argmax(E))])
        half_width = 2.5 * (2 * half_width / (n_grid - 1))
    return best_f


def ask_integrate(env: np.ndarray, sps_: float, n_phases: int = 16) -> np.ndarray:
    """Средняя огибающая на внутренних 3/4 каждого символа; фаза тактов — по максимуму
    дисперсии символьных средних (на верной фазе символы не захватывают фронтов)."""
    n = len(env)
    cs = np.concatenate([[0.0], np.cumsum(env.astype(np.float64))])
    n_sym = int((n - 1) // sps_)
    m = max(0, int(sps_ / 8))
    best = None
    for ph in np.linspace(0, sps_, n_phases, endpoint=False):
        a = np.round(ph + np.arange(n_sym) * sps_).astype(int) + m
        b = np.round(ph + (np.arange(n_sym) + 1) * sps_).astype(int) - m
        ok = (b <= n) & (b > a)
        a, b = a[ok], b[ok]
        v = (cs[b] - cs[a]) / (b - a)
        sc = float(np.var(v))
        if best is None or sc > best[0]:
            best = (sc, v)
    return best[1]


def detect_oversampling(sym: np.ndarray, max_m: int = 8) -> tuple[int, float]:
    """Проверка, не взята ли скорость в m раз выше истинной. Тогда каждый истинный символ
    повторяется m раз, и все смены символа приходятся на одну и ту же позицию по модулю m.
    При верной скорости смены распределены по остаткам равномерно (≈ 1/m в каждом).
    Возвращает (m, доля смен в лучшем остатке); m = 1 — передискретизации нет."""
    sym = np.asarray(sym)
    tr = np.flatnonzero(sym[1:] != sym[:-1]) + 1
    if tr.size < 50:
        return 1, 0.0
    best_m, best_frac = 1, 0.0
    for m in range(2, max_m + 1):
        frac = float(np.bincount(tr % m, minlength=m).max() / tr.size)
        need = 1 / m + 0.6 * (1 - 1 / m)
        if frac >= need:
            best_m, best_frac = m, frac
    return best_m, best_frac


def demodulate(y: np.ndarray, sr: float, bw: float | None = None) -> DemodResult:
    """y — комплексный сигнал в основной полосе (несущая около нуля); bw — занятая полоса, Гц (если известна)."""
    R = DemodResult()
    env = np.abs(y).astype(np.float64)
    if env.max() <= 0:
        R.notes.append("Сигнал нулевой")
        return R
    k_smooth = max(1, int(sr / 20000)) if sr > 40000 else 1
    if k_smooth > 1:
        env = np.convolve(env, np.ones(k_smooth) / k_smooth, mode="same")
    # 1) есть ли состояние «несущая выключена»: участки, где огибающая ниже 30 % от типичной,
    #    идущие подряд не короче 8 отсчётов (одиночные провалы — шум)
    p90 = float(np.percentile(env, 90))
    low = env < 0.3 * p90
    off_state = False
    if low.any():
        d = np.diff(np.concatenate([[0], low.astype(np.int8), [0]]))
        st_, en_ = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        long_low = np.sum((en_ - st_)[(en_ - st_) >= 8])
        off_state = long_low >= max(16, 0.0005 * env.size)
    on = ~low if off_state else np.ones_like(env, dtype=bool)
    # 2) уровни амплитуды при включённой несущей (многоуровневая ASK)
    env_on = env[on]
    env_levels, env_sep = best_levels(env_on / env.max(), kmax=4, min_share=0.05)
    env_levels = env_levels * env.max()
    R.ask_separation = env_sep
    if off_state:
        env_levels = np.concatenate([[float(np.median(env[low]))], env_levels])
    R.has_off_state = bool(off_state)

    # мгновенная частота
    dph = np.angle(y[1:] * np.conj(y[:-1]))
    inst_f = np.concatenate([[0.0], dph * sr / (2 * np.pi)])
    lines = psk_lines(y[on] if on.sum() > 1000 else y, sr)
    R.psk_line_snr_db = {M: round(v[1], 1) for M, v in lines.items()}
    psk_like = any(lines[M][1] > 25 and lines[M][1] > lines[1][1] + 10 for M in (2, 4, 8))
    ksm0 = max(3, int(sr / bw)) if bw else 3
    # Сглаживание мгновенной частоты: начинаем с окна ~1/полоса; если уровни не
    # разделяются (медленная FSK с шумом), окно удваивается — до 1/8 самого длинного
    # допустимого символа. Для сигнала с признаками PSK окно не увеличивается:
    # сглаженные скачки фазы дали бы ложные «частоты».
    ksm_list = [ksm0]
    if not psk_like:
        k_max = max(ksm0, int(sr / MIN_BAUD / 8), 3)
        k_max = min(k_max, max(3, int(on.sum() // 400)))
        while ksm_list[-1] * 2 <= k_max:
            ksm_list.append(ksm_list[-1] * 2)
    f_levels, f_sep = (np.array([0.0]), 0.0)
    ksm, inst_f_s = ksm0, np.convolve(inst_f, np.ones(ksm0) / ksm0, mode="same")
    for k_try in ksm_list:
        inst_try = np.convolve(inst_f, np.ones(k_try) / k_try, mode="same")
        on_f = inst_try[on]
        if on_f.size <= 100:
            break
        lo_, hi_ = np.percentile(on_f, [0.2, 99.8])
        core = on_f[(on_f >= lo_) & (on_f <= hi_)]
        lv, sp_ = best_levels(core, kmax=8, min_sep=5.0, min_share=0.003)
        if k_try == ksm0 or len(lv) >= 2:
            f_levels, f_sep, ksm, inst_f_s = lv, sp_, k_try, inst_try
        if len(lv) >= 2:
            if k_try != ksm0:
                R.notes.append(f"FSK: уровни частоты разделились при сглаживании {k_try} отсч.")
            break
    R.fsk_separation = f_sep

    # Скачки фазы PSK дают выбросы мгновенной частоты, похожие на «тоны». Если в спектре
    # (y/|y|)^M есть сильная линия, которой нет в спектре самого сигнала, это PSK, а не FSK.
    is_fsk = len(f_levels) >= 2 and not psk_like
    if len(f_levels) >= 2 and psk_like:
        R.notes.append("Уровни мгновенной частоты отвергнуты: признаки PSK (линия в спектре M-й степени) — "
                       "это скачки фазы, а не тоны")
    if is_fsk:
        R.modulation = f"{len(f_levels)}-FSK" + (" с паузами (несущая включается и выключается)" if off_state else "")
        feat = np.where(on, inst_f_s, np.nan)
        feat_filled = np.where(on, inst_f_s, f_levels.min() - 2 * (np.ptp(f_levels) + 1)) if off_state else inst_f_s
        all_levels_q = np.concatenate([[f_levels.min() - 2 * (np.ptp(f_levels) + 1)], f_levels]) if off_state else f_levels
        labels = np.argmin(np.abs(feat_filled[:, None] - all_levels_q[None, :]), axis=1)
        est = estimate_baud_labels(labels, sr, min_run=max(2, ksm // 2))
        baud = choose_baud(est, sr)
        R.baud_methods = {k_: v_ for k_, v_ in est.items() if not str(k_).startswith("_")}
        if baud <= 0:
            R.notes.append("Не удалось оценить символьную скорость")
            return R
        sps_ = sr / baud
        all_levels = np.concatenate([[f_levels.min() - 2 * (np.ptp(f_levels) + 1)], f_levels]) if off_state else f_levels
        # Решение по символу: интегрирование на всём интервале символа (integrate-and-dump)
        # корреляцией с каждой найденной частотой. Это оптимальнее, чем одна выборка
        # мгновенной частоты в центре символа, и устойчиво к шуму.
        sym, ph, e_thr = fsk_integrate_and_dump(y, sr, f_levels, sps_, off_state)
        # Проверка и уточнение уровней по самим символам:
        #  - уровень, на котором почти нет символов вне пауз, — выброс шума, а не тон;
        #  - частота каждого тона уточняется средним приращением фазы на его символах
        #    (без смещения от сглаживания мгновенной частоты).
        for _it in range(2):
            pause_code = len(f_levels)
            n_on_sym = int(np.sum(sym != pause_code)) if off_state else len(sym)
            keep, refined = [], []
            for j, fj in enumerate(f_levels):
                cnt = int(np.sum(sym == j))
                if cnt < max(3, 0.002 * max(1, n_on_sym)):
                    continue
                keep.append(j)
                refined.append(_refine_tone(y, sr, sym == j, sps_, ph, fj))
            if len(keep) < len(f_levels):
                R.notes.append(f"FSK: отброшено уровней без символов: {len(f_levels) - len(keep)}")
            f_levels = np.array(sorted(refined))
            if len(f_levels) < 2:
                break
            sym, ph, e_thr = fsk_integrate_and_dump(y, sr, f_levels, sps_, off_state)
        if len(f_levels) >= 2:
            m_os, frac_os = detect_oversampling(sym)
            if m_os > 1:
                R.notes.append(f"FSK: скорость {baud:.6g} оказалась в {m_os} раза выше истинной "
                               f"({frac_os:.0%} смен символа на одной позиции из {m_os}); исправлено на {baud / m_os:.6g}")
                baud = baud / m_os
                sps_ = sr / baud
                sym, ph, e_thr = fsk_integrate_and_dump(y, sr, f_levels, sps_, off_state)
        if len(f_levels) < 2:
            # это не FSK: второй уровень мгновенной частоты оказался шумовым выбросом
            R.notes.append("Второй уровень частоты не подтвердился по символам: сигнал не FSK")
            R.baud_methods = {}
            is_fsk = False
        else:
            R.fsk_separation = f_sep
    if is_fsk:
        R.modulation = f"{len(f_levels)}-FSK" + (" с паузами (несущая включается и выключается)" if off_state else "")
        R.notes.append(f"FSK: решение интегрированием по символу, фаза тактов {ph:.2f} отсч., "
                       f"частоты тонов {', '.join(f'{v:.1f}' for v in f_levels)} Гц"
                       + (f", порог паузы по энергии {e_thr:.3g}" if off_state else ""))
        if off_state:
            R.alphabet = [f"f{j}" for j in range(len(f_levels))] + ["пауза"]
        else:
            R.alphabet = [f"f{j}" for j in range(len(f_levels))]
        R.levels = [float(x) for x in f_levels]
        R.symbols = sym.astype(np.int64)
        R.baud, R.samples_per_symbol = float(baud), float(sps_)
        return R

    psk_M = 0
    if not is_fsk:
        snr1 = lines[1][1]
        for M in (2, 4, 8):
            if lines[M][1] > 25 and lines[M][1] > snr1 + 10:
                psk_M = M
                break
    is_ask = len(env_levels) >= 2 and not is_fsk and not psk_M

    if psk_M:
        R.modulation = f"{psk_M}-PSK" + (" с паузами" if off_state else "")
        R.psk_order = psk_M
        f_line = lines[psk_M][0] / psk_M
        t = np.arange(len(y)) / sr
        yc = y * np.exp(-2j * np.pi * f_line * t)
        u = yc / (np.abs(yc) + 1e-12)
        # остаточная фаза: усреднение u^M
        ph0 = np.angle(np.mean(u[on] ** psk_M)) / psk_M if on.any() else 0.0
        u = u * np.exp(-1j * ph0)
        # признак переходов: любая смена фазы меняет I или Q; вес 1,7 исключает взаимную компенсацию
        feat = np.real(u) + 1.7 * np.imag(u)
        est = estimate_baud(feat, sr)
        baud = choose_baud(est, sr)
        R.baud_methods = {k_: v_ for k_, v_ in est.items() if not str(k_).startswith("_")}
        if baud <= 0:
            R.notes.append("Не удалось оценить символьную скорость")
            return R
        def _psk_sample(sps_loc: float) -> np.ndarray:
            n_sym = int((len(u) - 1) // sps_loc)
            best = None
            for phs in np.linspace(0, sps_loc, 16, endpoint=False):
                idx = (phs + sps_loc / 2 + np.arange(n_sym) * sps_loc).astype(int)
                idx = idx[idx < len(u)]
                v = u[idx]
                score = float(np.abs(np.mean(v ** psk_M)))
                if best is None or score > best[0]:
                    best = (score, v)
            v = best[1]
            ang = np.mod(np.angle(v) + np.pi / psk_M, 2 * np.pi)
            return (np.floor(ang / (2 * np.pi / psk_M)).astype(np.int64)) % psk_M

        sps_ = sr / baud
        sym = _psk_sample(sps_)
        m_os, frac_os = detect_oversampling(sym)
        if m_os > 1:
            R.notes.append(f"PSK: скорость {baud:.6g} оказалась в {m_os} раза выше истинной "
                           f"({frac_os:.0%} смен фазы на одной позиции из {m_os}); исправлено на {baud / m_os:.6g}")
            baud = baud / m_os
            sps_ = sr / baud
            sym = _psk_sample(sps_)
        R.symbols = sym
        R.differential_symbols = np.mod(np.diff(sym), psk_M)
        R.alphabet = [f"φ{j}" for j in range(psk_M)]
        R.baud, R.samples_per_symbol = float(baud), float(sps_)
        R.notes.append("Абсолютная фаза PSK определяется с точностью до поворота на 2π/M: "
                       "проверяйте и прямые, и разностные (дифференциальные) символы.")
        return R

    if is_ask:
        R.modulation = ("OOK (включение/выключение несущей)" if off_state and len(env_levels) == 2
                        else f"{len(env_levels)}-ASK")
        labels = np.argmin(np.abs(env[:, None] - env_levels[None, :]), axis=1)
        est = estimate_baud_labels(labels, sr, min_run=2)
        baud = choose_baud(est, sr)
        R.baud_methods = {k_: v_ for k_, v_ in est.items() if not str(k_).startswith("_")}
        if baud <= 0:
            R.notes.append("Не удалось оценить символьную скорость")
            return R
        sps_ = sr / baud
        # Решение по символу: средняя амплитуда на внутренней части каждого символа
        # (интегрирование), фаза тактов — по максимуму разброса символьных средних.
        # Уровни заново ищутся уже по символьным средним: промежуточные значения на
        # фронтах (из-за фильтра) больше не создают ложный «средний» уровень.
        v = ask_integrate(env, sps_)
        lv_sym, sep_sym = best_levels(v / (v.max() + 1e-30), kmax=4, min_sep=4.0, min_share=0.003)
        lv_sym = lv_sym * (v.max() + 1e-30)
        if len(lv_sym) >= 2:
            if len(lv_sym) != len(env_levels):
                R.notes.append(f"ASK: по символьным средним {len(lv_sym)} уровня амплитуды "
                               f"(по отдельным отсчётам было {len(env_levels)})")
            env_levels = lv_sym
            R.ask_separation = sep_sym
        R.modulation = ("OOK (включение/выключение несущей)" if off_state and len(env_levels) == 2
                        else f"{len(env_levels)}-ASK")
        sym = np.argmin(np.abs(v[:, None] - env_levels[None, :]), axis=1)
        m_os, frac_os = detect_oversampling(sym)
        if m_os > 1:
            R.notes.append(f"ASK: скорость {baud:.6g} оказалась в {m_os} раза выше истинной "
                           f"({frac_os:.0%} смен символа на одной позиции из {m_os}); исправлено на {baud / m_os:.6g}")
            baud = baud / m_os
            sps_ = sr / baud
            v = ask_integrate(env, sps_)
            sym = np.argmin(np.abs(v[:, None] - env_levels[None, :]), axis=1)
        R.levels = [float(x) for x in env_levels]
        R.symbols = sym.astype(np.int64)
        R.alphabet = [f"A{j}" for j in range(len(env_levels))]
        R.baud, R.samples_per_symbol = float(baud), float(sps_)
        return R

    R.modulation = "немодулированная несущая или модуляция не распознана"
    R.notes.append("Амплитуда, частота и фаза не делятся на устойчивые уровни: "
                   "это может быть чистая несущая, шум или аналоговая модуляция.")
    return R
