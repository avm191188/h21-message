"""
Спектральный анализ: поиск несущих и узкополосных компонент, оценка допплеровского дрейфа,
перенос выбранной компоненты на нулевую частоту.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import signal as sps


@dataclass
class Peak:
    freq: float          # Гц (для I/Q — относительно центра записи)
    snr_db: float        # превышение над медианным уровнем шума
    bw_hz: float         # ширина по уровню −10 дБ от пика
    power: float


@dataclass
class SpectralReport:
    sample_rate: float
    is_iq: bool
    duration_s: float
    noise_floor: float
    peaks: list[Peak] = field(default_factory=list)
    occupied_band: tuple[float, float] | None = None
    drift_hz_per_s: float = 0.0
    drift_r2: float = 0.0
    freqs: np.ndarray | None = None
    psd: np.ndarray | None = None
    spec_t: np.ndarray | None = None
    spec_f: np.ndarray | None = None
    spec: np.ndarray | None = None
    narrowband: bool = False


def analytic(x: np.ndarray) -> np.ndarray:
    if np.iscomplexobj(x):
        return x.astype(np.complex64)
    return sps.hilbert(x.astype(np.float64)).astype(np.complex64)


def psd(x: np.ndarray, sr: float, nfft: int | None = None):
    n = len(x)
    if nfft is None:
        nfft = int(2 ** min(18, max(8, int(math.log2(max(256, n // 16))))))
    f, p = sps.welch(x, fs=sr, nperseg=min(nfft, n), return_onesided=not np.iscomplexobj(x),
                     scaling="density", detrend=False)
    if np.iscomplexobj(x):
        f = np.fft.fftshift(f)
        p = np.fft.fftshift(p)
    return f, p


def find_peaks(f: np.ndarray, p: np.ndarray, min_snr_db: float = 10.0, max_peaks: int = 20) -> tuple[list[Peak], float]:
    floor = float(np.median(p)) + 1e-30
    pdb = 10 * np.log10(p / floor + 1e-30)
    df = float(f[1] - f[0]) if len(f) > 1 else 1.0
    idx, props = sps.find_peaks(pdb, height=min_snr_db, distance=3, prominence=min_snr_db / 2)
    peaks = []
    for i in idx:
        lvl = pdb[i] - 10
        lo = i
        while lo > 0 and pdb[lo] > lvl:
            lo -= 1
        hi = i
        while hi < len(pdb) - 1 and pdb[hi] > lvl:
            hi += 1
        peaks.append(Peak(float(f[i]), float(pdb[i]), float((hi - lo) * df), float(p[i])))
    peaks.sort(key=lambda q: -q.snr_db)
    return peaks[:max_peaks], floor


def occupied_band(f: np.ndarray, p: np.ndarray, above_db: float = 10.0, max_gap_frac: float = 0.03) -> tuple[float, float]:
    """Занятая полоса вокруг главной компоненты: участки спектра (сглаженного), превышающие
    медианный уровень шума на above_db дБ и связанные с главным пиком через разрывы не шире
    max_gap_frac от всей полосы записи."""
    floor = np.median(p) + 1e-30
    k = max(1, len(p) // 2000)
    ps = np.convolve(p, np.ones(k) / k, mode="same") if k > 1 else p
    above = ps > floor * 10 ** (above_db / 10)
    if not above.any():
        return float(f[0]), float(f[-1])
    i0 = int(np.argmax(ps))
    gap = max(2, int(max_gap_frac * len(f)))
    lo = hi = i0
    j, miss = i0, 0
    while j > 0 and miss <= gap:
        j -= 1
        if above[j]:
            lo, miss = j, 0
        else:
            miss += 1
    j, miss = i0, 0
    while j < len(f) - 1 and miss <= gap:
        j += 1
        if above[j]:
            hi, miss = j, 0
        else:
            miss += 1
    return float(f[lo]), float(f[hi])


def spectrogram(x: np.ndarray, sr: float, nperseg: int | None = None):
    n = len(x)
    if nperseg is None:
        nperseg = int(2 ** max(6, min(14, int(math.log2(max(64, n // 200))))))
    f, t, s = sps.spectrogram(x, fs=sr, nperseg=nperseg, noverlap=nperseg // 2,
                              return_onesided=not np.iscomplexobj(x), mode="psd")
    if np.iscomplexobj(x):
        f = np.fft.fftshift(f)
        s = np.fft.fftshift(s, axes=0)
    return f, t, s


def estimate_drift(f: np.ndarray, t: np.ndarray, s: np.ndarray, f0: float, half_band: float) -> tuple[float, float]:
    """Линейный дрейф частоты компоненты около f0: по положению максимума в каждом срезе
    спектрограммы (только по срезам, где компонента заметно выше шума). Возвращает (Гц/с, R²)."""
    m = (f >= f0 - half_band) & (f <= f0 + half_band)
    if m.sum() < 3 or len(t) < 4:
        return 0.0, 0.0
    sub = s[m]
    fs = f[m]
    floor = np.median(s)
    pk = sub.argmax(axis=0)
    val = sub.max(axis=0)
    ok = val > 10 * floor
    if ok.sum() < 4:
        return 0.0, 0.0
    # уточнение максимума параболой
    fr = []
    for j in np.where(ok)[0]:
        i = pk[j]
        if 0 < i < len(fs) - 1:
            a, b, c = np.log(sub[i - 1, j] + 1e-30), np.log(sub[i, j] + 1e-30), np.log(sub[i + 1, j] + 1e-30)
            den = a - 2 * b + c
            off = 0.5 * (a - c) / den if den != 0 else 0.0
            fr.append(fs[i] + off * (fs[1] - fs[0]))
        else:
            fr.append(fs[i])
    tt = t[ok]
    fr = np.array(fr)
    A = np.vstack([tt, np.ones_like(tt)]).T
    coef, res, *_ = np.linalg.lstsq(A, fr, rcond=None)
    pred = A @ coef
    ss_res = float(np.sum((fr - pred) ** 2))
    ss_tot = float(np.sum((fr - fr.mean()) ** 2)) + 1e-30
    return float(coef[0]), max(0.0, 1 - ss_res / ss_tot)


def analyze_spectrum(x: np.ndarray, sr: float, is_iq: bool) -> SpectralReport:
    z = x
    f, p = psd(z, sr)
    peaks, floor = find_peaks(f, p)
    rep = SpectralReport(sample_rate=sr, is_iq=is_iq, duration_s=len(x) / sr, noise_floor=floor,
                         peaks=peaks, freqs=f, psd=p)
    lo, hi = occupied_band(f, p)
    # несколько сильных узких линий (тоны FSK) — полоса должна охватывать их все
    strong = [pk for pk in peaks if peaks and pk.snr_db >= max(12.0, peaks[0].snr_db - 35.0)]
    if len(strong) >= 2:
        fmin = min(pk.freq for pk in strong)
        fmax = max(pk.freq for pk in strong)
        # запас по краям — по типичной (медианной) ширине линий: широкий «пьедестал»
        # под группой тонов не должен раздувать полосу до всей записи
        margin = max(0.15 * (fmax - fmin), 4 * float(np.median([pk.bw_hz for pk in strong])))
        lo, hi = min(lo, fmin - margin), max(hi, fmax + margin)
        lo, hi = max(lo, float(f[0])), min(hi, float(f[-1]))
    rep.occupied_band = (float(lo), float(hi))
    sf, st, ss = spectrogram(z, sr)
    rep.spec_f, rep.spec_t, rep.spec = sf, st, ss
    if peaks:
        width = max(peaks[0].bw_hz * 4, (sf[1] - sf[0]) * 8)
        rep.drift_hz_per_s, rep.drift_r2 = estimate_drift(sf, st, ss, peaks[0].freq, width)
        bw = rep.occupied_band[1] - rep.occupied_band[0]
        rep.narrowband = bw < 0.05 * sr
    return rep


def to_baseband(x: np.ndarray, sr: float, f0: float, drift: float = 0.0, bw: float | None = None,
                max_rate_factor: float = 8.0) -> tuple[np.ndarray, float]:
    """Перенос компоненты f0 (с линейным дрейфом drift Гц/с) на нулевую частоту, фильтрация
    полосы bw и прореживание. Возвращает (комплексный сигнал, новая частота дискретизации)."""
    z = analytic(x)
    t = np.arange(len(z)) / sr
    ph = 2 * np.pi * (f0 * t + 0.5 * drift * t * t)
    y = z * np.exp(-1j * ph).astype(np.complex64)
    if bw is None or bw <= 0:
        return y, sr
    cutoff = min(0.45 * sr, bw / 2 * 1.2)
    sos = sps.butter(6, cutoff, fs=sr, output="sos")
    y = sps.sosfiltfilt(sos, y.real) + 1j * sps.sosfiltfilt(sos, y.imag)
    dec = int(max(1, sr // (max_rate_factor * bw)))
    if dec > 1:
        y = y[::dec]
        sr = sr / dec
    return y.astype(np.complex64), sr
