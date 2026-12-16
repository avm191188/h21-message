"""
Дешифратор (анализатор) неизвестного сигнала: от сырой записи до найденных закономерностей.

Честное ограничение: «расшифровать любой сигнал» невозможно в принципе — сигнал может быть
зашифрован, сжат, аналоговым или просто не нести смысла. Этот инструмент делает то,
что делается на практике: находит несущую, снимает модуляцию, восстанавливает символы
и ищет в них структуру, отличая её от случайности. Если ответ придёт на языке Н-21,
он расшифровывается полностью.
"""

from __future__ import annotations

import json
import math
import os
from dataclasses import asdict, dataclass, field

import numpy as np

from . import demod as D
from . import patterns as P
from . import spectral as S
from .loaders import Loaded


@dataclass
class Finding:
    level: str      # "сильная", "умеренная", "слабая", "информация"
    topic: str
    text: str


@dataclass
class Report:
    source: str
    notes: list[str] = field(default_factory=list)
    findings: list[Finding] = field(default_factory=list)
    sections: dict = field(default_factory=dict)
    images: list[str] = field(default_factory=list)
    h21_text: str | None = None

    def add(self, level: str, topic: str, text: str) -> None:
        self.findings.append(Finding(level, topic, text))


# ---------------------------------------------------------------------------
# Графика
# ---------------------------------------------------------------------------

def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def plot_spectrum(sp: S.SpectralReport, path: str) -> None:
    plt = _plt()
    fig, ax = plt.subplots(2, 1, figsize=(11, 7))
    ax[0].plot(sp.freqs, 10 * np.log10(sp.psd + 1e-30), lw=0.7)
    for pk in sp.peaks[:8]:
        ax[0].axvline(pk.freq, color="r", alpha=0.3, lw=0.8)
    ax[0].set_xlabel("частота, Гц" + (" (относительно центра записи)" if sp.is_iq else ""))
    ax[0].set_ylabel("СПМ, дБ")
    ax[0].set_title("Спектр мощности")
    if sp.spec is not None:
        ext = [sp.spec_t[0], sp.spec_t[-1], sp.spec_f[0], sp.spec_f[-1]]
        ax[1].imshow(10 * np.log10(sp.spec + 1e-30), aspect="auto", origin="lower", extent=ext, cmap="viridis")
        ax[1].set_xlabel("время, с")
        ax[1].set_ylabel("частота, Гц")
        ax[1].set_title(f"Спектрограмма; дрейф главной компоненты {sp.drift_hz_per_s:.4g} Гц/с (R² = {sp.drift_r2:.2f})")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def save_raster(bits: np.ndarray, width: int, path: str, scale: int = 3) -> None:
    from PIL import Image
    h = bits.size // width
    a = bits[: h * width].reshape(h, width)
    img = np.where(a > 0, 0, 255).astype(np.uint8)
    im = Image.fromarray(img, mode="L")
    s = max(1, min(scale, 1200 // max(width, h)))
    im = im.resize((width * s, h * s), Image.NEAREST)
    im.save(path)


def plot_symbol_stats(sym: np.ndarray, acf: list, path: str, title: str) -> None:
    plt = _plt()
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.5))
    n = min(len(sym), 600)
    ax[0].step(np.arange(n), sym[:n], where="mid", lw=0.8)
    ax[0].set_title(f"{title}: первые {n} символов")
    if acf:
        ax[1].bar([a[0] for a in acf], [a[2] for a in acf])
        ax[1].set_title("Лаги с наибольшей автокорреляцией (z-оценка)")
        ax[1].set_xlabel("лаг, символов")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Анализ символов
# ---------------------------------------------------------------------------

def analyze_symbols(sym: np.ndarray, alphabet: list, rep: Report, out_dir: str, tag: str,
                    raw_text: str | None = None) -> None:
    sec: dict = {}
    n = len(sym)
    k = int(sym.max()) + 1 if n else 0
    counts = np.bincount(sym, minlength=k).tolist() if n else []
    sec["length"] = n
    sec["alphabet"] = [str(a) for a in alphabet][:64]
    sec["counts"] = counts[:64]
    if n < 16:
        rep.add("информация", "символы", f"Слишком мало символов для анализа: {n}")
        rep.sections[tag] = sec
        return
    H1 = P.shannon(counts)
    Hmax = math.log2(max(2, len([c for c in counts if c > 0])))
    sec["entropy_bits_per_symbol"] = round(H1, 4)
    sec["entropy_max"] = round(Hmax, 4)
    be = P.block_entropies(sym)
    sec["block_entropies"] = [round(x, 4) for x in be]
    if len(be) >= 2:
        rates = [be[0]] + [be[i] - be[i - 1] for i in range(1, len(be))]
        sec["entropy_rate_estimates"] = [round(x, 4) for x in rates]
        h = rates[-1]
        if h < 0.8 * H1:
            rep.add("сильная" if h < 0.5 * H1 else "умеренная", "энтропия",
                    f"Условная энтропия падает с {H1:.3f} до {h:.3f} бит/символ при учёте {len(be) - 1} предыдущих "
                    f"символов: следующий символ заметно предсказуем по предыдущим — это не белый шум.")
        else:
            rep.add("информация", "энтропия",
                    f"Энтропия {H1:.3f} из {Hmax:.3f} бит/символ; учёт предыдущих символов почти не снижает её "
                    f"({h:.3f}) — по коротким контекстам поток неотличим от случайного.")
    cr = P.compress_ratios(sym)
    sec["compression"] = cr
    if cr["lzma"] < 0.7 * cr["lzma_перемешано"]:
        rep.add("сильная", "сжатие", f"LZMA сжимает поток до {cr['lzma']:.3f} от исходного, а перемешанный — "
                f"только до {cr['lzma_перемешано']:.3f}: в потоке есть длинные повторы и порядок.")
    acf = P.autocorr_periods(sym)
    sec["autocorrelation"] = [{"lag": a, "match": round(m, 4), "z": round(z, 1)} for a, m, z in acf]
    if acf and acf[0][2] > 8:
        lags = [a for a, _, z in acf if z > 8]
        rep.add("сильная" if acf[0][2] > 30 else "умеренная", "повторы",
                f"Поток совпадает сам с собой при сдвигах {lags[:6]} символов (z до {acf[0][2]:.0f}): "
                f"возможная длина кадра, строки растра или повтор всего послания.")
    plot_symbol_stats(sym, acf, os.path.join(out_dir, f"{tag}_symbols.png"), tag)
    rep.images.append(f"{tag}_symbols.png")

    # серии и разделители
    delims = P.find_delimiters(sym)
    sec["delimiters"] = []
    for d in delims:
        mc_len, mc = d.lengths.most_common(1)[0]
        sec["delimiters"].append({"what": d.description, "blocks": d.blocks,
                                  "common_lengths": d.lengths.most_common(5)})
        if d.blocks >= 3 and mc >= 2 and mc_len >= 8:
            fac = P.factorize(mc_len) if mc_len > 1 else [mc_len]
            semi = len(fac) == 2
            rep.add("сильная" if mc / d.blocks > 0.5 else "умеренная", "разделители и кадры",
                    f"Разделитель «{d.description}» делит поток на {d.blocks} блоков; {mc} из них длиной {mc_len} "
                    f"= {' × '.join(map(str, fac))}" + (" — произведение двух простых: вероятно, растр." if semi else "."))
    # заголовок: общий префикс блоков
    if delims:
        d = delims[0]
        blocks = [sym[b:e] for b, e in d.block_slices if e - b > 0]
        if len(blocks) >= 3:
            pref = 0
            m = min(len(b) for b in blocks)
            while pref < m and all(b[pref] == blocks[0][pref] for b in blocks):
                pref += 1
            sec["common_block_prefix_len"] = pref
            if pref >= 8:
                rep.add("умеренная", "заголовки", f"Все {len(blocks)} блоков начинаются с одинаковых {pref} символов — "
                        f"похоже на заголовок или синхрослово.")
            first = blocks[0]
            if len(blocks) > 3 and len(first) != d.lengths.most_common(1)[0][0]:
                rep.add("информация", "заголовки", f"Первый блок ({len(first)} символов) отличается по длине от "
                        f"основных — возможно, преамбула или маяк.")

    # числа внутри потока
    streams = P.extract_number_streams(sym, delims)
    sec["number_streams"] = {}
    for name, vals in streams.items():
        if len(vals) < 4:
            continue
        found = P.analyze_numbers(vals[:5000], name)
        # длинный ряд из одинаковых длин — не интересен как «закономерность»
        sec["number_streams"][name] = {"count": len(vals), "preview": vals[:20],
                                       "findings": [asdict(f) for f in found]}
        for f in found:
            if f.kind == "постоянный":
                continue
            lvl = "сильная" if f.kind in ("простые числа", "Фибоначчи", "квадраты", "кубы", "треугольные",
                                          "факториалы", "степени двойки") else "умеренная"
            rep.add(lvl, "числа", f"{name}: {f.kind} — {f.detail}. Начало: {f.values_preview[:10]}")
        # участок из подряд идущих простых чисел (например, маяк 2, 3, 5, 7, 11, …)
        st, seq = P.longest_consecutive_primes(vals)
        if len(seq) >= 5:
            rep.add("сильная", "числа", f"{name}: с позиции {st} — {len(seq)} подряд идущих простых чисел "
                    f"{seq[:20]}{'…' if len(seq) > 20 else ''}. Случайно такое не возникает: это маяк разумного происхождения.")

    # арифметические отношения в «предложениях»
    if delims and sym.max() <= 2:
        d = delims[0]
        tokens_per_block = []
        for b, e in d.block_slices[:2000]:
            v_, l_ = P.runs(sym[b:e])
            maj = 1
            tokens_per_block.append([int(x) for x, s_ in zip(l_, v_) if s_ == maj])
        rel = P.find_arithmetic_relations(tokens_per_block)
        sec["arithmetic_relations"] = rel
        for r in rel[:3]:
            rep.add("сильная", "математика", f"В блоках тройки чисел (длины серий) связаны отношением {r}")

    # двоичный поток: растры, длина слова, текст, константы
    bin_streams = []
    if k == 2:
        bin_streams.append(("весь поток", sym))
    if k == 3 and delims:
        # поток с паузами: отдельно — содержимое блоков
        pass
    if delims:
        d = delims[0]
        common = d.lengths.most_common(1)[0][0]
        blks = [sym[b:e] for b, e in d.block_slices if e - b == common]
        if blks and set(np.unique(blks[0]).tolist()) <= {0, 1} and common >= 16:
            bin_streams.append((f"блок длиной {common}", blks[0]))
            if len(blks) >= 2:
                # голосование одинаковых блоков (повторы), если они похожи
                arr = np.stack(blks)
                agree = np.mean(arr == arr[0])
                if agree > 0.9:
                    voted = (arr.mean(axis=0) > 0.5).astype(np.int64)
                    bin_streams.append((f"блок длиной {common}, голосование {len(blks)} копий", voted))
    sec["rasters"] = []
    for label, bits in bin_streams:
        cands = P.raster_candidates(bits.astype(np.int64))
        for i, c in enumerate(cands[:3]):
            fn = f"{tag}_raster_{len(sec['rasters'])}_{c['width']}x{c['height']}.png"
            save_raster(bits, c["width"], os.path.join(out_dir, fn))
            rep.images.append(fn)
            c2 = dict(c, source=label, image=fn)
            sec["rasters"].append(c2)
        if cands and cands[0]["z"] > 10:
            c = cands[0]
            rep.add("сильная" if c["z"] > 30 else "умеренная", "растр",
                    f"{label}: при ширине {c['width']} строки картинки похожи друг на друга (совпадение "
                    f"{c['score']:.3f}, z = {c['z']:.0f}; {c['why']}" + ("; длина = произведение двух простых" if c["semiprime"] else "")
                    + f"). Картинка: {sec['rasters'][-len(cands[:3])]['image']}")
    if k == 2:
        wl = P.word_length_scan(sym.astype(np.int64))
        sec["word_lengths"] = [{kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in r.items()} for r in wl[:6]]
        if wl and wl[0]["gain_per_bit"] > 0.05:
            rep.add("умеренная", "длина слова", f"Наиболее вероятная длина слова {wl[0]['w']} бит (сдвиг {wl[0]['offset']}): "
                    f"энтропия слов на {wl[0]['gain_bits_per_word']:.2f} бита ниже, чем у перемешанного потока.")
        tc = P.text_candidates(sym.astype(np.int64))
        sec["text_candidates"] = tc
        if tc and tc[0]["printable"] > 0.9 and tc[0]["letters"] > 0.6:
            rep.add("сильная", "текст", f"Поток читается как текст ({tc[0]['w']}-битный код, сдвиг {tc[0]['offset']}, "
                    f"{'старший' if tc[0]['msb_first'] else 'младший'} бит первым): «{tc[0]['preview'][:120]}»")
            words_ = P.bits_to_words(sym.astype(np.int64), tc[0]["w"], tc[0]["offset"], tc[0]["msb_first"])
            decoded = bytes(int(x) for x in words_ if x < 256).decode("latin-1")
            with open(os.path.join(out_dir, f"{tag}_text.txt"), "w", encoding="utf-8") as f:
                f.write(decoded)
            rep.images.append(f"{tag}_text.txt")
            for c in P.search_constants_digits(decoded):
                if c["chance_expected"] < 0.01:
                    rep.add("сильная", "константы", f"В тексте найдено {c['digits_matched']} цифр числа {c['constant']} "
                            f"(случайно ожидается {c['chance_expected']:.1e}).")
            nums = [int(t) for t in decoded.replace(".", " ").split() if t.isdigit()]
            st, seq = P.longest_consecutive_primes(nums)
            if len(seq) >= 5:
                rep.add("сильная", "числа", f"В тексте подряд идущие простые числа: {seq}")
            z = P.zipf_fit(decoded.split())
            if z:
                sec["zipf_text_words"] = {kk: vv for kk, vv in z.items() if kk != "top"}
        cb = P.search_constants_bits(sym.astype(np.int64))
        sec["constants_bits"] = cb
        for c in cb:
            if c["chance_expected"] < 0.01:
                rep.add("сильная", "константы", f"В потоке найдено {c['bits_matched']} бит двоичной записи {c['constant']} "
                        f"({c['form']}) с позиции {c['position']}; случайно ожидается {c['chance_expected']:.1e} таких совпадений.")
        # перебор длин слов как чисел: подряд идущие члены известных рядов
        nws = P.numeric_word_scan(sym.astype(np.int64))
        sec["numeric_words"] = nws[:10]
        for r in nws[:3]:
            rep.add("сильная", "числа",
                    f"При чтении потока {r['w']}-битными числами (сдвиг {r['offset']}, "
                    f"{'старший' if r['msb_first'] else 'младший'} бит первым) {r['run']} чисел подряд — "
                    f"ряд «{r['sequence']}», начиная с {r['term_index']}-го члена: {r['values'][:12]}"
                    f"{' …' if r['run'] > 12 else ''} (случайно ожидается {r['expected_by_chance']:.1e}).")
        # слова наилучшей длины как числа
        if wl:
            w = wl[0]["w"]
            words = P.bits_to_words(sym.astype(np.int64), w, wl[0]["offset"]).tolist()
            found = P.analyze_numbers([float(x) for x in words[:3000]], f"{w}-битные слова")
            sec["word_numbers"] = {"w": w, "preview": words[:20], "findings": [asdict(f) for f in found]}
            for f in found:
                if f.kind != "постоянный":
                    rep.add("сильная" if f.kind in P.SEQUENCES else "умеренная", "числа",
                            f"{w}-битные слова: {f.kind} — {f.detail}. Начало: {words[:10]}")
    if raw_text:
        cd = P.search_constants_digits(raw_text)
        sec["constants_digits"] = cd
        for c in cd:
            if c["chance_expected"] < 0.01:
                rep.add("сильная", "константы", f"В цифрах текста найдено {c['digits_matched']} знаков {c['constant']} "
                        f"(случайно ожидается {c['chance_expected']:.1e}).")
        words = [w for w in raw_text.split() if w]
        z = P.zipf_fit(words)
        if z:
            sec["zipf_words"] = z
            rep.add("информация", "словарь", f"Слова текста: {z['types']} разных из {z['tokens']}; наклон Ципфа "
                    f"{z['slope']:.2f} (у естественных языков около −1), R² = {z['r2']:.2f}.")

    # иерархия: Re-Pair
    rp = P.repair(sym.tolist(), max_rules=300, max_len=20_000)
    sec["repair"] = rp
    shuffled = np.random.default_rng(3).permutation(sym[:20_000]).tolist()
    rp_s = P.repair(shuffled, max_rules=300, max_len=20_000)
    sec["repair_shuffled"] = {k_: rp_s[k_] for k_ in ("final_len", "rules", "max_depth")}
    if rp["final_len"] < 0.6 * rp_s["final_len"] or rp["max_depth"] >= rp_s["max_depth"] + 4:
        rep.add("умеренная", "иерархия", f"Грамматика Re-Pair: {rp['rules']} правил, глубина вложенности "
                f"{rp['max_depth']} (у перемешанного потока {rp_s['max_depth']}); после сжатия {rp['final_len']} символов "
                f"против {rp_s['final_len']} — повторяющиеся «слова» вложены друг в друга.")
    # Ципф по правилам/блокам
    if delims:
        d = delims[0]
        toks = [tuple(sym[b:e].tolist()) for b, e in d.block_slices]
        z = P.zipf_fit(toks)
        if z:
            sec["zipf_blocks"] = {kk: vv for kk, vv in z.items() if kk != "top"}
            if -1.4 < z["slope"] < -0.6 and z["r2"] > 0.85:
                rep.add("умеренная", "словарь", f"Частоты блоков-«слов» подчиняются закону Ципфа: наклон {z['slope']:.2f}, "
                        f"R² = {z['r2']:.2f} ({z['types']} разных слов) — признак языковой структуры.")
    rep.sections[tag] = sec


# ---------------------------------------------------------------------------
# Попытка расшифровать как Н-21
# ---------------------------------------------------------------------------

def try_h21(stream: str, rep: Report, out_dir: str) -> bool:
    from ..converter import decode_symbols, bitmap_to_image
    try:
        res = decode_symbols(stream)
    except Exception as exc:  # не Н-21 или слишком искажено
        rep.sections["h21"] = {"ok": False, "reason": str(exc)[:300]}
        return False
    if not res.pages:
        rep.sections["h21"] = {"ok": False, "reason": "страниц не найдено"}
        return False
    unknown = sum(p.unknown_cells for p in res.pages)
    rep.h21_text = res.text()
    for i, bm in enumerate(res.report.pages, 1):
        fn = f"h21_page_{i:02d}.png"
        bitmap_to_image(bm, 2, border=2).save(os.path.join(out_dir, fn))
        rep.images.append(fn)
    with open(os.path.join(out_dir, "h21_decoded.h21"), "w", encoding="utf-8") as f:
        f.write(rep.h21_text)
    rep.sections["h21"] = {"ok": True, "pages": len(res.pages), "unknown_cells": unknown,
                           "copies": res.report.copies, "factor": res.report.factor_note}
    rep.add("сильная", "язык Н-21", f"Сигнал расшифрован как послание на языке Н-21: {len(res.pages)} страниц "
            f"({res.report.factor_note}), нераспознанных ячеек {unknown}. Текст — h21_decoded.h21.")
    return True


# ---------------------------------------------------------------------------
# Главная функция
# ---------------------------------------------------------------------------

def run(L: Loaded, out_dir: str, max_seconds: float | None = None) -> Report:
    os.makedirs(out_dir, exist_ok=True)
    rep = Report(source=L.source, notes=list(L.notes))
    rep.add("информация", "ограничение", "Расшифровать произвольный сигнал невозможно гарантированно: он может быть "
            "зашифрован, сжат, аналоговым или бессмысленным. Ниже — что удалось установить объективно, с оценкой "
            "вероятности случайного совпадения.")

    if L.kind == "numbers":
        found = P.analyze_numbers(L.numbers, "входной числовой ряд")
        rep.sections["numbers"] = {"count": len(L.numbers), "findings": [asdict(f) for f in found]}
        for f in found:
            rep.add("сильная" if f.kind in P.SEQUENCES else "умеренная", "числа", f"{f.kind}: {f.detail}")
        if all(float(x).is_integer() for x in L.numbers):
            rel = P.find_arithmetic_relations([[int(x) for x in L.numbers]])
            rep.sections["numbers"]["arithmetic_relations"] = rel
            for r in rel[:3]:
                rep.add("умеренная", "математика", f"Соседние тройки чисел: {r}")
        _write(rep, out_dir)
        return rep

    if L.kind == "symbols":
        sym = L.symbols
        if L.alphabet == ["0", "1", "_"]:
            stream = "".join("01_"[x] for x in sym)
            try_h21(stream, rep, out_dir)
        raw_text = L.raw_bytes.decode("utf-8", errors="replace") if (L.raw_bytes and L.alphabet != ["0", "1"]) else None
        analyze_symbols(sym, L.alphabet, rep, out_dir, "symbols", raw_text=raw_text)
        _write(rep, out_dir)
        return rep

    # ---- отсчёты сигнала ----
    x = L.samples
    sr = L.sample_rate
    if max_seconds and len(x) > max_seconds * sr:
        x = x[: int(max_seconds * sr)]
        rep.notes.append(f"Анализируются первые {max_seconds:g} с записи")
    sp = S.analyze_spectrum(x, sr, L.is_iq)
    plot_spectrum(sp, os.path.join(out_dir, "spectrum.png"))
    rep.images.append("spectrum.png")
    rep.sections["spectrum"] = {
        "sample_rate": sr, "duration_s": round(sp.duration_s, 3), "is_iq": L.is_iq,
        "peaks": [asdict(p) for p in sp.peaks[:10]],
        "occupied_band_hz": sp.occupied_band, "drift_hz_per_s": sp.drift_hz_per_s, "drift_r2": sp.drift_r2,
        "narrowband": sp.narrowband,
    }
    if not sp.peaks:
        rep.add("информация", "спектр", "Узкополосных компонент выше шума (≥10 дБ) не найдено: "
                "в записи шум либо очень широкополосный сигнал.")
    else:
        pk = sp.peaks[0]
        abs_f = (L.center_freq + pk.freq) if L.center_freq is not None else None
        rep.add("сильная" if pk.snr_db > 20 else "умеренная", "спектр",
                f"Главная компонента {pk.freq:.3f} Гц" + (f" (абсолютная {abs_f / 1e6:.6f} МГц)" if abs_f else "")
                + f", превышение над шумом {pk.snr_db:.1f} дБ, ширина {pk.bw_hz:.3g} Гц. "
                  f"Занятая полоса {sp.occupied_band[0]:.1f}…{sp.occupied_band[1]:.1f} Гц.")
        if sp.drift_r2 > 0.5 and abs(sp.drift_hz_per_s) * sp.duration_s > (sp.spec_f[1] - sp.spec_f[0]):
            rep.add("умеренная", "дрейф", f"Линейный дрейф частоты {sp.drift_hz_per_s:.4g} Гц/с (R² = {sp.drift_r2:.2f}) — "
                    f"типично для допплеровского сдвига из-за вращения и движения передатчика/приёмника.")
        if abs_f:
            ratio = abs_f / P.CONSTANTS["частота водорода, Гц"]
            fr = __import__("fractions").Fraction(ratio).limit_denominator(16)
            if abs(float(fr) - ratio) < 1e-6 * ratio:
                rep.add("сильная", "константы", f"Частота несущей = {fr.numerator}/{fr.denominator} частоты водорода "
                        f"(отклонение {abs(float(fr) - ratio) / ratio:.1e}) — выбор частоты от водородной линии.")
            elif abs(ratio - math.pi) < 1e-4 * math.pi:
                rep.add("сильная", "константы", "Частота несущей = π × частота водорода.")
    # перенос на нулевую частоту и демодуляция
    lo, hi = sp.occupied_band
    if sp.peaks:
        center = (lo + hi) / 2 if (hi - lo) < 0.4 * sr else sp.peaks[0].freq
        bw = max(hi - lo, 4 * sp.peaks[0].bw_hz, 8 * sr / max(1, len(x)) * 1000)
        drift = sp.drift_hz_per_s if sp.drift_r2 > 0.5 else 0.0
        y, sr2 = S.to_baseband(x, sr, center, drift, bw * 1.3)
        dm = D.demodulate(y, sr2, bw)
        # Второй проход: полоса, оценённая по спектру, может быть уже, чем нужно для
        # найденной символьной скорости (у FSK по Карсону ≈ разнос тонов + 2·скорость).
        # Слишком узкий фильтр «съедает» короткие посылки на краях пауз.
        if dm.symbols is not None and dm.baud > 0:
            is_f = "FSK" in dm.modulation and len(dm.levels) >= 2
            span = (max(dm.levels) - min(dm.levels)) if is_f else 0.0
            need = span + 2.5 * dm.baud
            if need > bw * 1.3 * 1.05 and need < 0.9 * (sr if L.is_iq else sr / 2) * 2:
                c2 = center + ((max(dm.levels) + min(dm.levels)) / 2 if is_f else 0.0)
                y2, sr3 = S.to_baseband(x, sr, c2, drift, need)
                dm2 = D.demodulate(y2, sr3, need)
                if (dm2.symbols is not None and len(dm2.alphabet) == len(dm.alphabet)
                        and abs(dm2.baud - dm.baud) < 0.01 * dm.baud):
                    dm2.notes.insert(0, f"Повторная демодуляция с полосой {need:.0f} Гц (вместо {bw * 1.3:.0f} Гц) "
                                        f"по найденной скорости {dm.baud:.4g} символ/с")
                    dm, y, sr2, center, bw = dm2, y2, sr3, c2, need
                else:
                    dm.notes.append(f"Пробная демодуляция с полосой {need:.0f} Гц не подтвердила параметры — "
                                    f"оставлен первый вариант")
        rep.sections["demodulation"] = {
            "center_hz": center, "bandwidth_hz": bw, "drift_compensated_hz_per_s": drift, "baseband_rate": sr2,
            "modulation": dm.modulation, "baud": dm.baud, "levels": dm.levels, "alphabet": dm.alphabet,
            "psk_line_snr_db": dm.psk_line_snr_db, "fsk_separation": dm.fsk_separation,
            "ask_separation": dm.ask_separation, "baud_methods": dm.baud_methods, "notes": dm.notes,
            "symbols": int(len(dm.symbols)) if dm.symbols is not None else 0,
        }
        rep.add("сильная" if dm.symbols is not None else "информация", "демодуляция",
                f"Модуляция: {dm.modulation}; символьная скорость {dm.baud:.4g} символ/с; "
                f"символов получено: {0 if dm.symbols is None else len(dm.symbols)}.")
        if dm.symbols is not None and len(dm.symbols) > 16:
            sym = dm.symbols
            with open(os.path.join(out_dir, "symbols.txt"), "w", encoding="ascii") as f:
                if dm.has_off_state and len(dm.alphabet) == 3:
                    f.write("".join("01_"[s] for s in sym))
                else:
                    f.write(" ".join(map(str, sym.tolist())) if len(dm.alphabet) > 10 else
                            "".join(str(s) for s in sym.tolist()))
            # Н-21: две частоты + паузы
            if dm.has_off_state and len(dm.alphabet) == 3:
                stream = "".join("01_"[s] for s in sym)
                if not try_h21(stream, rep, out_dir):
                    try_h21("".join("10_"[s] for s in sym), rep, out_dir)
            analyze_symbols(sym, dm.alphabet, rep, out_dir, "demod")
            k = len(dm.alphabet)
            if not dm.has_off_state and k > 2 and (k & (k - 1)) == 0:
                # M-ичные символы → по log2(M) бит (старший бит первым), анализ двоичного потока
                nb = int(math.log2(k))
                bits = ((sym[:, None] >> np.arange(nb - 1, -1, -1)[None, :]) & 1).reshape(-1)
                rep.notes.append(f"{k}-ичные символы развернуты в биты по {nb} (старший первым) для поиска чисел и текста")
                analyze_symbols(bits.astype(np.int64), ["0", "1"], rep, out_dir, "demod_bits")
            if dm.differential_symbols is not None:
                analyze_symbols(dm.differential_symbols, dm.alphabet, rep, out_dir, "demod_diff")
    _write(rep, out_dir)
    return rep


ORDER = {"сильная": 0, "умеренная": 1, "слабая": 2, "информация": 3}


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and (math.isinf(o) or math.isnan(o)):
        return str(o)
    return o


def _write(rep: Report, out_dir: str) -> None:
    rep.findings.sort(key=lambda f: ORDER.get(f.level, 9))
    with open(os.path.join(out_dir, "report.json"), "w", encoding="utf-8") as f:
        json.dump(_jsonable({"source": rep.source, "notes": rep.notes,
                             "findings": [asdict(x) for x in rep.findings],
                             "sections": rep.sections, "images": rep.images}), f, ensure_ascii=False, indent=1)
    lines = [f"# Отчёт анализа сигнала", "", f"Источник: `{os.path.basename(rep.source)}`", ""]
    for n in rep.notes:
        lines.append(f"- {n}")
    lines += ["", "## Находки", ""]
    for fd in rep.findings:
        lines.append(f"- **[{fd.level}] {fd.topic}.** {fd.text}")
    if rep.h21_text:
        lines += ["", "## Текст, расшифрованный как Н-21", "", "```", rep.h21_text.strip()[:6000], "```"]
    if rep.images:
        lines += ["", "## Иллюстрации", ""]
        for im in rep.images:
            lines.append(f"- {im}")
    with open(os.path.join(out_dir, "report.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
