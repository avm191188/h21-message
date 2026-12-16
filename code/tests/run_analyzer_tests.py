"""
Проверка дешифратора на тестовых сигналах с известным содержимым.
Запуск:  python tests/run_analyzer_tests.py [папка_с_сигналами] [папка_для_отчётов]
"""
from __future__ import annotations

import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from h21.analyzer.analyze import run  # noqa: E402
from h21.analyzer.loaders import load  # noqa: E402
from h21.converter import canonical_text, compile_script  # noqa: E402

PATTERN_TOPICS = {"числа", "растр", "текст", "математика", "константы", "язык Н-21"}


def has(rep, topic=None, contains=None, level=None):
    for f in rep.findings:
        if topic and f.topic != topic:
            continue
        if level and f.level != level:
            continue
        if contains and contains not in f.text:
            continue
        return True
    return False


def main(sig_dir: str, out_root: str) -> int:
    cases = [
        ("t1_h21_reply.wav", {}, "h21"),
        ("t2_ook_primes_raster.cf32", {"sample_rate": 48000}, "ook"),
        ("t3_dbpsk_text.cs16", {"sample_rate": 48000}, "psk"),
        ("t4_4fsk_fibonacci.wav", {}, "fsk"),
        ("t5_raster.bin", {}, "raster"),
        ("t6_unary_math_pi.txt", {}, "math"),
        ("t7_noise.wav", {}, "noise"),
        ("t8_numbers.txt", {}, "primes"),
        ("t9_numbers.txt", {}, "consts"),
        ("t10_random.bin", {}, "random"),
    ]
    results = []
    for fn, kw, kind in cases:
        t0 = time.time()
        out = os.path.join(out_root, os.path.splitext(fn)[0])
        L = load(os.path.join(sig_dir, fn), **kw)
        rep = run(L, out)
        checks = []
        if kind == "h21":
            exp_pages = canonical_text(compile_script(open(os.path.join(sig_dir, "t1_h21_reply.expected.h21"), encoding="utf-8").read()))
            exp = "".join("PAGE\n" + "\n".join(p) + "\n" for p in exp_pages)
            checks.append(("расшифровано как Н-21", has(rep, "язык Н-21")))
            checks.append(("текст совпал с отправленным полностью", rep.h21_text == exp))
        elif kind == "ook":
            checks.append(("модуляция OOK", has(rep, "демодуляция", "OOK")))
            checks.append(("маяк из простых чисел", has(rep, "числа", "простых чисел [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]")))
            checks.append(("блоки 2419 = 41 × 59", has(rep, "разделители и кадры", "41 × 59")))
            checks.append(("растр шириной 41", has(rep, "растр", "ширине 41")))
            checks.append(("дрейф ≈ 2,5 Гц/с", has(rep, "дрейф", "Гц/с")))
        elif kind == "psk":
            checks.append(("модуляция 2-PSK", has(rep, "демодуляция", "2-PSK")))
            checks.append(("текст прочитан", has(rep, "текст", "CALLING EARTH")))
            checks.append(("цифры π в тексте", has(rep, "константы", "π")))
            checks.append(("простые числа в тексте", has(rep, "числа", "простые")))
        elif kind == "fsk":
            checks.append(("модуляция 4-FSK", has(rep, "демодуляция", "4-FSK")))
            checks.append(("числа Фибоначчи в 16-битных словах", has(rep, "числа", "Фибоначчи")))
        elif kind == "raster":
            checks.append(("растр шириной 41", has(rep, "растр", "ширине 41")))
        elif kind == "math":
            checks.append(("отношение a + b = c", has(rep, "математика", "a + b = c")))
            checks.append(("52 бита π", has(rep, "константы", "π")))
        elif kind in ("noise", "random"):
            strong = [f for f in rep.findings if f.level == "сильная" and f.topic in PATTERN_TOPICS]
            checks.append(("нет ложных закономерностей", not strong))
        elif kind == "primes":
            checks.append(("простые числа", has(rep, "числа", "простые")))
        elif kind == "consts":
            for c in ("mp/me", "1/α", "π", "водорода"):
                checks.append((f"константа {c}", has(rep, "числа", c)))
        ok = all(c[1] for c in checks)
        results.append({"file": fn, "ok": ok, "checks": checks, "seconds": round(time.time() - t0, 1)})
        print(f"{'OK ' if ok else 'НЕТ'} {fn} ({time.time() - t0:.1f} с)")
        for name, v in checks:
            print(f"     {'✓' if v else '✗'} {name}")
    with open(os.path.join(out_root, "test_results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=1)
    passed = sum(r["ok"] for r in results)
    print(f"Итого: {passed} из {len(results)} тестов пройдено")
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "test_signals",
                  sys.argv[2] if len(sys.argv) > 2 else "test_reports"))
