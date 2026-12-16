"""
python -m h21.analyzer ФАЙЛ [опции]

Примеры:
  python -m h21.analyzer reply.wav --out report_dir
  python -m h21.analyzer capture.cf32 --sr 2.4e6 --center 1597.956e6 --out report_dir
  python -m h21.analyzer capture.wav --iq --out report_dir        (стерео WAV как I/Q)
  python -m h21.analyzer bits.txt --out report_dir
  python -m h21.analyzer data.bin --out report_dir
  python -m h21.analyzer numbers.txt --out report_dir
"""
import argparse
import sys

from .analyze import run
from .loaders import load


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="h21.analyzer", description="Анализ неизвестного сигнала")
    ap.add_argument("file")
    ap.add_argument("--out", default="analysis")
    ap.add_argument("--kind", choices=["wav", "iq", "npy", "text", "bin"], default=None)
    ap.add_argument("--sr", type=float, default=None, help="частота дискретизации (для I/Q и .npy)")
    ap.add_argument("--iq-format", choices=["cf32", "cs16", "cu8", "cs8"], default=None)
    ap.add_argument("--iq", action="store_true", help="стерео WAV трактовать как I/Q")
    ap.add_argument("--center", type=float, default=None, help="центральная частота записи, Гц")
    ap.add_argument("--max-seconds", type=float, default=None)
    a = ap.parse_args(argv)
    L = load(a.file, kind=a.kind, sample_rate=a.sr, iq_format=a.iq_format, as_iq=a.iq, center_freq=a.center)
    rep = run(L, a.out, a.max_seconds)
    print(open(f"{a.out}/report.md", encoding="utf-8").read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
