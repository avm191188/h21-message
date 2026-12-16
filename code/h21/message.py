"""
Генератор исходного текста послания «Просьба о помощи» на языке Н-21.

Все числа берутся из constants.py (с источниками), чтобы в послании не было
вручную перепечатанных значений. Результат — текст в формате .h21.
"""

from __future__ import annotations

import math

from . import constants as K


def _r(x: float) -> str:
    """Формат числа для приближённой записи ~..."""
    return f"{x:.6e}"


def build_message_script() -> str:
    L = []
    add = L.append

    add("# ============================================================")
    add("# Послание Н-21: «Мы — люди Земли. Просим выйти на связь и помочь»")
    add("# Блок 1 (стр. 1–3): мы разумны — счёт, арифметика, логика")
    add("# Блок 2 (стр. 4–10): единицы, химия жизни, кто мы и где мы")
    add("# Блок 3 (стр. 11–12): просьба о помощи, мы не угроза, как ответить")
    add("# ============================================================")

    # ---------------- Страница 1: счёт ----------------
    add("PAGE")
    add("# Счёт: n квадратиков = число n в двоичной записи")
    add("_ EQ #0")
    for n in range(1, 21):
        add(f"DOT*{n} EQ #{n}")

    # ---------------- Страница 2: арифметика и логика ----------------
    add("PAGE")
    add("# Действия, затем «да/нет», затем неизвестное и дроби")
    for s in ["#1 PLUS #1 EQ #2", "#2 PLUS #3 EQ #5", "#7 PLUS #6 EQ #13",
              "#5 MINUS #3 EQ #2", "#13 MINUS #6 EQ #7",
              "#3 TIMES #4 EQ #12", "#7 TIMES #6 EQ #42",
              "#12 DIV #4 EQ #3", "#42 DIV #6 EQ #7",
              "#2 POW #3 EQ #8", "#2 POW #10 EQ #1024",
              ".",
              "#2 PLUS #2 EQ #4 _ YES", "#2 PLUS #2 EQ #5 _ NO", "#2 PLUS #2 NEQ #5 _ YES",
              "#3 LT #5 _ YES", "#5 LT #3 _ NO", "#5 GT #3 _ YES",
              ".",
              "#2 PLUS Q EQ #5 _ Q EQ #3", "#3 TIMES Q EQ #12 _ Q EQ #4",
              ".",
              "#1 DIV #2 EQ 0b0.1", "#3 DIV #4 EQ 0b0.11", "#5 DIV #4 EQ 0b1.01",
              "#1 DIV #3 APPROX 0b0.0101010101",
              "#3 MINUS #5 EQ MINUS #2"]:
        add(s)

    # ---------------- Страница 3: простые числа, разложение, приближённая запись ----------------
    add("PAGE")
    add("# Простые числа; разложение на множители (подсказка: 49051 = 181 × 271 — размер этой страницы)")
    primes = [p for p in range(2, 200) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
    row, rows = [], []
    width = 0
    for p in primes:
        cw = len(bin(p)) - 2
        if width + cw + (1 if row else 0) > 45:
            rows.append(row)
            row, width = [], 0
        if row:
            width += 1
        row.append(f"#{p}")
        width += cw
    rows.append(row)
    for r in rows[:6]:
        add(" _ ".join(r))
    add(".")
    for s in ["#6 EQ #2 TIMES #3", "#15 EQ #3 TIMES #5", "#91 EQ #7 TIMES #13",
              "#49051 EQ #181 TIMES #271",
              ".",
              "#1000000 APPROX ~1e6",
              "#1000 APPROX ~1000/4",
              "#1000000 APPROX ~1e6/4"]:
        add(s)

    # ---------------- Страница 4: водород, единицы длины и времени, параметры сигнала ----------------
    add("PAGE")
    add("# Водород: переход спинов, излучённая волна. Её длина — LEN, её период — TIM")
    add("FIG hydrogen 12")
    add("HYD TIMES TIM EQ #1")
    add("LEN DIV TIM EQ HYD TIMES LEN")
    add(".")
    add("# Сигнал: несущая = 9/8 частоты водорода; длительность одной двоичной цифры = 2^24 TIM")
    add(f"SIGNAL EQ #{K.CARRIER_RATIO[0]} DIV #{K.CARRIER_RATIO[1]} TIMES HYD")
    add(f"B0 _ B1 EQ #2 POW #{K.BIT_PERIODS_LOG2} TIMES TIM")
    add(f"B1 MINUS B0 EQ HYD DIV #2 POW #{K.BIT_PERIODS_LOG2}")

    # ---------------- Страница 5: атомы, состав нуклеотидов ----------------
    add("PAGE")
    add("# Атомы: номер элемента = число электронов. Затем состав частей ДНК")
    add("FIG atoms 7")
    add("ELEM #1 EQ HYD")
    add(".")
    order = [1, 6, 7, 8, 15]
    for g in ["A", "T", "G", "C", "SUGAR", "PHOS"]:
        f = K.NUCLEOTIDE_FORMULAS[g]
        parts = [f"#{f[z]} ELEM #{z}" for z in order if z in f]
        add(f"{g} EQ " + " PLUS ".join(parts))
    add(".")
    add("DNA EQ PHOS PLUS SUGAR PLUS A _ T _ G _ C")

    # ---------------- Страница 6: ДНК ----------------
    add("PAGE")
    add("# Двойная спираль; пары A–T и G–C; длина генома человека (T2T-CHM13)")
    add("FIG dna 14")
    add("A PLUS T _ G PLUS C _ YES")
    add("A PLUS G _ T PLUS C _ NO")
    add(f"HUMAN DNA APPROX #{K.GENOME_BP} TIMES A _ T _ G _ C")

    # ---------------- Страница 7: человек ----------------
    add("PAGE")
    add("# Человек, его рост, численность человечества (ООН, 2024)")
    add("FIG human 16")
    add(f"#{K.HUMAN_HEIGHT_MIN_LEN} TIMES LEN LT HUMAN LT #{K.HUMAN_HEIGHT_MAX_LEN} TIMES LEN")
    add(f"WE APPROX #{K.WORLD_POPULATION} TIMES HUMAN")
    add("WE ARROW SIGNAL ARROW YOU")

    # ---------------- Страница 8: Солнечная система ----------------
    add("PAGE")
    add("# Звезда, 8 планет, мы на третьей. Расстояние Земля–Солнце, год, размеры")
    add("FIG solar 12")
    add("STAR _ PLANET TIMES #8")
    add("EARTH EQ PLANET #3 _ WE")
    add(f"EARTH ARROW STAR APPROX ~{_r(K.to_len(K.AU))} LEN")
    add(f"YEAR APPROX ~{_r(K.to_tim(K.YEAR_S))} TIM")
    add(f"STAR APPROX ~{_r(K.to_len(2 * K.SUN_RADIUS_KM * 1000))} LEN")
    add(f"EARTH APPROX ~{_r(K.to_len(K.PLANETS[K.EARTH_INDEX][1] * 1000))} LEN")

    # ---------------- Страница 9: карта пульсаров ----------------
    add("PAGE")
    add("# Карта 13 пульсаров (проекция на плоскость Галактики), вправо — центр Галактики")
    add("FIG pulsars 26")
    add(f"STAR ARROW CENTER APPROX ~{_r(K.to_len(K.GALACTIC_CENTER_KPC * K.KPC))}/8 LEN")

    # ---------------- Страница 10: таблица пульсаров ----------------
    add("PAGE")
    add("# Для каждого пульсара: номер, период в TIM; расстояние и высота над плоскостью Галактики в LEN")
    for idx, p in enumerate(K.PULSARS, start=1):
        name, ra, dec, nu, d, derr, l, b = p
        period = round(K.pulsar_period_tim(nu))
        add(f"#{idx} PULSAR #{period} TIM")
        d_len = K.to_len(d * K.KPC)
        z_len = K.to_len(d * K.KPC * math.sin(math.radians(b)))
        zs = ("MINUS " if z_len < 0 else "") + f"~{_r(abs(z_len))}/8"
        add(f"_ ~{_r(d_len)}/8 LEN _ {zs} LEN")

    # Страница об астероиде (сценарий угрозы) из послания убрана по решению автора:
    # про астероид ничего не передаётся. Рисунки fig_asteroid / fig_help и константы
    # SCENARIO_* остаются в библиотеке, но в послании не используются.

    # ---------------- Страница 11: просьба ----------------
    add("PAGE")
    add("# Обмен сигналами; просим помощи. Мы не угроза для вас")
    # Знак HELP вводится примером (слепая проверка ИИ 12.12.2026 показала, что без
    # примера его читают как «мир» или «связь»). Варианты, которые не сработали:
    #   1) вопрос 7×6 = Q и ответ 42 от вас — прочитан как «понимание/связь»;
    #   2) «дали / отняли» (WE ▪ _ YOU ▪▪ ARROW WE …) — прочитан как «диалог»: стрелка между
    #      WE и YOU в послании везде означает передачу сигнала.
    # Поэтому по решению автора HELP показан на рисунке про людей, без WE/YOU и без стрелок:
    # человек не достаёт до предмета, второй стоит рядом — HELP NO; второй поднимает
    # первого, и тот достаёт — HELP YES (рисунок fig_lift).
    # По замечанию автора (13.12.2026: на fig_lift один человечек стоит над другим, а не рядом)
    # используется вариант fig_lift_side: помощник стоит на земле рядом и поднимает человека
    # на руках. Рисунок fig_lift остаётся в библиотеке.
    # По второму замечанию автора (13.12.2026: закрашенный чёрный квадрат-предмет можно
    # принять за чёрную дыру) используется вариант fig_lift_tree: предмет — плод на дереве,
    # помощник стоит рядом и подсаживает человека руками-ступенькой. fig_lift и
    # fig_lift_side остаются в библиотеке.
    add("FIG lift_tree 10")
    add("FIG contact 16")
    add("YOU HELP WE Q")
    add("WE DANGER YOU _ NO")
    add("WE HELP YOU _ YES")

    # ---------------- Страница 12: как ответить ----------------
    add("PAGE")
    add("# Как ответить: тот же язык, та же частота; мы ждём")
    add("YOU SIGNAL ARROW EARTH Q")
    add(f"SIGNAL EQ #{K.CARRIER_RATIO[0]} DIV #{K.CARRIER_RATIO[1]} TIMES HYD")
    add(f"B0 _ B1 EQ #2 POW #{K.BIT_PERIODS_LOG2} TIMES TIM")
    add(".")
    add("YOU SIGNAL EQ #181 TIMES #271 _ YES")
    add("YOU SIGNAL EQ Q _ YES")
    add(".")
    add("WE ARROW SIGNAL ARROW YOU")
    add("YOU ARROW SIGNAL ARROW WE _ Q")
    add("YOU HELP WE Q")
    return "\n".join(L) + "\n"
