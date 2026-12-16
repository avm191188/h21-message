"""
Рисунки послания. Каждая функция получает ширину и высоту области рисования (в пикселях)
и возвращает Canvas. Все размеры и расстояния, где это заявлено, взяты из constants.py.
"""

from __future__ import annotations

import math

from . import constants as K
from .glyphs import CELL
from .raster import Canvas
from .script import int_to_cells


def _label(cv: Canvas, cells: list[str], cx: float, cy: float) -> None:
    """Подпись, центрированная в точке (cx, cy)."""
    w = len(cells) * CELL - 1
    x = int(round(cx - w / 2))
    y = int(round(cy - 2))
    cv.clear_box(x - 1, y - 1, x + w, y + 5)
    cv.cells(cells, x, y)


# ---------------------------------------------------------------------------
# 1. Атом водорода: переход между параллельными и антипараллельными спинами
#    (как на пластинке «Пионера»), излучение волны; одна длина волны = LEN.
# ---------------------------------------------------------------------------

def fig_hydrogen(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    cy = 24
    r_orb = 15

    def atom(cx: float, electron_up: bool) -> None:
        cv.disk(cx, cy, 2.5)                     # протон
        cv.circle(cx, cy, r_orb)                 # орбита электрона
        ex, ey = cx, cy - r_orb
        cv.disk(ex, ey, 2)                       # электрон
        # спин протона — вверх
        cv.arrow(cx + 6, cy + 4, cx + 6, cy - 6, head=3)
        # спин электрона: вверх (параллельно) или вниз (антипараллельно)
        if electron_up:
            cv.arrow(ex + 6, ey + 5, ex + 6, ey - 5, head=3)
        else:
            cv.arrow(ex + 6, ey - 5, ex + 6, ey + 5, head=3)

    atom(28, True)
    atom(92, False)
    cv.cells(["ARROW"], 55, cy - 2)
    _label(cv, ["HYD"], 28, cy + r_orb + 9)
    _label(cv, ["HYD"], 92, cy + r_orb + 9)

    # излучённая волна: ровно одна длина волны между засечками
    x0, x1 = 128, 248
    wy = cy
    cv.wave(x0, wy, x1 - x0, 9, 1.0)
    cv.line(x0, wy - 14, x0, wy + 14)
    cv.line(x1, wy - 14, x1, wy + 14)
    cv.arrow(118, wy, 126, wy, head=3)
    # размерная скобка под волной
    by = wy + 20
    cv.line(x0, by, x1, by)
    cv.line(x0, by - 3, x0, by + 3)
    cv.line(x1, by - 3, x1, by + 3)
    _label(cv, ["LEN"], (x0 + x1) / 2, by + 8)
    _label(cv, ["TIM"], (x0 + x1) / 2, wy - 18)
    return cv


# ---------------------------------------------------------------------------
# 2. Атомы элементов жизни: H(1), C(6), N(7), O(8), P(15) — ядро и электроны по оболочкам 2, 8, 8
# ---------------------------------------------------------------------------

def fig_atoms(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    zs = [1, 6, 7, 8, 15]
    cy = 17
    xs = [24, 74, 128, 184, 240]
    for z, cx in zip(zs, xs):
        cv.disk(cx, cy, 2.5)
        shells = []
        left = z
        for cap in (2, 8, 8):
            if left <= 0:
                break
            n = min(cap, left)
            shells.append(n)
            left -= n
        for si, n in enumerate(shells):
            r = 6 + 5 * si
            cv.circle(cx, cy, r)
            for k in range(n):
                t = 2 * math.pi * k / n - math.pi / 2
                cv.disk(cx + r * math.cos(t), cy + r * math.sin(t), 1.2)
        _label(cv, ["ELEM"] + ["_"] + int_to_cells(z), cx, cy + 22)
    return cv


# ---------------------------------------------------------------------------
# 3. Двойная спираль ДНК с парами оснований A–T и G–C
# ---------------------------------------------------------------------------

def fig_dna(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    cy = h / 2 - 4
    amp = 22
    x0, x1 = 40, w - 10
    turns = 2.5
    pts1, pts2 = [], []
    n = (x1 - x0) * 3
    for i in range(n + 1):
        x = x0 + (x1 - x0) * i / n
        ph = 2 * math.pi * turns * i / n
        pts1.append((x, cy - amp * math.sin(ph)))
        pts2.append((x, cy + amp * math.sin(ph)))
    cv.polyline(pts1)
    cv.polyline(pts2)
    # перекладины — пары оснований
    pairs = [("A", "T"), ("G", "C"), ("T", "A"), ("C", "G")]
    rungs = 20
    for k in range(rungs):
        i = int((k + 0.5) * n / rungs)
        x, ya = pts1[i]
        _, yb = pts2[i]
        if abs(ya - yb) > 8:
            cv.line(x, min(ya, yb) + 2, x, max(ya, yb) - 2)
    # подписи пар оснований на нескольких перекладинах (выше и ниже спирали)
    for k, (a, b) in enumerate(pairs):
        xm = x0 + 14 + k * (x1 - x0 - 28) / 3
        _label(cv, [a], xm, cy - amp - 9)
        _label(cv, [b], xm, cy + amp + 9)
    _label(cv, ["DNA"], 16, cy)
    return cv


# ---------------------------------------------------------------------------
# 4. Человек со шкалой роста: деления через 1 LEN (масштаб 1 LEN = 8 пикселей).
#    Фигура высотой 8 LEN ≈ 1,69 м; в тексте страницы — неравенство 7 < рост < 9 LEN.
# ---------------------------------------------------------------------------

def fig_human(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    unit = 8
    base = h - 6
    top = base - 8 * unit
    cx = 120

    def person(cx: float, height_units: float) -> None:
        hgt = height_units * unit
        t = base - hgt
        head_r = hgt * 0.065
        cv.circle(cx, t + head_r, head_r)
        neck = t + 2 * head_r
        hip = t + hgt * 0.52
        cv.line(cx, neck, cx, hip)                                   # туловище
        cv.line(cx, neck + hgt * 0.08, cx - hgt * 0.2, hip - hgt * 0.02)   # руки
        cv.line(cx, neck + hgt * 0.08, cx + hgt * 0.2, hip - hgt * 0.02)
        cv.line(cx, hip, cx - hgt * 0.12, base)                       # ноги
        cv.line(cx, hip, cx + hgt * 0.12, base)

    person(cx, 8)
    person(cx + 40, 7.6)
    # шкала роста
    sx = 70
    cv.line(sx, top, sx, base)
    for k in range(9):
        y = base - k * unit
        cv.line(sx - 3, y, sx + 3, y)
    cv.line(sx - 5, base, cx + 60, base)              # уровень земли
    _label(cv, ["LEN"], sx - 14, base - unit / 2)
    _label(cv, int_to_cells(8), sx - 16, top)
    _label(cv, ["HUMAN"], cx + 20, top - 8)
    # ДНК рядом с человеком
    _label(cv, ["DNA"], cx + 80, base - 4 * unit)
    cv.arrow(cx + 72, base - 4 * unit, cx + 56, base - 4 * unit, head=3)
    return cv


# ---------------------------------------------------------------------------
# 5. Солнечная система: Солнце и 8 планет; размеры планет ~ корень из диаметра,
#    наша (третья) планета выделена и подписана.
# ---------------------------------------------------------------------------

def fig_solar(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    cy = h / 2 + 3
    # Солнце — дуга у левого края
    rs = h * 0.75
    cv.ellipse(-rs + 22, cy, rs, rs, t0=-math.pi / 2.6, t1=math.pi / 2.6)
    for i in range(6):
        cv.line(10, cy - 18 + i * 7, 16, cy - 18 + i * 7)
    _label(cv, ["STAR"], 8, 4)
    xs = [40, 62, 86, 110, 148, 192, 228, 254]
    dmax = math.sqrt(max(p[1] for p in K.PLANETS))
    for i, (name, diam, dist, per) in enumerate(K.PLANETS):
        r = 1.5 + 11.0 * math.sqrt(diam) / dmax
        x = xs[i]
        if i == K.EARTH_INDEX:
            cv.disk(x, cy, r)
            cv.circle(x, cy, r + 3)
            _label(cv, ["EARTH"], x, cy - 18)
            _label(cv, ["WE"], x, cy + 18)
        else:
            cv.circle(x, cy, max(r, 1.5))
            if i >= 4:
                cv.disk(x, cy, max(1.0, r * 0.3))
    # номера планет по порядку под каждой — двоичными цифрами
    for i, x in enumerate(xs):
        _label(cv, int_to_cells(i + 1), x, h - 4)
    return cv


# ---------------------------------------------------------------------------
# 6. Карта пульсаров: проекция на плоскость Галактики. Солнце в центре.
#    Направление к центру Галактики — вправо. Длина линии ∝ расстоянию (проекции d·cos b).
#    Номер у конца линии совпадает с номером строки таблицы на следующей странице.
# ---------------------------------------------------------------------------

PULSAR_LABEL_OFFSETS: dict[int, tuple[float, float]] = {}


def pulsar_map_geometry(w: int, h: int):
    cx, cy = w * 0.42, h / 2
    max_proj = max(K.pulsar_xyz_kpc(p[6], p[7], p[4])[0] ** 2 + K.pulsar_xyz_kpc(p[6], p[7], p[4])[1] ** 2
                   for p in K.PULSARS) ** 0.5
    scale = (h / 2 - 10) / max_proj        # пикселей на кпк
    return cx, cy, scale


def fig_pulsars(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    cx, cy, scale = pulsar_map_geometry(w, h)
    ends = []
    for idx, p in enumerate(K.PULSARS, start=1):
        x, y, z = K.pulsar_xyz_kpc(p[6], p[7], p[4])
        px, py = cx + x * scale, cy - y * scale     # y (l = 90°) — вверх
        cv.line(cx, cy, px, py)
        cv.disk(px, py, 1.5)
        ends.append((idx, px, py))
    # линия к центру Галактики (8,178 кпк) — выходит за край рисунка, со стрелкой
    cv.arrow(cx, cy, w - 18, cy, head=5)
    _label(cv, ["CENTER"], w - 8, cy)
    cv.disk(cx, cy, 3)                               # Солнце
    _label(cv, ["STAR"], cx - 10, cy + 9)
    # номера пульсаров — сначала все линии, затем подписи с обрамлением пустотой
    placed: list[tuple[float, float, float, float]] = []
    for idx, px, py in ends:
        cells = int_to_cells(idx)
        lw = len(cells) * CELL - 1
        ang = math.atan2(py - cy, px - cx)
        best = None
        for extra in range(0, 40, 2):
            for dang in (0, 0.35, -0.35, 0.7, -0.7, 1.2, -1.2):
                rr = 9 + extra
                lx = px + rr * math.cos(ang + dang) - lw / 2
                ly = py + rr * math.sin(ang + dang) - 2
                box = (lx - 1, ly - 1, lx + lw + 1, ly + 6)
                if box[0] < 0 or box[1] < 0 or box[2] >= w or box[3] >= h:
                    continue
                if any(not (box[2] < b[0] or box[0] > b[2] or box[3] < b[1] or box[1] > b[3]) for b in placed):
                    continue
                best = (lx, ly, box)
                break
            if best:
                break
        if best is None:
            raise RuntimeError(f"Не удалось разместить подпись пульсара {idx}")
        lx, ly, box = best
        placed.append(box)
        cv.clear_box(int(box[0]), int(box[1]), int(box[2]), int(box[3]))
        cv.cells(cells, int(round(lx)), int(round(ly)))
        PULSAR_LABEL_OFFSETS[idx] = (lx, ly)
    return cv


# ---------------------------------------------------------------------------
# 7. СЦЕНАРИЙ: орбита астероида пересекает орбиту Земли.
#    Масштаб: 1 а.е. = 24 пикселя. Орбиты Меркурия–Марса — окружности радиусом,
#    равным среднему расстоянию (NASA). Орбита астероида — эллипс a = 1,8 а.е., e = 0,45.
# ---------------------------------------------------------------------------

def fig_asteroid(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    au = 24.0
    sx, sy = 92, h / 2
    cv.disk(sx, sy, 3)
    _label(cv, ["STAR"], sx, sy + 9)
    for i in range(4):
        r = K.PLANETS[i][2] / K.PLANETS[K.EARTH_INDEX][2] * au
        cv.circle(sx, sy, r, dash=0 if i == K.EARTH_INDEX else 2)
    # точка удара — Земля на своей орбите, правее Солнца
    a = K.SCENARIO_ORBIT_A_AU * au
    e = K.SCENARIO_ORBIT_E
    b = a * math.sqrt(1 - e * e)
    # эллипс с фокусом в Солнце, перигелий направлен вправо
    ecx = sx - a * e
    cv.ellipse(ecx, sy, a, b, dash=3)
    # точка пересечения с орбитой Земли (r = 1 а.е.): r = a(1-e²)/(1+e cos ν)
    nu = math.acos((K.SCENARIO_ORBIT_A_AU * (1 - e * e) / 1.0 - 1) / e)
    ix, iy = sx + au * math.cos(nu), sy - au * math.sin(nu)
    cv.disk(ix, iy, 2.5)
    cv.circle(ix, iy, 6)
    _label(cv, ["IMPACT"], ix + 14, iy - 8)
    # астероид — на своей орбите, ближе к афелию, со стрелкой движения
    t = math.radians(120)
    axp, ayp = ecx + a * math.cos(t), sy - b * math.sin(t)
    cv.disk(axp, ayp, 2.5)
    t2 = math.radians(95)
    cv.arrow(axp + 3, ayp - 1, ecx + a * math.cos(t2) - 2, sy - b * math.sin(t2) + 1, head=4)
    _label(cv, ["ASTEROID"], axp - 12, ayp - 9)
    _label(cv, ["EARTH"], ix - 12, iy + 10)
    # справа — земля → удар → ноль людей
    bx = 196
    cv.cells(["EARTH"], bx, int(sy) - 14)
    cv.cells(["PLUS"], bx + 8, int(sy) - 14)
    cv.cells(["ASTEROID"], bx + 16, int(sy) - 14)
    cv.cells(["ARROW"], bx + 24, int(sy) - 14)
    cv.cells(["DANGER"], bx + 32, int(sy) - 14)
    cv.cells(["HUMAN"], bx + 8, int(sy) + 2)
    cv.cells(["ARROW"], bx + 16, int(sy) + 2)
    cv.cells(int_to_cells(0), bx + 24, int(sy) + 2)
    return cv


# ---------------------------------------------------------------------------
# 8. Просьба о помощи: мы посылаем сигнал вам; вы отклоняете астероид; Земля цела.
# ---------------------------------------------------------------------------

def fig_help(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    cy = h / 2
    # наша система слева
    ex, ey = 30, cy
    cv.disk(ex, ey, 3)
    _label(cv, ["EARTH"], ex, ey + 10)
    _label(cv, ["WE"], ex, ey - 11)
    # ваша звезда справа
    yx, yy = w - 24, cy - 22
    cv.disk(yx, yy, 4)
    for k in range(8):
        t = 2 * math.pi * k / 8
        cv.line(yx + 6 * math.cos(t), yy + 6 * math.sin(t), yx + 9 * math.cos(t), yy + 9 * math.sin(t))
    _label(cv, ["YOU"], yx, yy + 15)
    # сигнал от нас к вам — волна
    cv.wave(42, cy - 22, yx - 60, 3, 9)
    cv.arrow(yx - 22, cy - 22, yx - 14, cy - 22, head=3)
    _label(cv, ["SIGNAL"], (42 + yx - 18) / 2, cy - 33)
    # астероид летит к Земле: прежний путь пунктиром
    axs, ays = 150, cy + 28
    cv.disk(axs, ays, 2.5)
    _label(cv, ["ASTEROID"], axs, ays + 9)
    cv.line(axs - 4, ays - 2, ex + 8, ey + 4, dash=3)
    _label(cv, ["NO"], (axs + ex) / 2 + 4, (ays + ey) / 2 + 9)
    # ваше воздействие — стрелка от вас к астероиду
    cv.arrow(yx - 6, yy + 22, axs + 8, ays - 4, head=5)
    _label(cv, ["HELP"], (yx + axs) / 2 + 6, (yy + ays) / 2 + 2)
    # новый путь астероида — мимо Земли
    cv.arrow(axs - 4, ays + 2, 70, h - 4, head=4)
    return cv


def fig_contact(w: int, h: int) -> Canvas:
    """Обмен сигналами: мы (Земля) слева, вы (ваша звезда) справа; наш сигнал — волна к вам,
    ваш ответ — волна обратно с вопросом. Без астероида (используется в послании вместо fig_help)."""
    cv = Canvas(w, h)
    cy = h / 2
    # наша система слева
    ex, ey = 30, cy
    cv.disk(ex, ey, 3)
    _label(cv, ["EARTH"], ex, ey + 10)
    _label(cv, ["WE"], ex, ey - 11)
    # ваша звезда справа
    yx, yy = w - 24, cy
    cv.disk(yx, yy, 4)
    for k in range(8):
        t = 2 * math.pi * k / 8
        cv.line(yx + 6 * math.cos(t), yy + 6 * math.sin(t), yx + 9 * math.cos(t), yy + 9 * math.sin(t))
    _label(cv, ["YOU"], yx, yy + 15)
    # наш сигнал к вам — верхняя волна со стрелкой вправо
    cv.wave(42, cy - 22, yx - 60, 3, 9)
    cv.arrow(yx - 22, cy - 22, yx - 14, cy - 22, head=3)
    _label(cv, ["SIGNAL"], (42 + yx - 18) / 2, cy - 33)
    # ваш ответ к нам — нижняя волна (пунктирная стрелка влево) и знак вопроса
    cv.wave(56, cy + 22, yx - 74, 3, 9)
    cv.arrow(58, cy + 22, 44, cy + 22, head=3)
    _label(cv, ["SIGNAL"], (56 + yx - 18) / 2, cy + 33)
    _label(cv, ["Q"], (56 + yx - 18) / 2 + 12, cy + 33)
    return cv


# ---------------------------------------------------------------------------
# 10. Знак HELP на примере людей (без «мы/вы» и без стрелок — по итогам слепой проверки ИИ
#     12.12.2026 любые «вы → нам» читаются как обмен сигналами). Слева: человек тянется к
#     предмету и не достаёт, второй человек стоит рядом — HELP NO. Справа: второй человек
#     поднимает первого на плечи, и тот достаёт предмет — HELP YES.
# ---------------------------------------------------------------------------

def fig_lift(w: int, h: int) -> Canvas:
    cv = Canvas(w, h)
    ground = h - 11                  # уровень земли; ниже — подписи
    hgt = 18                         # рост человека в пикселях
    obj_y = ground - 2 * hgt - 3     # предмет на высоте, недоступной одному человеку

    def person(cx: float, base: float, arm_up: bool) -> float:
        """Человечек ростом hgt, стоящий на уровне base; возвращает y макушки."""
        t = base - hgt
        head_r = 2.2
        cv.circle(cx, t + head_r, head_r)
        neck = t + 2 * head_r
        hip = t + hgt * 0.55
        cv.line(cx, neck, cx, hip)
        if arm_up:                   # одна рука тянется вверх
            cv.line(cx, neck + 1, cx + 3, t - 4)
            cv.line(cx, neck + 2, cx - 4, hip - 2)
        else:
            cv.line(cx, neck + 2, cx - 4, hip - 2)
            cv.line(cx, neck + 2, cx + 4, hip - 2)
        cv.line(cx, hip, cx - 3, base)
        cv.line(cx, hip, cx + 3, base)
        return t

    def scene(x0: float, lifted: bool) -> None:
        cv.line(x0, ground, x0 + 90, ground)                     # земля
        ox = x0 + 48
        cv.rect(int(ox), int(obj_y - 3), int(ox + 6), int(obj_y + 3), fill=True)   # предмет
        if lifted:
            person(x0 + 45, ground, False)                       # нижний держит
            person(x0 + 45, ground - hgt, True)                  # верхний достаёт
        else:
            person(x0 + 45, ground, True)                        # тянется и не достаёт
            person(x0 + 72, ground, False)                       # второй стоит рядом
    scene(20, False)
    scene(w - 112, True)
    cv.line(w / 2, 2, w / 2, h - 3)                              # граница между сценами
    _label(cv, ["HELP"], 62, h - 3)
    _label(cv, ["NO"], 80, h - 3)
    _label(cv, ["HELP"], w - 70, h - 3)
    _label(cv, ["YES"], w - 52, h - 3)
    return cv


def fig_lift_side(w: int, h: int) -> Canvas:
    """Вариант рисунка HELP по замечанию автора: помощник стоит РЯДОМ, а не под другим
    человеком. Слева: человек тянется к предмету и не достаёт, второй стоит в стороне —
    HELP NO. Справа: второй стоит на земле рядом и поднимает первого на вытянутых руках,
    и тот достаёт предмет — HELP YES. Прежний вариант (один на плечах другого) — fig_lift."""
    cv = Canvas(w, h)
    ground = h - 11                  # уровень земли; ниже — подписи
    hgt = 18                         # рост человека в пикселях
    obj_y = ground - 2 * hgt - 3     # предмет на высоте, недоступной одному человеку
    raise_px = 14                    # на сколько помощник поднимает человека

    def person(cx: float, base: float, arms: str, hold_to: tuple[float, float] | None = None) -> float:
        """Человечек ростом hgt на уровне base. arms: 'up' — одна рука тянется вверх,
        'down' — руки опущены, 'hold' — обе руки тянутся к точке hold_to."""
        t = base - hgt
        head_r = 2.2
        cv.circle(cx, t + head_r, head_r)
        neck = t + 2 * head_r
        hip = t + hgt * 0.55
        cv.line(cx, neck, cx, hip)
        if arms == "up":
            cv.line(cx, neck + 1, cx + 3, t - 4)
            cv.line(cx, neck + 2, cx - 4, hip - 2)
        elif arms == "hold" and hold_to is not None:
            hx, hy = hold_to
            cv.line(cx, neck + 1, hx, hy)
            cv.line(cx, neck + 3, hx, hy + 2)
        else:
            cv.line(cx, neck + 2, cx - 4, hip - 2)
            cv.line(cx, neck + 2, cx + 4, hip - 2)
        cv.line(cx, hip, cx - 3, base)
        cv.line(cx, hip, cx + 3, base)
        return t

    def scene(x0: float, lifted: bool) -> None:
        cv.line(x0, ground, x0 + 90, ground)                     # земля
        ox = x0 + 48
        cv.rect(int(ox), int(obj_y - 3), int(ox + 6), int(obj_y + 3), fill=True)   # предмет
        if lifted:
            # поднятый человек: ноги на высоте raise_px над землёй, рука достаёт предмет
            lx = x0 + 47
            person(lx, ground - raise_px, "up")
            # помощник стоит на земле рядом и держит поднятого за ноги
            person(x0 + 60, ground, "hold", (lx + 3, ground - raise_px))
        else:
            person(x0 + 45, ground, "up")                        # тянется и не достаёт
            person(x0 + 72, ground, "down")                      # второй стоит рядом
    scene(20, False)
    scene(w - 112, True)
    cv.line(w / 2, 2, w / 2, h - 3)                              # граница между сценами
    _label(cv, ["HELP"], 62, h - 3)
    _label(cv, ["NO"], 80, h - 3)
    _label(cv, ["HELP"], w - 70, h - 3)
    _label(cv, ["YES"], w - 52, h - 3)
    return cv


def fig_lift_tree(w: int, h: int) -> Canvas:
    """Вариант рисунка HELP по второму замечанию автора: закрашенный чёрный квадрат-предмет
    можно принять за чёрную дыру, поэтому предмет — плод (кружок) на ветке дерева.
    Слева: человек тянется к плоду и не достаёт, второй стоит в стороне — HELP NO.
    Справа: второй стоит рядом на земле, сложил руки «ступенькой» на уровне пояса, первый
    встал на неё ногой и достаёт плод — HELP YES. Прежние варианты: fig_lift, fig_lift_side."""
    cv = Canvas(w, h)
    ground = h - 11                  # уровень земли; ниже — подписи
    hgt = 18                         # рост человека в пикселях
    step = 8                         # высота «ступеньки» из рук помощника над землёй
    fruit_y = ground - hgt - step - 5
    fruit_r = 2.5

    def person(cx: float, base: float, arms: str) -> float:
        """Человечек ростом hgt на уровне base. arms: 'up' — правая рука вверх,
        'down' — руки опущены, 'step' — руки сложены ступенькой перед собой (влево)."""
        t = base - hgt
        head_r = 2.2
        cv.circle(cx, t + head_r, head_r)
        neck = t + 2 * head_r
        hip = t + hgt * 0.55
        cv.line(cx, neck, cx, hip)
        if arms == "up":
            cv.line(cx, neck + 1, cx + 3, t - 4)
            cv.line(cx, neck + 2, cx - 4, hip - 2)
        elif arms == "step":
            cv.line(cx, neck + 2, cx - 6, base - step)
            cv.line(cx, neck + 3, cx - 6, base - step)
        else:
            cv.line(cx, neck + 2, cx - 4, hip - 2)
            cv.line(cx, neck + 2, cx + 4, hip - 2)
        cv.line(cx, hip, cx - 3, base)
        cv.line(cx, hip, cx + 3, base)
        return t

    def tree(fx: float) -> None:
        """Плодовое дерево: ствол, круглая крона (контур) и плод, висящий под кроной в точке fx
        (не виселица и не чёрная дыра: крона и плод — контуры)."""
        cr = 8                                     # радиус кроны
        cx_t = fx + 16                             # ствол правее людей
        cy_c = fruit_y - 2                         # крона сбоку от плода, на его высоте
        cv.circle(cx_t, cy_c, cr)                  # крона
        cv.line(cx_t, cy_c + cr, cx_t, ground)     # ствол
        cv.line(fx + fruit_r, fruit_y - 1, cx_t - cr, cy_c)     # веточка от кроны к плоду
        cv.circle(fx, fruit_y, fruit_r)            # плод

    def scene(x0: float, lifted: bool) -> None:
        cv.line(x0, ground, x0 + 90, ground)                     # земля
        fx = x0 + 47
        tree(fx)
        if lifted:
            # помощник стоит на земле РЯДОМ и держит руки ступенькой; на ней нога первого
            hx = x0 + 52
            person(hx, ground, "step")
            person(fx - 3, ground - step, "up")                  # первый на ступеньке достаёт плод
        else:
            person(x0 + 44, ground, "up")                        # тянется и не достаёт
            person(x0 + 78, ground, "down")                      # второй стоит в стороне
    scene(14, False)
    scene(w - 108, True)
    cv.line(w / 2, 2, w / 2, h - 3)                              # граница между сценами
    _label(cv, ["HELP"], 50, h - 3)
    _label(cv, ["NO"], 68, h - 3)
    _label(cv, ["HELP"], w - 70, h - 3)
    _label(cv, ["YES"], w - 52, h - 3)
    return cv


FIGURES = {
    "hydrogen": fig_hydrogen,
    "atoms": fig_atoms,
    "dna": fig_dna,
    "human": fig_human,
    "solar": fig_solar,
    "pulsars": fig_pulsars,
    "asteroid": fig_asteroid,
    "help": fig_help,
    "contact": fig_contact,
    "lift": fig_lift,
    "lift_side": fig_lift_side,
    "lift_tree": fig_lift_tree,
}
